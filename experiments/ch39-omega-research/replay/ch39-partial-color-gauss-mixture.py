"""三种色荷各占一个轻态时，固定字符概率的全单纯形电场反馈极小值。"""
from itertools import product
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import acb, acb_mat, arb, arb_mat, ctx

source = Path(__file__).parent
native = run_path(str(source / "ch39-majorana-native-edge-frame.py"))
charges = (-9, 4, 5)


def green_matrix():
    shell = native["shell"]
    graph = sp.zeros(19)
    for i, j, _, _ in shell["geo"]["edges"]:
        graph[i, i] += 1
        graph[j, j] += 1
        graph[i, j] -= 1
        graph[j, i] -= 1
    pinned = graph + sp.ones(19)
    assert (pinned - 8*sp.eye(19)).is_positive_definite
    inverse = pinned.inv() - sp.ones(19)/361
    return arb_mat([[arb(int(x.p))/int(x.q) for x in inverse.row(i)] for i in range(19)])


def character_columns(height, basis):
    columns = []
    for charge in charges:
        lap = native["shell"]["laplacian"](charge, height)
        modes = native["boundary_embedding"](lap)*basis
        for k in range(3):
            prob = [abs(modes[i,k])**2 for i in range(19)]
            norm = sum(prob)
            columns.append([value/norm for value in prob])
    return arb_mat(list(zip(*columns)))


def classify(matrix, name):
    # w=(u,v,1-u-v) 在各色分别满足迹一约束。
    origin = arb_mat([[int(i % 3 == 2)] for i in range(9)])
    directions = arb_mat([[int(i == 3*(j//2)+j%2)-int(i == 3*(j//2)+2)
                           for j in range(6)] for i in range(9)])
    reduced = directions.transpose()*matrix*directions
    for k in range(1, 7):
        assert arb_mat([[reduced[i,j] for j in range(k)] for i in range(k)]).det() > 0
    shift = -reduced.solve(directions.transpose()*matrix*origin)
    optimal = origin+directions*shift
    assert all(arb(".22") < x < arb(".40") for x in optimal.entries())
    minimum = (optimal.transpose()*matrix*optimal)[0,0]

    pure = {}
    for labels in product(range(3), repeat=3):
        indices = [3*i+k for i,k in enumerate(labels)]
        pure[labels] = sum(matrix[i,j] for i in indices for j in indices)
    best = pure.pop((2,1,1))
    runner = min(x.lower() for x in pure.values())
    assert best < runner and minimum > 0 and 21*minimum < best
    print(name, "混合极小值", minimum.str(11), "最佳纯字符", best.str(11),
          "第二小值下界", runner.str(10))
    for q in range(3):
        print(charges[q], [optimal[3*q+k,0].str(9) for k in range(3)])


def verify():
    ctx.prec = 160
    shell = native["shell"]
    _, rotation = run_path(str(source/"ch39-cyclic-two-characters-nine.py"))["characters"](shell["geo"]["sites"])
    run_path(str(source/"ch39-eleven-weak-eight-sites.py"))["check_cyclic_geometry"](shell, rotation)
    z = acb(-arb(1)/2, arb(3).sqrt()/2)
    basis = acb_mat([[z**(i*k) for k in range(3)] for i in range(3)])
    green = green_matrix()
    def gram(h):
        columns = character_columns(h, basis)
        products = columns.transpose()*green*columns
        return arb_mat([[products[i,j]*(int(i//3 == j//3)-arb(1)/3) for j in range(9)] for i in range(9)])

    first, last = (acb.zeta_zero(n).imag for n in (2346312,2346344))
    perturbation = arb("1e-18")
    def enclosed(matrix, error):
        return arb_mat([[matrix[i,j]+arb(0, error.upper()) for j in range(9)] for i in range(9)])
    finite = arb_mat(9,9)
    for n in range(2346312,2346345):
        finite += gram(acb.zeta_zero(n).imag)
    classify(enclosed(finite/33, perturbation), "33 枚等权")

    panels, order = 1024, 10
    radius = arb(1)/25
    assert arb("11.2")*radius*(arb("4.22")*radius).exp() < arb(".54")
    width = (last-first)/panels
    quadrature = [arb.legendre_p_root(order, k, weight=True) for k in range(order)]
    integrated = arb_mat(9,9)
    for j in range(panels):
        for root, weight in quadrature:
            h = first + (j+(1+root)/2)*width
            integrated += (weight*width/2)*gram(h)
    ratio = width/(2*radius)
    error = (last-first)*(24*ratio**(2*order)/(1-ratio) + perturbation)
    classify(enclosed(integrated, error), "连续高度")


if __name__ == "__main__":
    verify()
