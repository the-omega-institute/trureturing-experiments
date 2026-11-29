"""极点镜像顶角的四个物理动量十倍窗，用统一二阶导数界认证积分。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

source = Path(__file__).parent
point = run_path(str(source / "ch39-physical-quark-mirror-pole.py"))
adj, identity = point["adj"], point["identity"]


def leg_data(block, site, index):
    squared = block*adj(block)
    column = acb_mat([[block[i, site]] for i in range(16)])
    basis = acb_mat([[int(i == index)] for i in range(16)])
    rhs = acb_mat([[column[i, 0], basis[i, 0]] for i in range(16)])
    weight = (1 - (adj(column)*squared.solve(column))[0, 0]).real
    return squared, column, rhs, index, weight


def at_momentum(data, p):
    squared, column, rhs, index, _ = data
    solutions = (squared + p**2*identity(16)).solve(rhs)
    alpha = 1 - sum(column[i, 0].conjugate()*solutions[i, 0] for i in range(16)).real
    beta = p**2*solutions[index, 1].real
    gamma = p*solutions[index, 0]
    return alpha, beta, gamma


def coefficients(left, right, light):
    a, b, g = left
    c, d, h = right
    original, mirror, interference = a*c, b*d, g.conjugate()*h
    # 略去平方项 4 Re(z w)² 后，保留五个积分系数。单位顶角时另行加回。
    mixed = -2*(a*b*abs(h)**2 + c*d*abs(g)**2 + abs(interference)**2)
    bounds = (original**2 - light**2, -4*original*interference, mixed,
              -4*mirror*interference, mirror**2)
    exact_at_one = sum(x.real for x in bounds) + 4*interference.real**2
    return (*bounds, exact_at_one)


def verify():
    model = run_path(str(source / "ch39-three-ray-chiral-boundary.py"))
    stiffness, scale, radius = model["verify"]()
    ctx.prec = 160
    unit = scale/(radius*stiffness.sqrt())
    height = acb.zeta_zero(11431).imag
    interior = [i for i in range(19) if i not in model["boundary_sites"]()]
    site = model["soft"]["pole"]
    data = {}
    for charge in (1, 4, -2):
        lap = model["laplacian"](charge, height)
        block = acb_mat([[lap[i, j] for j in range(19)] for i in interior])
        if charge != 1:
            block *= stiffness
        data[charge] = leg_data(block, site, interior.index(site))
    light = {q: data[1][-1]*data[q][-1] for q in (4, -2)}
    count = 128
    width = arb(10).log()
    step = width/count
    # 每个色、每个部门的对数动量密度满足 |F''| ≤ 10。
    unit_error = width**3/(24*count**2)
    normalization = 3/(8*arb.pi()**2)
    totals = {q: [acb(0) for _ in range(6)] for q in (4, -2)}
    for decade in range(13, 17):
        sums = {q: [acb(0) for _ in range(6)] for q in (4, -2)}
        for j in range(count):
            p = 10**decade*((j+arb(1)/2)*step).exp()/unit
            left = at_momentum(data[1], p)
            for q in (4, -2):
                response = coefficients(left, at_momentum(data[q], p), light[q])
                for k, value in enumerate(response):
                    sums[q][k] += value
        for q in (4, -2):
            for k, bound in enumerate((5, 20, 30, 20, 5, 10)):
                error = arb(0, (unit_error*bound).upper())
                total = normalization*(step*sums[q][k] + acb(error, error))
                totals[q][k] += total
                if k == 5:
                    print(decade, q, "单位顶角下的三色积分", total.real.lower().str(11), total.real.upper().str(11))
                    if decade in (14, 15):
                        assert total.real < 0
                    if decade == 16:
                        assert total.real > arb("0.127")
    for q in (4, -2):
        c0, c1, c2, c3, c4, _ = totals[q]
        original_floor = c0.real - (3*abs(c1) + 2*abs(c2.real) + abs(c3))/4
        mirror_floor = c4.real - (abs(c1) + 2*abs(c2.real) + 3*abs(c3))/4
        print(q, "任意复顶角的原始与镜像四次下界", original_floor.lower().str(10), mirror_floor.lower().str(10))
        assert original_floor > arb("0.058") and mirror_floor > arb("0.058")
    integrated = sum(totals[q][5].real for q in (4, -2))
    assert arb("0.23851") < integrated < arb("0.23871")
    print("两个部门之和", integrated.lower().str(11), integrated.upper().str(11))


if __name__ == "__main__":
    verify()
