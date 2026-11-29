"""球区间重放：十九站等权的局部分区函数能分辨一对全弦长等响应的质量。"""
from collections import Counter
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx


native = run_path(str(Path(__file__).with_name("ch39-majorana-native-edge-frame.py")))
shell = native["shell"]
edges = [(i,j) for i,j,d,_ in shell["geo"]["edges"] if d == 724]


def adjoint(mat):
    return mat.conjugate().transpose()


def identity(n):
    result = acb_mat(n, n)
    for i in range(n):
        result[i,i] = 1
    return result


def blocks(a, b, c, d):
    result = []
    for left, right in ((a,b), (c,d)):
        for j in range(left.nrows()):
            result.append([left[j,k] for k in range(left.ncols())]
                          + [right[j,k] for k in range(right.ncols())])
    return acb_mat(result)


def kinetic_readout(m):
    d = acb_mat([[1,0,0],[0,2,0],[0,0,3]])
    s = blocks(acb_mat(3,3), d, d, m)
    k = (4*identity(6) + adjoint(s)*s).inv()
    n = native["submatrix"](k, range(3), range(3))
    g = native["submatrix"](k*adjoint(s), range(3), range(3))
    ip = acb(0, 2)
    return ip*blocks(-ip*n, -g, -adjoint(g), -ip*n.conjugate())


def light_basis(height, charge=-3):
    lap = shell["laplacian"](charge, height)
    embedding = native["boundary_embedding"](lap)
    omega = acb(-1, arb(3).sqrt())/2
    fourier = acb_mat([[omega**((j*k)%3) for k in range(3)] for j in range(3)])
    basis = embedding*fourier
    for k in range(3):
        length = sum((abs(basis[j,k])**2 for j in range(19)), arb(0)).sqrt()
        for j in range(19):
            basis[j,k] /= length
    return lap, basis


def response_difference(height, left, right):
    lap, basis = light_basis(height)
    incident = [[] for _ in range(19)]
    for i,j in edges:
        row = [basis[i,k] + lap[i,j]*basis[j,k] for k in range(3)]
        incident[i].append(row)
        incident[j].append(row)
    total = arb(0)
    for rows in incident:
        if not rows:
            continue
        matrix = acb_mat(rows)
        zero = acb_mat(len(rows),3)
        projection = blocks(matrix, zero, zero, matrix.conjugate())
        unit = identity(2*len(rows))
        def ratio(readout):
            return (unit + projection*readout*adjoint(projection)).det()
        total += (ratio(left)-ratio(right)).real
    return total/19


def complete_difference(height, left, right):
    lap, basis = light_basis(height)
    local = [acb_mat(3,3) for _ in range(19)]
    for i,j,_,_ in shell["geo"]["edges"]:
        if 14 in (i,j):
            phase, weight = acb(1), -lap[i,j].real
        else:
            phase, weight = -lap[i,j], arb(1)
        row = acb_mat([[basis[i,k]-phase*basis[j,k] for k in range(3)]])
        term = weight*adjoint(row)*row
        local[i] += term
        local[j] += term
    zero = acb_mat(3,3)
    unit = identity(6)
    total = arb(0)
    for a in local:
        b = blocks(a, zero, zero, a.conjugate())
        total += ((unit+left*b).det()-(unit+right*b).det()).real
    return total/19


def bound_analytic_extension():
    geo = shell["geo"]
    clock = Counter(k for i,j,d,_ in geo["edges"] if d in (724,804) for k in (i,j))
    assert max(clock.values()) <= 4 and max(abs(geo["a"]), abs(geo["b"]))*3 < arb(3)/2
    edge_set = {(i,j) for i,j,_,_ in geo["edges"]}
    assert all(tuple(sorted((i,j))) in edge_set for i in native["INTERIOR"] for j in native["BOUNDARY"])
    assert shell["soft"]["point"]["study"]["offset"] > 0
    delta = 4*((arb(3)/256).exp()-1) + arb("0.0001")
    assert delta < arb("0.05")
    change = arb("0.05")*(1+arb("2.35"))/(arb("2.99")-arb("0.05"))
    assert change < arb("0.057") and change*(2*arb("2.6")+change) < arb("0.31")
    assert (arb("2.6")+change)/(1-arb("0.31")).sqrt() < 4
    assert 2 * (1 + 18*2*arb("2.02")**2*4**2)**6 < arb(10)**24


def interpolate_tile(start, width, left, right):
    # Cauchy 导数界给拉格朗日余项；前向差只对已有球区间做精确代数运算。
    count = 44
    differences = [complete_difference(start+j*width/(count-1), left, right)
                   for j in range(count)]
    coeff = []
    for k in range(count):
        coeff.append(differences[0]/factorial(k))
        differences = [b-a for a,b in zip(differences, differences[1:])]
    x = arb(0).union(arb(count-1))
    result = coeff[-1]
    for k in reversed(range(count-1)):
        result = coeff[k] + (x-k)*result
    return result + arb(0, arb(10)**24*(128*width)**count)


def verify(parts):
    ctx.prec = 176
    assert len(edges) == 6 and all(14 not in edge for edge in edges)
    bound_analytic_extension()
    m = acb_mat([[1,acb(1,1),1],[acb(1,1),2,1],[1,1,3]])
    left, right = kinetic_readout(m), kinetic_readout(m.conjugate())
    for n, sign in zip(native["ZEROS"], (-1,-1,1,-1,1,-1), strict=True):
        center = acb.zeta_zero(n).imag
        assert center > 1001
        radius = arb(1)/(200*parts)
        enclosure = None
        for j in range(parts):
            h = center + (2*j+1-parts)*radius + arb(0,radius)
            value = response_difference(h, left, right)
            enclosure = value if enclosure is None else enclosure.union(value)
        assert enclosure.abs_lower() > arb("0.0006")
        width = arb(1)/800
        tiles = [interpolate_tile(center-arb(1)/200+j*width, width, left, right)
                 for j in range(8)]
        full = tiles[0]
        for tile in tiles[1:]:
            full = full.union(tile)
        assert sign*full > arb("0.0000033")
        print(n, "弦长724", enclosure.lower().str(7), enclosure.upper().str(7),
              "全135边", full.lower().str(8), full.upper().str(8), flush=True)


if __name__ == "__main__":
    verify(512)
