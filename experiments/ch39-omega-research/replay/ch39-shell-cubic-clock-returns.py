"""在全十九站零能或离壳传播矩阵的三阶局部返回中分离两钟的余弦。"""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

shell = run_path(str(Path(__file__).with_name("ch39-shell-shortest-flux.py")))
geo = shell["geo"]
POLE, MIRROR = 14, 11
CLOCKS = (724, 804)


def triangle_types(station):
    edges = shell["edges"]
    rows = Counter()
    for (i, j), d in edges.items():
        if d not in CLOCKS:
            continue
        spokes = [tuple(sorted(pair)) for pair in ((station, i), (j, station))]
        if all(edge in edges for edge in spokes):
            a, b, clock = shell["walk_product"]([station, i, j, station])
            assert clock == {d: 1}
            rows[d, a, b] += 1
    assert all(d not in CLOCKS for edge, d in edges.items() if station in edge)
    return rows


def coefficients(station, scale):
    types = triangle_types(station)
    expected = ({724: (30, 1, 3), 804: (69, 2, 3)} if station == POLE else
                {724: (5253, 131, 1), 804: (12087, 101, 1)})
    assert types == {(d, a, sign*b): n for d, (a, b, n) in expected.items()
                     for sign in (-1, 1)}
    def weight(d):
        if scale == 0:
            return arb(1)
        x = (scale*geo["theta"](d)).sqrt()
        return x/x.sinh()

    result = []
    for d in CLOCKS:
        a, b, n = expected[d]
        amplitude = 4*n*a / arb(a*a+3*b*b).sqrt()
        if scale:
            assert station == POLE
            for (i, j), length in shell["edges"].items():
                if length == d:
                    assert [shell["edges"][tuple(sorted((station,k)))] for k in (i,j)] == [544, 68]
            amplitude *= weight(544)*weight(68)*weight(d)
        result.append(amplitude)
    return result


def moments(matrix, station):
    square = matrix*matrix
    cubic = sum(square[station,j]*matrix[j,station] for j in range(19))
    assert cubic.imag.contains(0)
    return matrix[station,station].real, square[station,station].real, cubic.real


def verify():
    ctx.prec = 256
    assert geo["sites"][POLE] == (17,17,17) and geo["sites"][MIRROR] == (11,11,25)
    settings = [(POLE, 0), (MIRROR, 0), (POLE, 4)]
    rows = [coefficients(site, s) for site, s in settings]
    def read(clocks):
        matrices = {s: geo["matrix"](s/geo["rho"], clocks) for s in (0, 4)}
        return [moments(matrices[s], site) for site, s in settings]

    reference = read({})
    matrices = [arb_mat([rows[0],rows[i]]) for i in (1,2)]
    for mat, (lo, hi) in zip(matrices, (("0.02021","0.02023"),("-1.227","-1.226"))):
        assert arb(lo) < mat.det() < arb(hi)
        inv = mat.inv()
        error_gain = (abs(inv[0,0])+abs(inv[0,1]))/2
        print("两读数的行列式与伙伴概率误差放大", mat.det().str(13), error_gain.str(13))
    # 四象限控制项检验对任意独立钟相成立的路径展开，再以真实零点复核。
    controls = [{724:a, 804:b} for a,b in product((acb(0,1), acb(-1)), repeat=2)]
    for n in (11366,11431,2346312,2346314):
        controls.append(geo["phases"](acb.zeta_zero(n).imag))
    for clocks in controls:
        readings = read(clocks)
        rhs = []
        for base, obs, row in zip(reference, readings, rows):
            assert all(x.overlaps(y) for x,y in zip(base[:2],obs[:2]))
            rhs.append(obs[2]-base[2])
            expected = sum(a*(1-clocks[d].real) for a,d in zip(row,CLOCKS))
            assert expected.overlaps(rhs[-1]) and rhs[-1].rad() < arb("1e-38")
        for j, mat in enumerate(matrices, start=1):
            deficit = mat.solve(arb_mat([[rhs[0]], [rhs[j]]]))
            for k,d in enumerate(CLOCKS):
                recovered = 1-deficit[k,0]
                assert recovered.overlaps(clocks[d].real) and recovered.rad() < arb("1e-35")


if __name__ == "__main__":
    verify()
