"""原十九站壳的最短取向闭路、两个格尺寸与三个实际高度的力矩。"""

from itertools import combinations, permutations
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb

shell = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
axis = (arb(8741547)/12563572).sqrt()
edges = {}
for i, j, chord, spin in shell["edges"]:
    letter = {724: 1, 804: 2}.get(chord, 0)
    edges[i, j] = (letter, spin)
    edges[j, i] = (-letter, spin.conjugate())


def loop(path):
    oriented = [edges[i, j] for i, j in zip(path, path[1:] + path[:1])]
    return tuple(k for k, _ in oriented if k), prod(g for _, g in oriented).real


def certify_loops():
    for i, j, chord, _ in shell["edges"]:
        if chord in (724, 804):
            assert i < 6 <= j < 9
    squares = 0
    for vertices in combinations(range(9), 4):
        for tail in permutations(vertices[1:]):
            path = (vertices[0], *tail)
            if path[1] > path[-1]:
                continue
            links = list(zip(path, path[1:] + path[:1]))
            if any(link not in edges for link in links):
                continue
            word, factor = loop(path)
            if len(word) == 4 and all(abs(k) != abs(word[i-1]) for i, k in enumerate(word)):
                assert factor > arb(".999999")
                assert word in ((1, -2, 1, -2), (2, -1, 2, -1))
                squares += 1
    assert squares == 3
    triangle, g3 = loop((0, 2, 7))
    pentagon, g5 = loop((0, 7, 4, 6, 8))
    assert triangle == (2, -1) and pentagon == (1, -2, 1, -2)
    assert arb(".99881") < g3 < arb(".99882")
    assert arb("-.98043") < g5 < arb("-.98042")
    return g3, g5


def torque(number):
    phase = shell["phases"](acb.zeta_zero(number).imag)
    u, v = phase[724], phase[804]
    a, b, p = u.real, v.real, u.imag*v.imag
    s, t, product = u.imag*u.imag, v.imag*v.imag, p*p
    y = 2*a + 2*b - 3
    assert y - 2*product > arb(1)/64
    linear = 8*(1 + 2*(s+t)) + 4*y
    e = product*(1 - axis*axis)
    required = 2*product*axis*(linear - 72*e)
    return a, b, p, product, linear, required


def verify():
    g3, g5 = certify_loops()
    a, b, p, product, linear, required = torque(39)
    assert linear - 72*product > 0
    assert arb(".06707410") < required < arb(".06707412")
    z = a*b + p*axis
    pentagon_stiffness = 10
    triangle_stiffness = (required + 4*pentagon_stiffness*g5*p*z)/(-g3*p)
    curvature_floor = -2*product*linear - 288*product*product - 4*pentagon_stiffness*g5*product
    assert arb("36.50771") < triangle_stiffness < arb("36.50773")
    assert curvature_floor > arb(".03549")
    angle = arb.pi()/13
    assert b.acos() < angle < a.acos() < 3*angle
    q = 1 - 2*product*(1 - axis*axis)
    assert q.acos() < angle
    shift = 2*((2*angle - a.acos()).cos() - a)
    difference = 8*product*axis*shift
    assert arb(".00012058174") < difference < arb(".00012058176")
    print("三角、五边自旋实部和三角刚度", g3.str(12), g5.str(12), triangle_stiffness.str(13))
    print("第39枚的每胞取向力矩及十三点与一点的差",
          required.str(13), difference.str(13))
    for n, lo, hi in [(87, "-.20125", "-.20124"), (88, ".17048", ".17050")]:
        a, b, p, _, _, target = torque(n)
        derivative = -target - triangle_stiffness*g3*p - 4*pentagon_stiffness*g5*p*(a*b + p*axis)
        assert arb(lo) < derivative < arb(hi)
        print(n, "原角的剩余一阶导数", derivative.str(13))


if __name__ == "__main__":
    verify()
