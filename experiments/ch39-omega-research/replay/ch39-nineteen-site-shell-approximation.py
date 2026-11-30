"""在同一非十七倍对角整壳上，同时逼近原十九站的全部有标记弦与双钟。"""

from fractions import Fraction
from itertools import combinations, permutations
from math import lcm
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz_poly

ROOT = Path(__file__).resolve().parent
arc = run_path(str(ROOT / "ch39-finite-arc-identification.py"))
lattice = run_path(str(ROOT / "ch39-nineteen-lattice-shells.py"))
D = (1, 1, 1)
POLE = (17, 17, 17)


def squared_distance(p, q):
    return sum((a-b)**2 for a, b in zip(p, q))


def angle(p, q):
    cosine = sum(a*b for a, b in zip(p, q))/3
    return arc["ar"](cosine).acos()


def cutoff_boundary():
    # 六条 804 边是同一个坐标置换轨道。用相反扰动从原截止内侧逼近。
    m = fmpz_poly([0, 1])
    ends = []
    for p in ((1, 5, 29), (23, 13, 13)):
        v = [17*m*(x-17)+1 for x in p]
        denominator = sum(x*x for x in v)
        ends.append(([denominator-2*sum(v)*x for x in v], denominator))
    (a, b), (c, d) = ends
    numerator = 2*(465*b*d-289*sum(x*y for x, y in zip(a, c)))
    assert numerator == fmpz_poly([-7236, 1476144, 1764643248, -115844295168])
    assert 115844295168 > 1764643248 + 1476144


def verify():
    ctx.prec = 192
    cutoff_boundary()
    sites = lattice["shell"](867)
    assert len(sites) == 19 and all(x % 2 == 1 for p in sites for x in p)
    target = {p: tuple(Fraction(x, 17) for x in p) for p in sites}
    assert min(squared_distance(p, POLE) for p in sites if p != POLE) == 68
    pairs = list(combinations(sites, 2))
    assert len(pairs) == 171
    lengths = {squared_distance(p, q) for p, q in pairs}
    assert min(lengths) == 12 and 32 in lengths
    assert max(d for d in lengths if d < 814) == 804
    assert min(d for d in lengths if d > 814) == 824
    outer = (1, 5, 29)
    near = sorted(set(permutations((13, 13, 23))))
    ends = {squared_distance(outer, q): q for q in near}
    assert ends.keys() == {244, 724, 804}
    for m in (1, 100, 10_000):
        image = {p: D if p == POLE else arc["lift"](p, -m) for p in sites}
        u = lcm(*(x.denominator for point in image.values() for x in point))
        assert u % 2 == 1 and u % 17 and u > 19
        points = {p: tuple(int(u*x) for x in point) for p, point in image.items()}
        assert len(set(points.values())) == 19
        for p, point in points.items():
            assert all(q == u*x and q > 0 for q, x in zip(point, image[p]))
            assert sum(x*x for x in point) == 3*u*u
            for order in permutations(range(3)):
                assert points[tuple(p[i] for i in order)] == tuple(point[i] for i in order)
        position_error = max(squared_distance(image[p], target[p]) for p in sites)
        assert position_error <= Fraction(36, 17**2*68*m*m)
        max_chord = max(abs(289*squared_distance(image[p], image[q])-squared_distance(p, q))
                        for p, q in pairs)
        max_angle = max(abs(angle(image[p], image[q])-angle(target[p], target[q])).upper()
                        for p, q in pairs)
        assert max_chord < Fraction(172, m) and max_angle < arb(".078")/m
        if m >= 100:
            # 814 有十个原长度单位的双侧裕度，相同的十九个端点保持全部 135 条原边。
            actual = {(p, q) for p, q in pairs if 289*squared_distance(image[p], image[q]) < 814}
            assert actual == {(p, q) for p, q in pairs if squared_distance(p, q) <= 804}
            assert len(actual) == 135
            inward = {p: D if p == POLE else arc["lift"](p, m) for p in sites}
            assert actual == {(p, q) for p, q in pairs if
                              289*squared_distance(inward[p], inward[q]) <= 804}
        errors = []
        for d in (724, 804):
            ref, tip = ends[244], ends[d]
            actual = angle(image[outer], image[tip])-angle(image[outer], image[ref])
            original = angle(target[outer], target[tip])-angle(target[outer], target[ref])
            errors.append(abs(actual-original).upper())
        assert max(errors) < arb(".156")/m
        print("构造参数、完整壳奇因子", m, u)
        print("最大站点位移、最大归一平方弦差、最大球心角差、两钟角频差",
              arc["ar"](position_error).sqrt().str(10), arc["ar"](max_chord).str(10),
              max_angle.str(10), *(err.str(10) for err in errors))


if __name__ == "__main__":
    verify()
