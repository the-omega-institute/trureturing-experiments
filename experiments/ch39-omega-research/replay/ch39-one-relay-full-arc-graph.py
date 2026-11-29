"""检查完整十九站图在归一化平方弦长 544 下的壳倍率与中继数。"""

from fractions import Fraction
from itertools import combinations, permutations
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path

geometry = run_path(str(Path(__file__).with_name("ch39-two-arc-dilation-cutoffs.py")))
START, R = geometry["START"], geometry["SQUARED_RADIUS"]
dot, cross = geometry["dot"], geometry["cross"]
arc_points, chord_cost = geometry["arc_points"], geometry["chord_cost"]
TARGETS = ((23, 7, 17), *geometry["TARGETS"])
CUTOFF = 544


def supported_scales(target, limit, unrestricted_limit):
    normal = cross(START, target)
    normal = tuple(v // gcd(*normal) for v in normal)
    tangent = cross(normal, START)
    q = dot(normal, normal)
    # 分母约分界仅用在三种已检验的偶平方自由 q。
    assert q % 2 == 0 and all(q % (i*i) for i in range(2, isqrt(q) + 1))
    coprime_radius = R
    while (common := gcd(coprime_radius, q)) > 1:
        coprime_radius //= common
    target_cos = dot(START, target)
    target_sin = dot(tangent, target)
    direct = 2 * (R - target_cos)
    assert direct > CUTOFF
    terminal = Fraction(target_sin, q * (R + target_cos))
    slopes = {}
    denominators = set()
    for f in range(1, q + 1):
        if q % f:
            continue
        limit_norm = f * coprime_radius * limit
        for a in range(f, isqrt(limit_norm) + 1, f):
            if gcd(a, q) != f:
                continue
            aa = a*a
            max_bb = min((limit_norm - aa) // q,
                         direct * aa // (q * (4*R - direct)))
            for b in range(1, isqrt(max_bb) + 1):
                if gcd(a, b) != 1:
                    continue
                qb2 = q*b*b
                norm, diff, twice_ab = aa + qb2, aa - qb2, 2*a*b
                coords = [diff*x + twice_ab*y for x, y in zip(START, tangent)]
                denom = norm // gcd(norm, *coords)
                if denom <= unrestricted_limit and b*terminal.denominator < a*terminal.numerator:
                    slopes.setdefault(denom, []).append(Fraction(b, a))
                if denom <= limit and (4*R - CUTOFF)*qb2 <= CUTOFF*aa:
                    if 2*(diff*target_cos + twice_ab*target_sin) >= (2*R-CUTOFF)*norm:
                        denominators.add(denom)
    supported = bytearray(limit + 1)
    for denom in denominators:
        supported[denom::denom] = bytes([1]) * (limit // denom)
    interiors = [[] for _ in range(unrestricted_limit + 1)]
    for denom, candidates in slopes.items():
        for scale in range(denom, unrestricted_limit + 1, denom):
            interiors[scale].extend(candidates)

    def gap_is_allowed(left, right):
        a, b = left.denominator, left.numerator
        c, d = right.denominator, right.numerator
        return (4*R-CUTOFF)*q*(a*d-b*c)**2 <= CUTOFF*(a*c+q*b*d)**2

    unrestricted = bytearray(unrestricted_limit + 1)
    for scale in range(1, unrestricted_limit + 1):
        points = [Fraction(0), *sorted(interiors[scale]), terminal]
        unrestricted[scale] = all(gap_is_allowed(left, right)
                                  for left, right in zip(points, points[1:]))
    return supported, unrestricted


def min_relays(scale, target):
    points = arc_points(scale, target)
    index = relays = 0
    while index < len(points) - 1:
        end = index
        while end + 1 < len(points) and chord_cost(points[index], points[end + 1], scale) <= CUTOFF:
            end += 1
        assert end > index
        if end < len(points) - 1:
            relays += 1
        index = end
    return relays


def check_long_arc_intersections(long_edges, sites):
    """正规化后的有理球壳上，不同超限弧没有可共用的内部站。"""
    def interior(a, b, normal, direction):
        return dot(cross(normal, a), direction) > 0 and dot(cross(b, normal), direction) > 0

    planes = []
    for pair in long_edges:
        a, b = sorted(pair)
        normal = cross(a, b)
        assert not any(dot(normal, p) == 0 and interior(a, b, normal, p) for p in sites)
        planes.append((a, b, normal))

    crossings = set()
    for (a, b, n), (c, d, m) in combinations(planes, 2):
        axis = cross(n, m)
        common = gcd(*axis)
        assert common > 0
        for sign in (-1, 1):
            direction = tuple(sign * x // common for x in axis)
            if interior(a, b, n, direction) and interior(c, d, m, direction):
                square_test = R * dot(direction, direction)
                assert isqrt(square_test)**2 != square_test
                crossings.add(direction)
    assert len(crossings) == 33


def verify():
    sites = [(x, y, isqrt(n)) for x in range(isqrt(R) + 1)
             for y in range(isqrt(R) + 1)
             if (n := R-x*x-y*y) >= 0 and isqrt(n)**2 == n]
    edges = {frozenset((a, b)) for a, b in combinations(sites, 2) if chord_cost(a, b, 1) <= 804}
    long_edges = {pair for pair in edges if chord_cost(*pair, 1) > CUTOFF}
    orbits = [{frozenset(tuple(v[i] for i in perm) for v in (START, target))
               for perm in permutations(range(3))} for target in TARGETS]
    assert len(sites) == 19 and len(edges) == 135 and len(long_edges) == 18
    assert set.union(*orbits) == long_edges and all(len(orbit) == 6 for orbit in orbits)

    check_long_arc_intersections(long_edges, sites)

    limit = 78597
    unrestricted_limit = 37257
    supports = [supported_scales(t, limit, unrestricted_limit) for t in TARGETS]
    for column, bound in enumerate((limit, unrestricted_limit)):
        joint = [d for d in range(1, bound + 1) if all(pair[column][d] for pair in supports)]
        assert joint == [bound]
    for scale, counts in ((37257, [1, 2, 1]), (78597, [1, 1, 1])):
        assert [min_relays(scale, t) for t in TARGETS] == counts
        print(f"D={scale}：三类弧的最少中继数 {counts}，全图 {6*sum(counts)}")


if __name__ == "__main__":
    verify()
