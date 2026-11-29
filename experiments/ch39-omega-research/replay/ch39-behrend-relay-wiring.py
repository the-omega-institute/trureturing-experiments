"""同壳无进位编码与两种公开中继网格的全点对接线。"""

from itertools import combinations, permutations, product
from math import isqrt
from pathlib import Path
from runpy import run_path

geometry = run_path(str(Path(__file__).with_name("ch39-two-arc-dilation-cutoffs.py")))
dot, R = geometry["dot"], geometry["SQUARED_RADIUS"]
sites = {(x, y, isqrt(n)) for x in range(isqrt(R)+1) for y in range(isqrt(R)+1)
         if (n := R-x*x-y*y) >= 0 and isqrt(n)**2 == n}
targets = ((23, 7, 17), *geometry["TARGETS"])


def adjacent(a, b, scale):
    return dot(a, b) >= 595 * scale**2


def min_relay_choices(scale, target):
    arc = geometry["arc_points"](scale, target)
    for n in range(len(arc)-1):
        choices = []
        for relays in combinations(arc[1:-1], n):
            chain = [arc[0], *relays, arc[-1]]
            if all(adjacent(a, b, scale) for a, b in zip(chain, chain[1:])):
                choices.append(relays)
        if choices:
            return choices
    raise ArithmeticError("给定倍率上没有可行细分")


def verify():
    original_edges = sum(adjacent(a, b, 1) for a, b in combinations(sites, 2))
    assert len(sites) == 19 and original_edges == 117
    assert all(adjacent((17, 17, 17), p, 1) for p in sites)
    neighbours = [q for q in sites if q[0] >= 23]
    assert len(neighbours) == 6
    for q in neighbours:
        for ray in [(1, 0, 0), (1, 1, 0), (1, 1, 1)]:
            assert R * dot(q, ray)**2 >= 595**2 * dot(ray, ray)
    witness = (205, 17, 13)
    assert dot(witness, witness) == R*7**2
    assert sum(dot(witness, q) >= 595*7 for q in sites) == 6

    for scale, count, expected in ((37257, 43, (558, 600)), (78597, 37, (333, 534))):
        base = 2*isqrt(R*scale**2)+1
        ranks = []
        for choice in product(*(min_relay_choices(scale, t) for t in targets)):
            points = {tuple(scale*x for x in p) for p in sites}
            for relays in choice:
                for p in relays:
                    points.update(permutations(p))
            assert len(points) == count
            codes = {x+base*y+base**2*z for x, y, z in points}
            assert len(codes) == count and min(codes) >= 0 and max(codes) < base**3
            assert all(a+c != 2*b for a, c in combinations(codes, 2) for b in codes)
            edges = sum(adjacent(a, b, scale) for a, b in combinations(points, 2))
            ranks.append(edges-count+1)
        assert (min(ranks), max(ranks)) == expected
        assert len(ranks) == (4 if scale == 37257 else 8)
        print(scale, "编码基数", base, "全点对接线闭路秩", sorted(ranks))


if __name__ == "__main__":
    verify()
