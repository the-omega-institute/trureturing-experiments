#!/usr/bin/env python3
"""Exact checks for spanning-tree-bases.md (standard library only)."""

import json
from fractions import Fraction as F
from itertools import combinations, permutations
from pathlib import Path

from layers import FULL, LABELS, Checks, certify, cloud_radius, mask, members, shore_rank, shores_of, widths_radius

DATA = json.loads((Path(__file__).with_name("spanning-tree-bases.json")).read_text())
ok = Checks()
w = [5] * 4 + [4] * 5 + [1] * 2
HEAVY, MIDDLE = mask(range(4)), mask(range(4, 9))
S = shores_of(w)
LIGHT = [s for s in S if s >> 9]
ok.equal("shores with a light label", sorted(LIGHT), sorted(HEAVY | 1 << l for l in (9, 10)))
edge = {(h, m): 1 << h | MIDDLE ^ 1 << 4 + m for h in range(4) for m in range(5)}
ok.equal("other shores", sorted(set(S) - set(LIGHT)), sorted(edge.values()))


def is_tree(edges):
    root = list(range(9))

    def find(x):
        while root[x] != x:
            x = root[x]
        return x

    for h, m in edges:
        a, b = find(h), find(4 + m)
        if a == b:
            return False
        root[a] = b
    return True


# A tree is stored as five masks: the heavy neighbours of each middle label.
def canonical(tree):
    """Least image under permutations of the heavy and of the middle labels."""
    return min(tuple(sorted(sum(1 << p[h] for h in range(4) if m >> h & 1) for m in tree))
               for p in permutations(range(4)))


orbits, table = {}, {}
trees = 0
for edges in combinations(edge, 8):
    if is_tree(edges):
        trees += 1
        tree = tuple(sorted(sum(1 << h for h, m in edges if m == k) for k in range(5)))
        if tree not in table:
            table[tree] = canonical(tree)
        orbits[table[tree]] = orbits.get(table[tree], 0) + 1
ok.equal("spanning trees and classes", (trees, len(orbits)), (32000, 28))
# Rank test on one representative of every class.  Edge sets with a cycle are dependent.
for tree in orbits:
    chosen = [edge[h, m] for m in range(5) for h in range(4) if tree[m] >> h & 1]
    assert shore_rank(LIGHT + chosen) == 11
ok.count += 1
for k in (2, 3, 4):  # an even cycle h1 m1 h2 m2 ...: alternate sums of the shores agree
    cycle = [(h, m) for h in range(k) for m in (h, (h + 1) % k)]
    total = [sum((1 if m == h else -1) * (edge[h, m] >> i & 1) for h, m in cycle) for i in LABELS]
    ok.equal(f"cycle of length {2 * k}", total, [0] * 11)

values, count = {}, 0
for e in DATA:
    tree = tuple(e["tree"])
    shores = LIGHT + [edge[h, m] for m in range(5) for h in range(4) if tree[m] >> h & 1]
    value, layers = certify(shores, e["u"], e["v"])
    assert value == F(e["cap"]) and layers == e["layers"]
    count += layers
    widths = {m: F(x) for m, x in e["widths"]}
    radius, far = widths_radius(shores, widths)
    assert radius == value and far <= 1
    # Put every layer in one coordinate whose shore, or its complement, contains it.
    points = [[F(0)] * 10 for _ in LABELS]
    for m, x in widths.items():
        k, sign = next((k, sign) for k, s in enumerate(shores) for sign, side in ((1, s), (-1, FULL ^ s)) if m & ~side == 0)
        for i in members(m):
            points[i][k] += sign * x
    assert cloud_radius(w, shores, points)[0] == value and cloud_radius(w, shores, points)[2] <= 1
    name = canonical(tree)
    assert name not in values and orbits[name] == e["multiplicity"]
    values[name] = value
ok.equal("classes with certificate and cloud", set(values), set(orbits))
ok.equal("layer inequalities", count, 11477)
star = canonical((15, 1, 1, 1, 1))
ok.equal("double star", values[star], F(13, 19))
best = max(values.values())
ok.equal("maximum", (best, sum(v == best for v in values.values())), (F(89, 128), 1))
ok.done()
