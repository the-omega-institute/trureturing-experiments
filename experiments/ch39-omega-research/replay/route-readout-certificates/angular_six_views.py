"""Exact ranks of the six simultaneous coordinate views of a four-digit ray.

The label table is transcribed from the ten-phase lookup of books commit
15780e3745fd671d0cd0136d435d13a054cc697e (ou-nested-phase-address).
View order is the lexicographic order of permutations of (0, 1, 2).
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import gcd
from functools import reduce
rows = ['6666222200006666', '5454000011111111', '5768333377771111', '7777444444447777', '0000341911110000', '4444222288880000', '4444930855551111', '0000444455551111', '9999444437315555', '0000111118637777', '3333888855553333', '9999444411114444', '0179187074307717', '4157537519174045', '6113730401081750', '2244012147307677']
labels = [int(s) for row in rows for s in row]
orbit = [0, 0, 0, 0, 2, 1, 1, 2, 2, 1]

def add(a, b):
    return tuple((x + y for x, y in zip(a, b)))

def children(triangle):
    a, b, c = triangle
    ab, bc, ca = (add(a, b), add(b, c), add(c, a))
    return ((a, ab, ca), (ab, b, bc), (ca, bc, c), (bc, ca, ab))

def key(triangle):
    return tuple(sorted((tuple((v[i] // reduce(gcd, v) for i in range(3))) for v in triangle)))
triangles = [((1, 0, 0), (0, 1, 0), (0, 0, 1))]
for _ in range(4):
    triangles = [child for parent in triangles for child in children(parent)]
index = {key(v): j for j, v in enumerate(triangles)}
assert len(index) == len(triangles) == 256
axes = list(permutations(range(3)))
maps = []
for ax in axes:
    maps.append([index[key(tuple((tuple((v[i] for i in ax)) for v in tri)))] for tri in triangles])
assert all((len(set(a)) == 256 for a in maps))
views = [[labels[index] for index in view] for view in maps]
unit = [(1, 0), (-1, 0), (0, 1), (0, -1), (3, 4), (3, -4), (-3, 4), (-3, -4), (-4, 3), (-4, -3)]

def rot(v):
    return (-v[1], v[0])

def shared_mask(labels):
    vectors = tuple((unit[x] for x in labels))
    variants = []
    for _ in range(4):
        variants.append(vectors)
        vectors = tuple((rot(v) for v in vectors))
    return min(variants)

def classes(signatures):
    sets = {}
    for i, s in enumerate(signatures):
        sets.setdefault(s, []).append(i)
    return list(sets.values())
rectangles = [(4 * g + h, h, 4 * g, 0) for g in range(1, 64) for h in range(1, 4)]

def marginal_rank(groups):
    matrix = []
    for group in groups:
        indicator = [0] * 256
        for i in group:
            indicator[i] = 1
        matrix.append([indicator[a] - indicator[b] - indicator[c] + indicator[d] for a, b, c, d in rectangles])
    return rank(matrix)

def rank(rows):
    basis = {}
    for row in rows:
        v = {i: x for i, x in enumerate(row) if x}
        while v:
            pivot = min(v)
            if pivot not in basis:
                basis[pivot] = v
                break
            u = basis[pivot]
            a, b = (u[pivot], v[pivot])
            w = {i: a * v.get(i, 0) - b * u.get(i, 0) for i in v.keys() | u.keys()}
            common = reduce(gcd, w.values(), 0) or 1
            v = {i: x // common for i, x in w.items() if x}
    return len(basis)

def outcomes(ports, mask='none'):
    raw = list(zip(*(views[p] for p in ports)))
    if mask == 'local':
        return [tuple((orbit[i] for i in x)) for x in raw]
    if mask == 'shared':
        return [shared_mask(x) for x in raw]
    return raw

def summarize(ports, mode='none'):
    separate = [g for p in ports for g in classes(outcomes([p], mode))]
    together = classes(outcomes(ports, mode))
    return (marginal_rank(separate), len(together), marginal_rank(together))
even = (0, 3, 4)
assert [axes[i] for i in even] == [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
if __name__ == '__main__':
    all_views = tuple(range(6))
    assert summarize(even) == (27, 112, 66)
    assert summarize(all_views) == (53, 130, 66)
    assert summarize(even, 'shared') == (6, 97, 66)
    assert summarize(all_views, 'shared') == (12, 130, 66)
    assert summarize(all_views, 'local') == (12, 107, 65)
    assert max((summarize(pair)[2] for pair in combinations(all_views, 2))) == 53
    z = outcomes(all_views)
    active = [g for g in range(64) if len(set(z[4 * g:4 * g + 4])) > 1]
    assert len(active) == 22 and Counter(map(len, classes(z))) == {1: 88, 4: 42}
    assert all((len(set(z[4 * g:4 * g + 4])) == 4 for g in active))
    pows = [(F(x, 1 if x * x + y * y == 1 else 5), F(y, 1 if x * x + y * y == 1 else 5)) for x, y in unit]
    W = {51: (0, 1, -1, 0), 55: (-1, 0, 1, 0), 59: (1, -1, 0, 0)}

    def coeff(i, j):
        x, y = pows[i]
        a, b = pows[j]
        return (x * a + y * b, y * a - x * b)

    def moment(i, j):
        C = [F(0), F(0)]
        for g, row in W.items():
            for h, delta in enumerate(row):
                u, v = coeff(views[i][4 * g + h], views[j][4 * g + h])
                C[0] += delta * u
                C[1] += delta * v
        return tuple(C)
    assert moment(0, 3) == (0, F(16, 5))
    sig = outcomes(all_views, 'local')
    for group in classes(sig):
        assert sum((W.get(i // 4, (0, 0, 0, 0))[i % 4] for i in group)) == 0
    assert all((sum(row) == 0 for row in W.values()))
    assert all((sum((row[h] for row in W.values())) == 0 for h in range(4)))
    print('Raw ranks: 27 separate / 66 joint cyclic; 53 separate / 66 joint all six')
    print('Joint masked ranks: independent 65, common 66; cross contrast', moment(0, 3))
