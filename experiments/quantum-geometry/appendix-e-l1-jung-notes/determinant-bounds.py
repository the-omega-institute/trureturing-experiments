#!/usr/bin/env python3
"""Recompute the finite data of determinant-bounds.md.

Standard library only; the run takes less than a second.
"""

from fractions import Fraction as F
from itertools import combinations_with_replacement

from layers import LABELS, Checks, members

ok = Checks()


def determinant(rows):
    a = [[F(x) for x in r] for r in rows]
    value = F(1)
    for c in range(len(a)):
        p = next((r for r in range(c, len(a)) if a[r][c]), None)
        if p is None:
            return F(0)
        if p != c:
            a[c], a[p] = a[p], a[c]
            value = -value
        value *= a[c][c]
        for r in range(c + 1, len(a)):
            f = a[r][c] / a[c][c]
            a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return value


# Orrick's Gram matrices at D = 320, as graphs of the entries of absolute value three.
# Vertices 0..4 form the five-vertex block, 5..10 the three blocks of size two.
FIVE_BLOCKS = {
    "complete graph": [(i, j) for i in range(5) for j in range(i + 1, 5)],
    "path": [(3, 1), (1, 0), (0, 2), (2, 4)],
    "triangle with a tail": [(0, 1), (1, 2), (0, 2), (0, 3), (3, 4)],
}
for name, edges in FIVE_BLOCKS.items():
    graph = edges + [(5, 6), (7, 8), (9, 10)]
    ok.equal(f"{name}: every row meets an entry of absolute value three", {x for e in graph for x in e}, set(LABELS))
    gram = [[11 if i == j else 3 if (min(i, j), max(i, j)) in graph or (max(i, j), min(i, j)) in graph else -1
             for j in LABELS] for i in LABELS]
    ok.equal(f"{name}: determinant", determinant(gram), (320 * 2 ** 10) ** 2)

# A realization of D = 315 by ten five-label shores (eleven-bit masks).
SHORES = [316, 482, 1178, 1413, 782, 1872, 716, 1353, 1126, 87]
ok.true("five labels each", all(m.bit_count() == 5 for m in SHORES))
ok.equal("determinant with the all-ones row",
         abs(determinant([[1] * 11] + [[m >> i & 1 for i in LABELS] for m in SHORES])), 315)
signs = [[1] * 11] + [[2 * (m >> i & 1) - 1 for i in LABELS] for m in SHORES]
gram = [[sum(x * y for x, y in zip(p, q)) for q in signs] for p in signs]
edges = [(i, j) for i in LABELS for j in LABELS if i < j and gram[i][j] == 3]
ok.true("entries 11, 3 and -1", all(gram[i][j] == (11 if i == j else 3 if (min(i, j), max(i, j)) in edges else -1)
                                    for i in LABELS for j in LABELS))
near = {i: {x for e in edges if i in e for x in e} - {i} for i in LABELS}
isolated = [i for i in LABELS if not near[i]]
centres = [i for i in LABELS if len(near[i]) == 2]
leaves = [i for i in LABELS if len(near[i]) == 1]
ok.equal("two isolated rows and three paths", (len(isolated), len(centres), len(leaves), len(edges)), (2, 3, 6, 6))
ok.true("the paths are disjoint", 0 in isolated and all(near[c] <= set(leaves) for c in centres))
other = next(i for i in isolated if i)
inverse = [F({0: 32, other: 7}.get(i, 3 if i in centres else 6), 300) for i in LABELS]
ok.equal("first column of the inverse Gram matrix",
         [sum(gram[i][j] * inverse[j] for j in LABELS) for i in LABELS], [1] + [0] * 10)
alpha = [sum(inverse[r] * signs[r][i] for r in LABELS) for i in LABELS]
ok.true("balanced weights", sum(alpha) == 1 and all(sum(alpha[i] for i in members(m)) == F(1, 2) for m in SHORES))
s = [int(signs[other][i] == 1) for i in LABELS]
W = [sum((1 if r in centres else 2) for r in centres + leaves if signs[r][i] == 1) for i in LABELS]
ok.equal("weights from s and W", [300 * a for a in alpha], [-20 + 14 * x + 6 * y for x, y in zip(s, W)])
ok.equal("sums of W", (sum(y for x, y in zip(s, W) if x), sum(y for x, y in zip(s, W) if not x), sum(y * y for y in W)),
         (30, 45, 555))
ok.true("this realization has a weight above 1/8", max(alpha) > F(1, 8))

# No solution with all weights at most 1/8: deficits 7 - W and 9 - W
ok.equal("caps", (max(w for w in range(30) if F(14 - 20 + 6 * w, 300) <= F(1, 8)),
                  max(w for w in range(30) if F(-20 + 6 * w, 300) <= F(1, 8))), (7, 9))
ok.equal("largest numerator", (-6 + 6 * 7, -20 + 6 * 9), (36, 34))
ok.true("coverage forces W >= 5 in the second group", -20 + 6 * 4 + 4 * 36 < 150)
five = {tuple(x) for x in combinations_with_replacement(range(6), 5) if sum(x) == 5}
six = {tuple(x) for x in combinations_with_replacement(range(5), 6) if sum(x) == 9}
square = lambda x: sum(t * t for t in x)
ok.equal("required sum of squares of the deficits", 555 - 14 * 30 + 5 * 49 - 18 * 45 + 6 * 81, 56)
ok.equal("largest contribution of the second group", max(map(square, six)), 33)
ok.equal("contributions of the first group from 23 on", {square(x) for x in five if square(x) >= 23}, {25})
ok.true("31 does not occur", 31 not in {square(x) for x in six})
ok.true("no solution", not any(square(x) + square(y) == 56 for x in five for y in six))

# Consequences of the determinant spectrum for the smallest maximum weight above 9/76
spectrum = [*range(1, 269), *range(270, 277), *range(278, 281), *range(282, 287), 288, 291, *range(294, 298),
            304, 312, 315, 320]
ok.equal("38 A - 9 D = 1", max(D for D in range(1, 321) if D % 38 == 21), 287)
ok.true("the values are those with an integer A", all(((9 * D + 1) % 38 == 0) == (D % 38 == 21) for D in range(1, 321)))
ok.equal("largest admissible one", max(D for D in spectrum if D % 38 == 21), 249)
least = min(F(A, 2 * D) for D in spectrum for A in [9 * D // 38 + 1])
ok.equal("first possible maximum weight above 9/76", least, F(59, 498))
ok.done()
