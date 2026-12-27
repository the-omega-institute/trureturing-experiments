#!/usr/bin/env python3
"""Cut certificates under restrictions on the light labels, for contact-bases.md.

Standard library only; the run takes about a second.
"""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement

from layers import Checks, by_classes, certify, rank, shores_of

ok = Checks()


def labels(text):
    """'1/2,3' -> [[0], [1, 2]]"""
    return [[int(x) - 1 for x in part.split(",")] for part in text.split("/")]


def numbers(text):
    return [int(x) for x in text.split(",")]


def check(shores, groups, u, v):
    return certify(shores, *by_classes(labels(groups), numbers(u), numbers(v)))


# (2^7,1^4)/18: a light label a implies a heavy label j (j lies in every chosen shore containing a)
SEVEN = shores_of([2] * 7 + [1] * 4)
ok.equal("(2^7,1^4)/18: four heavy and one light label",
         {((m & 127).bit_count(), (m >> 7).bit_count()) for m in SEVEN}, {(4, 1)})
for implied, groups, u, v, bound, layers in (
    ({8: (1, 2, 3, 4)}, "1/2/3/4/5,6,7/8/9,10,11", "-42,-42,-42,-42,-42,-21,-21",
     "4,4,4,11,0,3,4,4,11,0,3,4,11,0,3,11,0,3,18,7,3,0,12", F(55, 63), 1044),
    ({8: (1,), 9: (1,)}, "1/2,3,4,5,6,7/8/9/10,11", "-180,-180,-90,-90,-90",
     "22,0,0,48,56,16,18,6,0,3,3,48", F(13, 15), 1038),
    ({8: (1,), 9: (2,)}, "1/2/3,4,5,6,7/8/9/10,11", "-132,-132,-132,-66,-66,-66",
     "25,25,0,42,21,28,45,0,27,28,21,24,3,0,3,0,24", F(173, 198), 1054),
):
    kept = [m for m in SEVEN if all(m >> (j - 1) & 1 for a, js in implied.items() if m >> (a - 1) & 1 for j in js)]
    ok.equal(f"(2^7,1^4)/18 with {implied}", check(kept, groups, u, v), (bound, layers))
    ok.true("below 7/8", bound < F(7, 8))

# (4^5,3^4,2^2)/36: T1 and T2 are the heavy labels omitted next to the first and second light label
FIVE = shores_of([4] * 5 + [3] * 4 + [2] * 2)
ok.equal("(4^5,3^4,2^2)/36: shore kinds",
         {((m & 31).bit_count(), (m >> 5 & 15).bit_count(), (m >> 9).bit_count()) for m in FIVE},
         {(3, 2, 0), (4, 0, 1)})
CASES = [(a, b, k) for a in range(1, 6) for b in range(a, 9 - a) if b <= 5
         for k in range(max(0, a + b - 5), a + 1)]
ok.equal("cases", len(CASES), 26)
CERTIFICATES = {
    (1, 1, 0): ("1/2/3,4,5/6,7,8,9/10/11", "-12,-12,-12,-3,-6,-6", "12,6,0,6,0,6,0,0,6,0,1,0,0,0,0,0,0", F(6, 7)),
    (1, 1, 1): ("1/2,3,4,5/6,7,8,9/10/11", "-1,-1,0,-1,0", "1,0,1,0,0,0,0,0,0,0,0,0", F(5, 6)),
    (1, 2, 0): ("1/2,3/4,5/6,7,8,9/10/11", "-6,-6,-6,-2,-6,0", "4,4,0,6,0,0,0,0,2,0,0,1,2,0,0,0,0,0", F(19, 22)),
    (1, 2, 1): ("1/2/3,4,5/6,7,8,9/10/11", "-21,-21,-21,-6,-15,-6",
                "18,12,0,15,0,6,0,3,6,0,2,3,0,0,0,0,0", F(43, 50)),
    (1, 3, 0): ("1/2,3,4/5/6,7,8,9/10/11", "-36,-36,-36,-15,-30,-6",
                "20,18,0,30,0,4,2,2,12,2,9,12,0,0,0,0,0", F(20, 23)),
    (1, 3, 1): ("1/2,3/4,5/6,7,8,9/10/11", "-6,-6,-6,-2,-6,0", "4,4,0,6,0,0,0,0,2,0,0,1,2,0,0,0,0,0", F(19, 22)),
    (1, 4, 0): ("1/2,3,4,5/6,7,8,9/10/11", "-2,-2,-1,-2,0", "2,1,2,0,0,0,0,0,0,0,0,0", F(7, 8)),
    (1, 4, 1): ("1/2,3,4/5/6,7,8,9/10/11", "-36,-36,-36,-15,-30,-6",
                "20,18,0,30,0,4,2,2,12,2,9,12,0,0,0,0,0", F(20, 23)),
    (1, 5, 1): ("1/2,3,4,5/6,7,8,9/10/11", "-2,-2,-1,-2,0", "2,1,2,0,0,0,0,0,0,0,0,0", F(7, 8)),
    (2, 2, 0): ("1,2/3,4/5/6,7,8,9/10/11", "-72,-72,-72,-54,-36,-36",
                "26,26,8,8,18,0,26,8,8,0,18,22,0,0,15,0,0,0", F(283, 324)),
    (2, 2, 1): ("1/2/3/4,5/6,7,8,9/10/11", "-80,-80,-80,-80,-40,-40,-40",
                "52,52,30,1,16,16,44,22,1,24,0,22,1,0,24,0,18,0,2,3,0,1,0", F(279, 320)),
    (2, 2, 2): ("1,2/3,4,5/6,7,8,9/10/11", "-8,-8,-3,-4,-4", "8,4,0,2,2,0,1,0,0,0,0,0,0", F(13, 15)),
    (2, 3, 2): ("1,2/3/4,5/6,7,8,9/10/11", "-88,-88,-88,-44,-64,-24",
                "60,44,30,1,32,8,14,1,0,24,0,20,2,8,3,1,0,0", F(307, 352)),
    (3, 3, 3): ("1,2,3/4,5/6,7,8,9/10/11", "-16,-16,-12,-8,-8", "4,2,1,4,4,0,4,2,4,3,0,1,0", F(7, 8)),
}
for (a, b, k), (groups, u, v, bound) in CERTIFICATES.items():
    omitted = {9: set(range(a)), 10: set(range(k)) | set(range(a, a + b - k))}
    kept = [m for m in FIVE if all(not m >> light & 1 or not {i for i in range(5) if not m >> i & 1} - T
                                   for light, T in omitted.items())]
    ok.equal(f"(4^5,3^4,2^2)/36 case {a, b, k}", check(kept, groups, u, v)[0], bound)
    ok.true("at most 7/8", bound <= F(7, 8))
rest = [c for c in CASES if c not in CERTIFICATES]
ok.equal("cases without a certificate", len(rest), 12)

# Graphs on the four medium labels in which every component contains an odd cycle
EDGES = list(combinations(range(4), 2))


def odd(graph):
    """The unsigned incidence rows have rank four exactly when every component has an odd cycle."""
    return rank([[int(i in e) for i in range(4)] for e in graph]) == 4


ok.true("three edges never suffice", not any(odd(g) for g in combinations_with_replacement(EDGES, 3)))
four = [g for g in combinations_with_replacement(EDGES, 4) if odd(g)]
ok.true("four edges: a triangle with a pendant edge",
        all(len(set(g)) == 4 and sorted(sum(i in e for e in g) for i in range(4)) == [1, 2, 2, 3] for g in four))
five = [g for g in combinations_with_replacement(EDGES, 5) if odd(g)]
ok.true("five edges: one edge missing, or a triangle with pendant edge and one edge doubled",
        all(len(set(g)) == 5 or (len(set(g)) == 4 and odd(sorted(set(g)))) for g in five))
ok.equal("cases left by the graph", sorted(c for c in rest if 10 - c[0] - c[1] >= 4),
         [(2, 3, 0), (2, 3, 1), (2, 4, 1), (2, 4, 2), (3, 3, 1), (3, 3, 2)])
ok.done()
