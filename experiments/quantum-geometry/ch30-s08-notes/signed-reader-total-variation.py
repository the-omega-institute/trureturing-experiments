#!/usr/bin/env python3
"""Smallest total variation between two noisy signed reports of a gate address.

Python standard library, integer and rational arithmetic only.
See signed-reader-total-variation.md.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product

checks = 0


def check(name, ok):
    global checks
    if not ok:
        raise SystemExit("FAIL " + name)
    checks += 1
    print("ok  ", name)


def mul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def center(w, q5):
    """20 Re H_w(q) for q = q5/5."""
    a, b, c, d, e, f = w
    return mul(mul((1, a, b, c), q5), (1, -d, -e, -f))[0]


V, JV = (0, 0, -3, 4), (0, 0, -4, -3)
TABLE = {(-16, 12): (3, 1, 0, 0), (-14, -2): (0, 8, 0, 0), (-12, -16): (0, 4, 0, 0),
         (-2, 14): (8, 0, 0, 0), (0, 0): (1, 3, 8, 4), (2, -14): (0, 0, 8, 0),
         (12, 16): (4, 0, 0, 0), (14, 2): (0, 0, 0, 8), (16, -12): (0, 0, 0, 4)}
ADDRESSES = sorted(product((-1, 1), repeat=6))
groups = {}
for w in ADDRESSES:
    groups.setdefault((center(w, V), center(w, JV)), []).append(w)
check("the 64 addresses give the nine scalar pairs of the table with the listed counts",
      {k: len(x) for k, x in groups.items()} == {k: sum(x) for k, x in TABLE.items()})
label = {}
for k, ws in groups.items():
    names = [l for l, n in enumerate(TABLE[k]) for _ in range(n)]
    label.update(zip(ws, names))            # ws is in lexicographic order, -1 first


def masses(sign, q, weight):
    m = Counter()
    for w in ADDRESSES:
        m[sign*center(w, q), label[w]] += weight(w)
    return +m


def flips(l, m):
    return (l ^ m) & 1, (l ^ m) >> 1        # right bit, left bit


def fits(a, b):
    return abs(a[0]-b[0]) <= 14


def cost(a, b):
    return sum(flips(a[1], b[1])) if fits(a, b) else 2


check("all centers are even integers, so error intervals of half-width in [7/20,2/5) meet "
      "exactly when centers differ by at most 14/20",
      all(x % 2 == 0 for k in TABLE for x in k))

# ---- lower bound: dual potentials on the nodes (center, label)
LEFT = {(-16, 3): -1, (-14, 3): -1, (-12, 0): -1, (-2, 2): -2, (0, 0): -3, (0, 1): -2, (0, 2): -2,
        (0, 3): -3, (2, 0): -3, (12, 1): -2, (14, 1): -2, (16, 0): -3, (16, 1): -2}
RIGHT = {(-16, 1): 2, (-14, 2): 2, (-12, 3): 1, (-2, 1): 2, (0, 0): 1, (0, 1): 2, (0, 2): 2,
         (0, 3): 1, (2, 3): 3, (12, 0): 3, (12, 1): 2, (14, 0): 3, (16, 0): 3}
one = masses(-1, V, lambda w: 1), masses(1, JV, lambda w: 1)
check("potentials are defined on all nodes", set(LEFT) == set(one[0]) and set(RIGHT) == set(one[1]))
check("L + R <= cost on every pair of nodes",
      all(LEFT[a]+RIGHT[b] <= cost(a, b) for a in LEFT for b in RIGHT))
tot = [sum((LEFT[-center(w, V), label[w]] + RIGHT[center(w, JV), label[w]])*k(w) for w in ADDRESSES)
       for k in (lambda w: 1, lambda w: w[4])]
check("their sums with weights 1 and e are 14 and -18", tot == [14, -18])
check("with address masses 17 (e=-1) and 15 (e=+1) the completed cost is at least 242",
      16*tot[0]-tot[1] == 242)
check("flip budgets are 160 + 64 = 224, so at least (242-224)/2 = 9 units stay unmatched",
      F(10, 64)*1024 == 160 and F(4, 64)*1024 == 64 and (242-224)/2 == 9)

# ---- matching flows: left center, left label, right center, right label, amount
EVEN = """
    -16 3 -12 3 4; -14 3 -16 1 2; -14 3 0 2 2; -14 3 0 3 4; -12 0 -16 1 2;
    -12 0 -2 1 1; -12 0 0 0 1; -2 2 0 2 6; -2 2 2 3 2; 0 0 12 0 1;
    0 1 -2 1 3; 0 2 -14 2 8; 0 3 2 3 4; 2 0 12 0 2; 2 0 14 0 6;
    12 1 -2 1 4; 14 1 0 1 3; 14 1 2 3 2; 14 1 12 1 1; 14 1 16 0 2;
    16 0 14 0 2; 16 0 16 0 1; 16 1 16 0 1;
"""
TILT = """
    -16 3 -2 1 3; -14 3 -12 3 4; -14 3 0 3 2; -12 0 0 0 2; -12 0 0 1 3;
    -12 0 2 3 1; -2 2 0 2 4; 0 0 14 0 2; 0 1 -2 1 1; 0 1 14 0 3;
    0 2 -14 2 4; 0 2 0 2 4; 0 3 2 3 2; 2 0 14 0 7; 2 0 16 0 5;
    14 1 0 1 1; 14 1 12 0 3; 16 0 12 0 1; 16 0 16 0 3;
"""


def read(text):
    f = Counter()
    for item in text.replace("\n", " ").split(";"):
        if item.strip():
            a, i, b, j, n = map(int, item.split())
            f[(a, i), (b, j)] += n
    return f


def audit(f, weight):
    """Matched mass and flips, after checking capacities and compatibility."""
    ml, mr = masses(-1, V, weight), masses(1, JV, weight)
    out, inn, r, l = Counter(), Counter(), 0, 0
    for (a, b), n in f.items():
        assert n > 0 and fits(a, b)
        out[a] += n
        inn[b] += n
        x, y = flips(a[1], b[1])
        r, l = r+n*x, l+n*y
    assert all(out[a] <= ml[a] for a in out) and all(inn[b] <= mr[b] for b in inn)
    return sum(f.values()), r, l


even, tilt = read(EVEN), read(TILT)
check("equal weights: a flow matches all 64 units with 10 right and 4 left flips, so the laws can coincide",
      audit(even, lambda w: 1) == (64, 10, 4))
check("weights 1-e: a flow matches 55 of 64 units with 10 right and 4 left flips",
      audit(tilt, lambda w: 1-w[4]) == (55, 10, 4))
mix = Counter()
for f, k in ((even, 15), (tilt, 1)):
    for edge, n in f.items():
        mix[edge] += k*n
check("weights 17/15: the mixture matches 1015 of 1024 units with 160 right and 64 left flips",
      audit(mix, lambda w: 16-w[4]) == (1015, 160, 64))

# ---- without labels, or after squaring
for name, weight in (("equal", lambda w: 1), ("1-e", lambda w: 1-w[4])):
    a = sorted(x for (x, _), n in masses(-1, V, weight).items() for _ in range(n))
    b = sorted(x for (x, _), n in masses(1, JV, weight).items() for _ in range(n))
    check(f"labels erased, weights {name}: matching in order has center gap at most "
          f"{max(abs(x-y) for x, y in zip(a, b))}/20", max(abs(x-y) for x, y in zip(a, b)) <= 14)
gap = max(abs(abs(x)-abs(y)) for x, y in groups)
check(f"squares: at each address the two magnitudes differ by at most {gap}/20", gap <= 14)
print(f"PASS {checks} checks")
