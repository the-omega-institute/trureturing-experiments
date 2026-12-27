"""Finite checks for gate-vector-and-clock-edges.md.

Needs python-flint (tested with 0.9.0).  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/gate-vector-and-clock-edges.py
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import log, sin

from flint import acb, arb, ctx

from notes_common import check, conj, finish, qmul

ctx.prec = 128
PRIMES = (2, 3, 5, 7, 11, 13)
EDGES = tuple(combinations(range(6), 2))
ROUTES = ((745, 144, 0, 0), (756, 65, 0, 0))
WORDS = tuple(product((1, -1), repeat=6))
check("both routes have the norm 575761 = 3181 * 181", all(sum(x*x for x in q) == 575761 == 3181*181 for q in ROUTES))


def vector(r, w, n):
    """16 * 575761 times the image of n, for u = (1, w1, w2, w3)/2 and v = (1, w4, w5, w6)/2."""
    q = qmul(qmul((1,) + w[:3], ROUTES[r]), conj((1,) + w[3:]))
    return qmul(qmul(q, (0,) + n), conj(q))[1:]


def groups(n):
    out = defaultdict(list)
    for r in (0, 1):
        for w in WORDS:
            out[vector(r, w, n)].append((r, w))
    return out


def cut(a, b):
    """Edges whose relative sign differs between two words."""
    return frozenset(e for e in EDGES if a[e[0]]*a[e[1]] != b[e[0]]*b[e[1]])


def cuts(g):
    return {cut(a[1], b[1]) for c in g.values() for a, b in combinations(c, 2)}


SCALE = 16*575761
A = groups((1, 0, 0))
ok = all(sorted(map(abs, v)) == sorted((0, SCALE*2*a*b//575761, SCALE*(a*a - b*b)//575761))
         for v, c in A.items() for a, b in [ROUTES[c[0][0]][:2]])
check("input axis i: the entries are 0, sin(theta), cos(theta) up to order and signs", ok)
d2 = min(sum((x - y)**2 for x, y in zip(v, w)) for v, c in A.items() for w, e in A.items() if c[0][0] != e[0][0])
check("input axis i: the two routes have the distance 38/181", F(d2, SCALE**2) == F(38, 181)**2)
check("input axis i: 32 vectors with four candidates of one route", len(A) == 32 and all(len(c) == 4 and len({r for r, _ in c}) == 1 for c in A.values()))
C = cuts(A)
one = [e for e in EDGES if all(e in c for c in C)]
two = [p for p in combinations(EDGES, 2) if all(set(p) & c for c in C)]
check("input axis i: no single edge is enough, and (3,7), (5,7) are two that suffice",
      not one and ((1, 3), (2, 3)) in two and all(len(c) > 0 for c in C))
G = groups((1, 2, 4))
check("axis (1,2,4): 64 vectors with two candidates of one route", len(G) == 64 and all(len(c) == 2 and c[0][0] == c[1][0] for c in G.values()))
C = cuts(G)
one = [tuple(PRIMES[i] for i in e) for e in EDGES if all(e in c for c in C)]
check("axis (1,2,4): the single edges that separate all pairs are %s" % one, one == [(3, 5), (11, 13)])

zeros = [z.imag for z in acb.zeta_zeros(270, 380)]
flo = [float(z) for z in zeros]


def factor(i, j, p):
    return abs((4*(zeros[j - 270] - zeros[i - 270])*arb(p).log()).sin())


h, a, b = arb(7)/5, arb(3).log(), arb(5).log()
gap = (2*h*(a + b)).sin()**2 - (2*h*(a - b)).sin()**2
check("two relative signs change the intensity by sin(4 H log p) sin(4 H log q)", gap.overlaps((4*h*a).sin()*(4*h*b).sin()))
for p, q in ((3, 5), (11, 13)):
    x, y = 4*log(p), 4*log(q)
    table = sorted(((abs(sin(x*(flo[j] - flo[i]))*sin(y*(flo[j] - flo[i])))/2, i + 270, j + 270)
                    for i, j in combinations(range(380), 2)), reverse=True)[:2]
    assert table[0][0] - table[1][0] > 1e-9
    value = factor(*table[0][1:], p)*factor(*table[0][1:], q)/2
    print("     edge (%d,%d): the best zeros are %s with the half distance %s" % (p, q, table[0][1:], value.str(12, radius=False)))
    if p == 3:
        check("edge (3,5): the zeros 456 and 468 are best among 72010 pairs, with 0.499990859984...",
              table[0][1:] == (456, 468) and abs(value - arb("0.4999908599845")) < arb("5e-13"))
finish()
