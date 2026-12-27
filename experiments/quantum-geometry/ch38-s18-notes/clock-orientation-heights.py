"""Interval checks for clock-orientation-heights.md.

Needs python-flint (tested with 0.9.0).  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/clock-orientation-heights.py
"""

from itertools import combinations

from flint import acb, arb, ctx

from notes_common import check, finish

ctx.prec = 200
PRIMES = (2, 3, 5, 7, 11, 13)
PI = arb.pi()
g = acb.zeta_zeros(549, 1)[0].imag - acb.zeta_zeros(512, 1)[0].imag
F = {p: 4*arb(p).log() for p in PRIMES}


def dist(x):
    """Distance of x to the nearest multiple of pi."""
    r = x/PI
    return abs(r - int((r + arb(1)/2).floor().unique_fmpz()))*PI


d = {p: dist(g*F[p]) for p in PRIMES}
D = min((d[p]/F[p] for p in PRIMES), key=lambda x: x.mid())
check("g = gamma_549 - gamma_512 = %s" % g.str(12, radius=False), abs(g - arb("47.00257828125675846")) < arb("1e-16"))
check("D = %s, attained only by the clock 13" % D.str(15, radius=False),
      abs(D - arb("0.1528623559452927468308851359")) < arb("1e-27")
      and all(d[p]/F[p] > D for p in PRIMES if p != 13) and D*F[13] < PI/2)
x, y = arb(2)/7, arb(-3)/5
check("sin^2(a) - sin^2(b) = sin(a + b) sin(a - b)", abs(x.sin()**2 - y.sin()**2 - (x + y).sin()*(x - y).sin()) < arb("1e-50"))

# per-edge fits: an edge p < q decides its relative sign iff delta < min(d_p, d_q)/f_q
edge = {(p, q): min(d[p], d[q], key=lambda v: v.mid())/F[q] for p, q in combinations(PRIMES, 2)}


def connected(edges):
    seen, todo = {2}, [2]
    while todo:
        v = todo.pop()
        for a, b in edges:
            for s, t in ((a, b), (b, a)):
                if s == v and t not in seen:
                    seen.add(t)
                    todo.append(t)
    return len(seen) == 6


trees = [t for t in combinations(edge, 5) if connected(t)]
value = {t: min((edge[e] for e in t), key=lambda v: v.mid()) for t in trees}
best = max(value.values(), key=lambda v: v.mid())
winners = [t for t in trees if value[t].overlaps(best)]
check("%d spanning trees; the best per-edge half-width is %s" % (len(trees), best.str(15, radius=False)),
      len(trees) == 1296 and abs(best - arb("0.152079127073940570127671")) < arb("1e-23")
      and all(value[t] < best for t in trees if t not in winners) and best < D)
spokes = {p: edge[(2, p)] for p in (3, 5, 7, 11, 13)}
check("star spokes (2, p), p = 3, 5, 7, 11, decide their signs beyond D: " +
      ", ".join(spokes[p].str(5, radius=False) for p in (3, 5, 7, 11)), all(spokes[p] > D for p in (3, 5, 7, 11)))

# the batch (2, 3), (2, 13): reflection about c = m pi/(2A) for the frequency A of (2, 3)
mids = []
for name, A in (("2 log 6", 2*arb(6).log()), ("2 log(3/2)", 2*(arb(3)/2).log())):
    lo = int(((g - D)*2*A/PI).floor().unique_fmpz())
    for m in range(lo, lo + 3):
        c = m*PI/(2*A)
        if c > g - D and c < g + D:
            mids.append((name, m, c))
        else:
            assert c < g - D or c > g + D
check("only A = 2 log 6 with m = 107 puts a midpoint into the window, 2 A D < pi",
      [(n, m) for n, m, _ in mids] == [("2 log 6", 107)] and 2*2*arb(6).log()*D < PI)
c = mids[0][2]
room = D - abs(c - g)
need = (dist(c*F[2])/F[13], dist(c*F[13])/F[2])
check("|x| <= %s, but (2, 13) needs %s or %s" % (room.str(12, radius=False), need[0].str(12, radius=False), need[1].str(12, radius=False)),
      abs(room - arb("0.0525636087450498445511859")) < arb("1e-24") and min(need, key=lambda v: v.mid()) > room
      and abs(need[0] - arb("0.120414900462591297522078")) < arb("1e-23"))
finish()
