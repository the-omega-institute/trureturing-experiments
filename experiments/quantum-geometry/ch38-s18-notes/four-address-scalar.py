"""Best pair of zeta zeros for one scalar reading, for sections 4 and 5 of four-address-intensities.md.

Needs numpy and python-flint (tested with 0.9.0).  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/four-address-scalar.py
"""

from collections import defaultdict
from itertools import combinations
from math import prod

import numpy as np
from flint import acb, arb, ctx

from notes_common import check, finish

ctx.prec = 176
PRIMES = (2, 3, 5, 7, 11, 13)
FIRST, COUNT = 270, 380
ZEROS = [z.imag for z in acb.zeta_zeros(FIRST, COUNT)]
RATES = [2*arb(prod(p for k, p in enumerate(PRIMES) if h >> k & 1)).log() for h in range(64)]
ROLE = [bin(h & (h >> 3)).count("1") % 2 for h in range(64)]


def record(menu):
    a, b, c, d = sorted(menu, key=ROLE.__getitem__)
    groups = [[], [], []]
    for bit in range(6):
        k = next(j for j, x in enumerate((b, c, d)) if not (a ^ x) >> bit & 1)
        groups[k].append((bit + 1)*(-1 if a >> bit & 1 else 1))
    lines = [tuple(x if g[0] > 0 else -x for x in g) for g in groups]
    return (lines[0],) + tuple(sorted(lines[1:]))


classes = defaultdict(list)
for a, b, c in combinations(range(64), 3):
    d = a ^ b ^ c
    if d > c and (a ^ b) | (a ^ c) == 63 and ROLE[a] + ROLE[b] + ROLE[c] + ROLE[d] == 2:
        classes[record((a, b, c, d))].append((a, b, c, d))
MENUS = [tuple(sorted(group[0], key=ROLE.__getitem__)) for group in classes.values()]
check("654 different functions", len(MENUS) == 654)

# --- all 72010 pairs in double precision; the error of every value is far below 1e-10 -------------------------------------
heights = np.array([float(g) for g in ZEROS])
rates = np.array([float(r) for r in RATES])/np.pi
roles = np.array(ROLE)/2
index = np.array(MENUS)
gaps = {}
for i in range(COUNT - 1):
    x = ((heights[i + 1:] - heights[i])[:, None]*rates + roles) % 1
    s = x[:, index]
    best = np.full(s.shape[:2], 9.)
    for k in (0, 2):
        centre = (s[:, :, k] + s[:, :, k + 1])/2
        t = np.sin(np.pi*(s - centre[:, :, None]))**2
        for z in (t, 1 - t):
            u, v = z[:, :, :2].max(axis=2), z[:, :, 2:].max(axis=2)
            best = np.minimum(best, u*v/(u + v))
    values = np.sort(np.sqrt(best), axis=1)
    for j, g in enumerate(np.diff(values, axis=1).min(axis=1)):
        gaps[FIRST + i, FIRST + i + 1 + j] = g
ranked = sorted(gaps, key=gaps.get, reverse=True)
check("72010 pairs; only (372, 552) has a least gap above 7.2e-7, the next one is %s with %.6g"
      % (ranked[1], gaps[ranked[1]]), len(gaps) == 72010 and ranked[0] == (372, 552) and gaps[ranked[1]] < 7.1e-7)


# --- the best pair with interval arithmetic -----------------------------------------------------------------------------------


def extreme(items, largest):
    """Largest or smallest value and an enclosure of its one-sided derivatives."""
    value = items[0][0]
    for v, _ in items[1:]:
        value = value.max(v) if largest else value.min(v)
    slope = None
    for v, d in items:
        if v.overlaps(value):
            slope = d if slope is None else slope.union(d)
    return value, slope


def reading(menu, g):
    """L and its derivative with respect to the difference g of the two heights."""
    angles = [RATES[h]*g + arb.pi()*ROLE[h]/2 for h in menu]
    out = []
    for k in (0, 2):
        for flip in (0, 1):
            centre = (angles[k] + angles[k + 1] + flip*arb.pi())/2
            speed = (RATES[menu[k]] + RATES[menu[k + 1]])/2
            waves = [((x - centre).sin()**2, (2*(x - centre)).sin()*(RATES[h] - speed)) for h, x in zip(menu, angles)]
            (a, da), (b, db) = extreme(waves[:2], True), extreme(waves[2:], True)
            y = (a*b/(a + b)).sqrt()
            out.append((y, (b*b*da + a*a*db)/(2*y*(a + b)**2)))
    return extreme(out, False)


g0 = ZEROS[552 - FIRST] - ZEROS[372 - FIRST]
rank = sorted(((reading(m, g0)[0], m) for m in MENUS), key=lambda r: r[0].mid())
steps = [(y - x, m, n) for (x, m), (y, n) in zip(rank, rank[1:])]
delta, low, high = min(steps, key=lambda r: r[0].mid())
check("least gap at (372, 552): %s between %s and %s" % (delta.str(17, radius=False), sorted(low), sorted(high)),
      abs(delta - arb("7.2888526960297531264e-7")) < arb("1e-25") and all(s[0] > 0 for s in steps)
      and sorted(low) == [13, 30, 34, 49] and sorted(high) == [6, 21, 41, 58])
check("half of it: %s" % (delta/2).str(17, radius=False), abs(delta/2 - arb("3.6444263480148765632e-7")) < arb("1e-25"))

# --- errors of the height up to 1e-8 -------------------------------------------------------------------------------------------
limit = arb(1)/10**8
drift = 2*arb(30030).log()*limit
others = min((s[0] for s in steps if s[1] != low), key=lambda v: v.mid()) - drift
check("all other gaps stay above %s" % others.str(6), others > arb("7.95e-7") > delta and delta > drift)
whole = g0 + (-limit).union(limit)
down, up = reading(low, whole)[1], reading(high, whole)[1]
check("both functions decrease, the upper one faster", down < 0 and up < 0 and up - down < 0)
own = (reading(high, g0 + limit)[0] - reading(low, g0 - limit)[0])/2
same = (reading(high, g0 + limit)[0] - reading(low, g0 + limit)[0])/2
check("height error 1e-8: %s with separate heights, %s with one common height" % (own.str(12, radius=False), same.str(12, radius=False)),
      abs(own - arb("3.44583554441272741e-7")) < arb("1e-22") and abs(same - arb("3.64440090276660194e-7")) < arb("1e-22"))
finish()
