#!/usr/bin/env python3
"""Worst height error in a closed window around 1000, one corrupt block.

Needs python-flint 0.9.0 (ball arithmetic).  See closed-window-height-error.md.
"""
from fractions import Fraction as F
from itertools import permutations
from math import ceil, floor
from flint import arb, ctx

ctx.prec = 192
checks = 0


def check(name, ok):
    global checks
    if not ok:
        raise SystemExit("FAIL " + name)
    checks += 1
    print("ok  ", name)


def near(x, text):
    unit = arb(10)**(-len(text.split(".")[1]))
    return arb(text) <= x and x < arb(text) + unit


# ---- the one-block formula against brute force on rational grids
def one_block(c, r, h):
    d = abs(c-round(c/h)*h)
    return max(0, h*floor(r/h), r-d, h*max(0, floor((c+r)/h)-ceil((c-r)/h))/2)


def alike(x, y, h):
    whole = [q.denominator == 1 for q in ((y-x)/(2*h), (y+x)/(2*h), x/h, y/h)]
    return whole[0] or whole[1] or (whole[2] and whole[3])


n = 0
for h in (F(1), F(3, 2), F(5, 3), F(7, 4)):
    for c in (F(2), F(7, 3), F(10, 3)):
        for i in range(1, 24):
            r = F(i, 12)
            if r >= c:
                continue
            pts = [c-r+F(j, 24) for j in range(int(48*r)+1)]
            got = max((y-x)/2 for k, x in enumerate(pts) for y in pts[k:] if alike(x, y, h))
            assert got == one_block(c, r, h), (h, c, r)
            n += 1
check(f"one-block formula equals the maximum over a rational grid in {n} cases", n > 200)

# ---- thresholds at c = 1000
C = arb(1000)
hh = {p: arb.pi()/(2*arb(p).log()) for p in (2, 3, 5, 7)}
idx = {p: int((C/hh[p]+arb(1)/2).floor().unique_fmpz()) for p in hh}
dist = {p: abs(C-idx[p]*hh[p]) for p in hh}
check("nearest folds 441, 699, 1025, 1239 for the primes 2, 3, 5, 7",
      [idx[p] for p in (2, 3, 5, 7)] == [441, 699, 1025, 1239])
r3 = idx[5]*hh[5]-1000
check("triple (2,3,5): threshold 1025 h_5 - 1000 = 0.390398738475...",
      near(r3, "0.390398738475") and (dist[5]-r3).contains(0))
top = r3+arb("0.01")
check("triple: on [r_3, r_3+0.01] only the fold of 5 matters, so the error is exactly r - r_3",
      all(top < x for x in (dist[2], dist[3], hh[5]/2, hh[3]/2, hh[2]/2)))
rows = sorted(((k*hh[p]+dist[q], k*hh[p], p, q, k) for p, q in permutations(hh, 2) for k in (1, 2)),
              key=lambda t: float(t[0].mid()))
check("quadruple (2,3,5,7): first onset is h_5 + 1239 h_7 - 1000 = 1.133500394459...",
      rows[0][2:] == (5, 7, 1) and rows[0][0] < rows[1][0] and near(rows[0][0], "1.133500394459")
      and idx[7]*hh[7] > 1000)
check("quadruple: the error at the onset is h_5 = 0.97599063...", near(rows[0][1], "0.97599063"))

# ---- amplification of small noise, quadruple, 1/4 <= r <= 1/2
L = {p: arb(p).log() for p in hh}


def speeds(p, g):
    c = (2*L[p]*g).cos()
    return [30*L[p]*abs(34*c+16*s)/(34+16*s*c)**2 for s in (1, -1)]


cells = 1024
for j in range(cells):
    g = C-arb(1)/2+arb(2*j+1)/(2*cells)+arb(0, arb(1)/(2*cells))
    fast = sum(any(v > arb(2)/5 for v in speeds(p, g)) for p in hh)
    assert fast >= 3
check(f"on {cells} closed cells covering [999.5,1000.5] at least three blocks have speed above 2/5", True)

folds = {}
for p in hh:
    lo = int(((C-arb(1)/2)/hh[p]).ceil().unique_fmpz())
    hi = int(((C+arb(1)/2)/hh[p]).floor().unique_fmpz())
    for j in range(lo, hi+1):
        folds[p, j] = j*hh[p]
check("the only folds in [999.5,1000.5] are number 1239 of prime 7 and number 1025 of prime 5",
      set(folds) == {(7, 1239), (5, 1025)})
check("they enter at half-widths 0.1575... < 1/4 and 1/4 < 0.390398738475... < 1/2",
      near(folds[7, 1239]-1000, "0.1575") and arb(1)/4 < r3 and r3 < arb(1)/2)
amp = {}
for (p, j), g in folds.items():
    v = {}
    for q in hh:
        if q != p:
            a, b = speeds(q, g)
            v[q] = a if a > b else b
            assert a > b or b > a
    assert all(v[2] < v[q] for q in v if q != 2) and v[2] < arb(2)/5
    amp[p] = 1/v[2]
check("at both folds prime 2 is the slowest remaining block", True)
check(f"amplification 2.58500002... before fold 1025 enters ({amp[7].str(20)})",
      near(amp[7], "2.58500002"))
check(f"amplification 2.96365061... after it enters ({amp[5].str(20)})", near(amp[5], "2.96365061"))
print(f"PASS {checks} checks")
