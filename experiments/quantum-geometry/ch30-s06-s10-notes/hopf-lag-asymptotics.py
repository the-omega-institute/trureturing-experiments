"""Exact checks behind the lag asymptotics of the two Hopf probes (section 30.6).

Run with Python 3.10 or later, standard library only:
python3 experiments/quantum-geometry/ch30-s06-s10-notes/hopf-lag-asymptotics.py

1. The sign of cos(2 pi x) has autocorrelation 1 - 4||s|| (exact, rational shifts).
2. The directed parity loss of three independent phases with shifts s_p equals
   (1 - prod_p (1 - 4||s_p||)) / 4, by exact cell counting on a grid.
3. F(1/(4 log 7)) = 1/4.
4. The expansion (H - t)/(2 pi) = k/L - (k/L^2) log u + O(k/L^3) of the
   smooth zero count, at sample heights.
"""

import sys
from fractions import Fraction
from itertools import product
from math import log, log1p, pi

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label, flush=True)
    if not condition:
        sys.exit(1)


def dist(x):
    x = x % 1
    return min(x, 1 - x)


def sign_cells(n):
    """Sign of cos(2 pi x) on the cells [i/n, (i+1)/n], n divisible by 4."""
    return [1 if (i < n // 4 or i >= 3 * n // 4) else -1 for i in range(n)]


n = 28
sg = sign_cells(n)

# 1. autocorrelation
ok = all(Fraction(sum(sg[i] * sg[(i + a) % n] for i in range(n)), n) == 1 - 4 * dist(Fraction(a, n))
         for a in range(n))
check(f"square-wave autocorrelation equals 1 - 4||s|| for all {n} shifts a/{n}", ok)

# 2. directed parity loss on 343 shifts
parity = {}
for cell in product(range(n), repeat=3):
    parity[cell] = (sg[cell[0]] * sg[cell[1]] * sg[cell[2]] < 0)
ok = True
for shift in product(range(0, n, 4), repeat=3):
    hits = sum(1 for c in parity if not parity[c]
               and parity[tuple((c[i] + shift[i]) % n for i in range(3))])
    prod_ = Fraction(1)
    for a in shift:
        prod_ *= 1 - 4 * dist(Fraction(a, n))
    ok &= Fraction(hits, n ** 3) == (1 - prod_) / 4
check("directed loss P(B=0, B'=1) = (1 - prod(1 - 4||s_p||))/4 on all 343 shifts", ok)


def F(v):
    out = 1.0
    for p in (7, 11, 13):
        out *= 1 - 4 * dist(v * log(p))
    return (1 - out) / 4


check("F(1/(4 log 7)) = 1/4 to rounding", abs(F(1 / (4 * log(7))) - 0.25) < 1e-12)
check("F is (log 1001)-Lipschitz on a fine grid",
      all(abs(F((i + 1) * 1e-4) - F(i * 1e-4)) <= log(1001) * 1e-4 + 1e-12 for i in range(20000)))


# 4. smooth zero count M(t) = (t/2pi)(log(t/2pi) - 1): solve M(t + h) - M(t) = k
def increment(t, h):
    """M(t + h) - M(t) without cancellation."""
    return (h * log((t + h) / (2 * pi)) + t * log1p(h / t) - h) / (2 * pi)


def advance(t, k):
    h = 2 * pi * k / log(t / (2 * pi))
    for _ in range(60):
        h -= (increment(t, h) - k) / (log((t + h) / (2 * pi)) / (2 * pi))
    return h


ok = True
for T in (1e12, 1e18):
    L = log(T / (2 * pi))
    for c in (0.1, 1.0):
        k = c * L * L
        for u in (0.1, 0.5, 1.0):
            h = advance(u * T, k)
            approx = k / L - k / L ** 2 * log(u)
            ok &= abs(h / (2 * pi) - approx) <= k * (1 + log(u) ** 2) / L ** 3
check("(H - t)/(2 pi) = k/L - (k/L^2) log u within k(1 + log^2 u)/L^3 at T = 1e12, 1e18", ok)

print(f"PASS {CHECKS} checks")
