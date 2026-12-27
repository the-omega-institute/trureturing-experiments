#!/usr/bin/env python3
"""Second reader: the support bound e - lambda mu <= c^2 tested against every lattice control, near the transition.

A control moves on the lattice x = i/k, y = j/k, P = p/(2k^2), 0 <= P <= 1, 0 <= x, y <= H, slopes -1, 0, 1.
U(i,j,p) = largest total of  integral(x^2 - y^2 - lambda x - s)  over walks starting there. If U is finite, no
closed lattice control has e - lambda mu > s. The last sweep changes nothing, so U(a) >= w(a,b) + U(b) holds on
every edge: this is the certificate, in plain integers. It is evidence for the bound (all shapes, but lattice
controls only), not a proof of it.
Requires: Python 3 and numpy.
Last line: RESULT: as stated / RESULT: FAILED.   Exit status 0 / 1.
"""
import sys
from fractions import Fraction as Q
from math import isqrt

import numpy as np


def stopped(kind, value, trace):
    """an exception also ends with the failure line; the interpreter then exits with status 1"""
    sys.__excepthook__(kind, value, trace)
    print('RESULT: FAILED')


sys.excepthook = stopped

FAILED = []


def check(text, value, note=""):
    ok = bool(value)
    if not ok:
        FAILED.append(text)
    print(("  ok    " if ok else "  FAIL  ") + text + (("   [" + note + "]") if note else ""), flush=True)


def must_fail(text, value):
    check("control, wrong statement is rejected: " + text, not value)


def search(k, height, lam, s, sweeps=1200, width=1):
    """returns (converged, number of sweeps, states, edges, max of U / scale)"""
    N = int(Q(height) * k)                       # largest lattice height
    pmax = int(Q(width) * 2 * k * k)
    den = lam.denominator * s.denominator
    ln, sn = lam.numerator * s.denominator, s.numerator * lam.denominator
    # step reward times 6 k^3 den:  den(2(i^2+ii'+i'^2) - 2(j^2+jj'+j'^2)) - 3 k ln (i+i') - 6 k^2 sn
    big = den * 6 * (N + 1) ** 2 * 4
    assert big * sweeps < 2 ** 62
    U = np.zeros(((N + 1) * (N + 1), pmax + 1), dtype=np.int64)
    plan, edges = [], 0
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            for diff in range(-N, N + 1):
                shift = 2 * diff + di - dj                     # change of p
                if abs(shift) > pmax:
                    continue
                i = np.arange(max(0, diff), min(N, N + diff) + 1)
                j = i - diff
                good = (i + di >= 0) & (i + di <= N) & (j + dj >= 0) & (j + dj <= N)
                i, j = i[good], j[good]
                if len(i) == 0:
                    continue
                p0, p1 = max(0, -shift), min(pmax, pmax - shift)
                # x - y changes sign inside the step: P leaves the segment between its end values by a quarter of 1/k^2
                if diff == 1 and di - dj == -2:
                    p1 = min(p1, pmax - 1)
                if diff == -1 and di - dj == 2:
                    p0 = max(p0, 1)
                if p0 > p1:
                    continue
                i2, j2 = i + di, j + dj
                w = den * (2 * (i * i + i * i2 + i2 * i2) - 2 * (j * j + j * j2 + j2 * j2)) - 3 * k * ln * (i + i2) - 6 * k * k * sn
                plan.append((i * (N + 1) + j, i2 * (N + 1) + j2, p0, p1 + 1, shift, w.astype(np.int64)[:, None]))
                edges += len(i) * (p1 - p0 + 1)
    for n in range(1, sweeps + 1):
        changed = False
        for src, dst, p0, p1, shift, w in plan:
            cand = U[dst, p0 + shift:p1 + shift] + w
            cur = U[src, p0:p1]
            if (cand > cur).any():
                changed = True
                U[src, p0:p1] = np.maximum(cur, cand)
        if not changed:
            return True, n, U.size, edges, float(U.max()) / (6 * k ** 3 * den)
    return False, sweeps, U.size, edges, float(U.max()) / (6 * k ** 3 * den)


def lam_of(c):
    return 3 * (1 - c) ** 2 / (2 * (2 - c))


def cycle_rate(b, c, lam):
    """mean of x^2 - y^2 - lambda x on the shared-height cycle with free b, c"""
    G = 2 * b + Q(2, 3) - c - c ** 3 / 3
    L = 2 * (b + 1) + 1 / c - c
    return (G - lam * (b + 1) ** 2) / L


print("1. Heights c where the lattice contains the corners of the return, any shape of control allowed")
for c, k, H in ((Q(1, 10), 10, Q(5, 2)), (Q(1, 10), 20, Q(5, 2)), (Q(3, 10), 10, Q(3)), (Q(3, 5), 5, Q(5)), (Q(4, 5), 5, Q(9))):
    lam, s = lam_of(c), c * c
    conv, n, states, edges, top = search(k, H, lam, s)
    b_exact = 2 * (1 + c) * (2 - c) / (3 * (1 - c)) - 1
    b_lat = Q(round(b_exact * k), k)
    best = cycle_rate(b_lat, c, lam)
    check("c = %s, lambda = %s, step 1/%d, heights up to %s: no lattice control has e - lambda mu above c^2 = %s" % (c, lam, k, H, s), conv,
          "%d states, %d edges, %d sweeps, largest U = %.3f" % (states, edges, n, top))
    check("    the lattice cycle b = %s (exact b = %.6f) comes within %.2e of c^2 from below" % (b_lat, float(b_exact), float(s - best)), 0 <= s - best < Q(1, 1000))

print("2. The support line used at the transition: lambda = 129/200")
# c solves 3(1-c)^2 = 2 lambda (2-c), that is 300 c^2 - 471 c + 42 = 0 for lambda = 129/200; enclose c in rationals
lam = Q(129, 200)
A2, B2, C2 = 300, -471, 42
disc = B2 * B2 - 4 * A2 * C2
r0 = isqrt(disc * 10 ** 40)
c_hi = Q(-B2 * 10 ** 20 - r0, 2 * A2 * 10 ** 20)
c_lo = Q(-B2 * 10 ** 20 - r0 - 1, 2 * A2 * 10 ** 20)
f = lambda c: 3 * (1 - c) ** 2 - 2 * lam * (2 - c)
check("the enclosure of c is correct", f(c_lo) > 0 > f(c_hi) or f(c_lo) >= 0 >= f(c_hi), "c = %.12f" % float(c_lo))
s_up = Q(int(c_hi * c_hi * 10 ** 7) + 1, 10 ** 7)
conv, n, states, edges, top = search(20, Q(5, 2), lam, s_up)
check("step 1/20: no lattice control has e - lambda mu above %s (c^2 rounded up at the seventh decimal)" % s_up, conv,
      "%d states, %d edges, %d sweeps" % (states, edges, n))
# the line e - lambda mu <= s alone, put into mu = sqrt(e)/2
from decimal import Decimal, getcontext
getcontext().prec = 40
l, sd = Decimal(129) / 200, Decimal(s_up.numerator) / s_up.denominator
root = (l / 2 + (l * l / 4 + 4 * sd).sqrt()) / 2
print("        this one support line, if true for all controls, gives kappa_c > %s" % (2 / (root * root)).quantize(Decimal("1.00000")))

print("3. Controls")
lam, s = lam_of(Q(1, 10)), Q(1, 100)
conv, *_ = search(10, Q(5, 2), lam, s - Q(1, 2000), sweeps=400)
must_fail("c = 1/10 with c^2 lowered by 1/2000 (the search then has a positive cycle and must not settle)", conv)
conv, *_ = search(10, Q(5, 2), lam, s, sweeps=400, width=Q(21, 20))
must_fail("c = 1/10 in a strip of width 21/20", conv)
print("RESULT: " + ("FAILED" if FAILED else "as stated"))
sys.exit(1 if FAILED else 0)
