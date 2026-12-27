"""Replay for finite-lag-toeplitz-repair.md.

  Part 1  the exact noise example (1, 3/4, -3/4): witness, budget 1/6 and the repaired matrix
  Part 2  centred differences of raw Li coefficients: the rows of D_2, the witness weights
          (2, 4, -2), the radius 1/16 and the identity between adjacent orders
  Part 3  one off-line quartet: z(1 - rho) = 1/z(rho), real moments, and the expansions of
          log R, arg z and |w| used for the lag scale
  Part 4  clusters: the identity behind the two-lag bound, the phase step Delta, and the
          largest unit-circle root multiplicities of 1 + z, 1 + z + z^2, (1 + z + z^2)^2, 1 + 2z

Parts 1 and 2 and the polynomial tests are exact rational arithmetic.  The expansions in Parts 3
and 4 are floating-point evaluations at several heights with stated tolerances; they illustrate
the error terms proved in the note and prove nothing by themselves.  Standard library only.

Run from the repository root:
    python3 experiments/quantum-geometry/appendix-j-s07-and-ch31-s09-notes/finite-lag-toeplitz-repair.py
"""

import cmath
import math
import random
import sys
from fractions import Fraction as Q
from math import comb

CHECKS = 0
FAILURES = 0


def check(label, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    print(("ok   " if ok else "FAIL ") + label)
    FAILURES += not ok


def toeplitz(a):
    n = len(a)
    return [[a[abs(i - j)] for j in range(n)] for i in range(n)]


def quad(T, v):
    return sum(v[i] * T[i][j] * v[j] for i in range(len(v)) for j in range(len(v)))


def corr(v, k):
    return sum(v[i] * v[i + k] for i in range(len(v) - k))


def det(M):
    M = [row[:] for row in M]
    n, d = len(M), Q(1)
    for i in range(n):
        p = next((r for r in range(i, n) if M[r][i] != 0), None)
        if p is None:
            return Q(0)
        if p != i:
            M[i], M[p], d = M[p], M[i], -d
        d *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            M[r] = [x - f * y for x, y in zip(M[r], M[i])]
    return d


def psd(M):
    """Exact test: every principal minor is nonnegative."""
    n = len(M)
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if mask >> i & 1]
        if det([[M[i][j] for j in idx] for i in idx]) < 0:
            return False
    return True


# Part 1 ------------------------------------------------------------------------------------
a = [Q(1), Q(3, 4), Q(-3, 4)]
v = [1, -1, 1]
T = toeplitz(a)
budget = corr(v, 0) + 2 * sum(abs(corr(v, k)) for k in (1, 2))
check("all two-point minors of T(1,3/4,-3/4) are positive", all(a[0] ** 2 - x ** 2 > 0 for x in a[1:]))
check("witness v = (1,-1,1): v^T T v = -3/2 and c0 + 2|c1| + 2|c2| = 9",
      quad(T, v) == Q(-3, 2) and budget == 9)
check("lower bound on the per-lag correction: (3/2)/9 = 1/6", -quad(T, v) / budget == Q(1, 6))
u = [Q(1, 6), Q(-1, 6), Q(1, 6)]
R = toeplitz([x + y for x, y in zip(a, u)])
check("correction (1/6,-1/6,1/6) gives (7/4)(I - v v^T/3), which is PSD",
      R == [[Q(7, 4) * ((i == j) - Q(v[i] * v[j], 3)) for j in range(3)] for i in range(3)] and psd(R))

# Part 2 ------------------------------------------------------------------------------------


def D(r, L, lam):
    """Moments 0..L of order r from raw coefficients lam[1..], lam_0 = 0, lam_{-j} = lam_j."""
    full = lambda j: Q(0) if j == 0 else lam[abs(j)]
    return [(-1) ** (r + 1) * sum((-1) ** (r - h) * comb(2 * r, r + h) * full(n + h)
                                  for h in range(-r, r + 1)) for n in range(L + 1)]


def rows(r, L):
    size = L + r + 1
    out = []
    for n in range(L + 1):
        row = []
        for j in range(1, size):
            lam = [Q(0)] * size
            lam[j] = Q(1)
            row.append(D(r, L, lam)[n])
        out.append(row)
    return out


check("fourth differences, L = 1: rows (8,-2,0) and (-7,4,-1)", rows(2, 1) == [[8, -2, 0], [-7, 4, -1]])
w = [Q(1), Q(1)]
d = [corr(w, 0), 2 * corr(w, 1)]
weights = [sum(d[n] * rows(2, 1)[n][j] for n in range(2)) for j in range(3)]
check("witness (1,1): d = (2,2) and D^T d = (2,4,-2)", d == [2, 2] and weights == [2, 4, -2])
check("moments (5/8,-7/8): v^T T v = -1/2, so the raw radius is at least (1/2)/8 = 1/16",
      quad(toeplitz([Q(5, 8), Q(-7, 8)]), w) == Q(-1, 2) and Q(1, 2) / sum(map(abs, weights)) == Q(1, 16))
shift = [sum(rows(2, 1)[n][j] * x for j, x in enumerate([Q(1, 16), Q(1, 16), Q(-1, 16)])) for n in range(2)]
check("raw correction (1,1,-1)/16 moves (5/8,-7/8) to (1,-1), which is PSD",
      [Q(5, 8) + shift[0], Q(-7, 8) + shift[1]] == [1, -1] and psd(toeplitz([Q(1), Q(-1)])))

random.seed(11605)
ok = True
for _ in range(40):
    r, L = random.randint(1, 4), random.randint(0, 5)
    lam = [Q(0)] + [Q(random.randint(-50, 50), random.randint(1, 9)) for _ in range(L + r + 2)]
    low, high = D(r, L + 1, lam), D(r + 1, L, lam)
    G = [[(i == j) - (i == j + 1) for j in range(L + 1)] for i in range(L + 2)]
    TL1 = toeplitz(low)
    GtTG = [[sum(G[k][i] * TL1[k][l] * G[l][j] for k in range(L + 2) for l in range(L + 2))
             for j in range(L + 1)] for i in range(L + 1)]
    ok &= GtTG == toeplitz(high)
check("40 random raw records: T_L(m^(r+1)) = G^T T_(L+1)(m^(r)) G exactly", ok)

# Part 3 ------------------------------------------------------------------------------------
ok_recip = ok_real = ok_exp = True
for delta in (0.1, 0.25, 0.4):
    for t in (50.0, 200.0, 1000.0):
        rho = complex(0.5 - delta, t)
        z = lambda s: (s - 1) / s
        ok_recip &= abs(z(1 - rho) * z(rho) - 1) < 1e-12
        for r in (1, 2, 3):
            wt = lambda s: (s * (1 - s)) ** (-r)
            pts = [rho, 1 - rho, rho.conjugate(), (1 - rho).conjugate()]
            for n in (0, 1, 7, -5):
                mom = sum(wt(s) * z(s) ** n for s in pts)
                ok_real &= abs(mom.imag) < 1e-12 * max(1, abs(mom.real))
            R, phi = abs(z(rho)), cmath.phase(z(rho))
            ok_exp &= (abs(math.log(R) * t * t / delta - 1) < 2 / t ** 2
                       and abs(phi * t - 1) < 1 / t ** 2
                       and abs(abs(wt(rho)) * t ** (2 * r) - 1) < 2 * r / t ** 2)
check("z(1 - rho) z(rho) = 1 at nine (delta, t)", ok_recip)
check("quartet moments with weights [rho(1-rho)]^(-r) are real", ok_real)
check("log R = delta/t^2 (1 + O(t^-2)), arg z = 1/t + O(t^-3), |w| t^(2r) = 1 + O(t^-2)", ok_exp)

# Part 4 ------------------------------------------------------------------------------------
random.seed(4069)
check("cos^2(x) + cos^2(x+y) = 1 + cos(y) cos(2x+y) at 1000 random angles",
      all(abs(math.cos(x) ** 2 + math.cos(x + y) ** 2 - 1 - math.cos(y) * math.cos(2 * x + y)) < 1e-12
          for x, y in ((random.uniform(-9, 9), random.uniform(-9, 9)) for _ in range(1000))))
ok = True
for delta in (0.1, 0.25):
    for t in (200.0, 1000.0):
        arg = lambda h: cmath.phase(1 - 1 / complex(0.5 - delta, h))
        for b in (0.01, 0.5, 2.0):
            ok &= abs((arg(t + b) - arg(t)) * t * t / (-b) - 1) < 3 * (b + 1) / t
check("phase step Delta = -(b/t^2)(1 + O(1/t)) for b in [0, 2]", ok)


def pmul(P, R):
    out = [Q(0)] * (len(P) + len(R) - 1)
    for i, x in enumerate(P):
        for j, y in enumerate(R):
            out[i + j] += x * y
    return out


def pmod(P, R):
    P = P[:]
    while len(P) >= len(R) and any(P):
        f = P[-1] / R[-1]
        for i in range(len(R)):
            P[len(P) - len(R) + i] -= f * R[i]
        P.pop()
        while P and P[-1] == 0:
            P.pop()
    return P


def pgcd(P, R):
    while R:
        P, R = R, pmod(P, R)
    return [x / P[-1] for x in P]


def deriv(P):
    return [i * P[i] for i in range(1, len(P))]


cube = [Q(-1), Q(0), Q(0), Q(1)]                       # z^3 - 1
P1, P2 = [Q(1), Q(1), Q(1)], pmul([Q(1), Q(1), Q(1)], [Q(1), Q(1), Q(1)])
check("1 + z: single root -1 on the circle, simple (m = 1)",
      pgcd([Q(1), Q(1)], deriv([Q(1), Q(1)])) == [1] and pmod([Q(1), Q(0), Q(-1)], [Q(1), Q(1)]) == [])
check("1 + z + z^2 divides z^3 - 1 and is squarefree (m = 1)",
      pmod(cube, P1) == [] and pgcd(P1, deriv(P1)) == [1])
check("(1 + z + z^2)^2: gcd with its derivative is 1 + z + z^2, so m = 2",
      pgcd(P2, deriv(P2)) == P1 and pgcd(pgcd(P2, deriv(P2)), deriv(pgcd(P2, deriv(P2)))) == [1])
check("1 + 2z: root -1/2 lies off the circle (m = 0); P(1) > 0 for all four",
      abs(Q(-1, 2)) != 1 and all(sum(P) > 0 for P in ([1, 1], P1, P2, [1, 2])))

print(f"{'FAIL' if FAILURES else 'PASS'} {CHECKS} checks" + (f", {FAILURES} failures" if FAILURES else ""))
sys.exit(1 if FAILURES else 0)
