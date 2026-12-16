#!/usr/bin/env python3
"""The CHSH ceiling in any three-dimensional geometry when every pair has a relative ray of bounded height.

Setting of chsh_rays.py, reading 乙: each of the four jointly measured pairs has a relative
ray [m:n] (coprime, m >= 1, n >= 0) of height max(m, n) <= M, and the angle of the pair is
theta = 2 arg(m + i n).  Claim: for H_k <= M < H_(k+1), k >= 2, the largest S is

    S* = 2 H_(2k-1) / P_(2k-1),

with Pell numbers P = 0, 1, 2, 5, 12, 29, ... and H_k = P_k + P_(k-1) (H_0 = 1).

Reduction (hand argument, used as stated).  After replacing the ray of the fourth pair by
its swap [n:m], S = sum_i cos(pi/4 + u_i) with u_i = 2 arg(m_i + i n_i) - pi/4 in
[-pi/4, 3pi/4], and a configuration exists only if sum_i u_i >= 0 (the quadrilateral
inequality for the four angles).  With G(u) = 1 - cos u + sin u - u >= 0,

    sqrt2 (2 sqrt2 - S) = sum_i u_i + sum_i G(u_i) >= G(u_j)   for each j,

so a configuration with S >= S* uses only rays with G(u) <= B = 4 - sqrt2 S*.  G decreases
on [-pi/4, 0], increases on [0, pi/2] and decreases on [pi/2, 3pi/4]; the program checks
G(3pi/4) > B, so the admissible u form one interval [lo, hi] around 0.  It finds lo and hi
by bisection at 80 digits (mpmath) and lists every coprime ray with u in a slightly wider
interval (threshold B (1 + 1e-12); listing extra rays is harmless).  It is enough to take
M = H_(k+1) - 1, the largest set in the window; S* is attained at height H_k <= M.

For every multiset of four admissible rays the program computes S exactly as a fraction
and decides sum u_i >= 0 exactly: arg((1 - i) z^2) = u for z = m + i n, so the sign of
sum u_i is the sign of Im(prod_i (1 - i) z_i^2) (the program asserts that the real part is
positive, so the argument lies in (-pi/2, pi/2)).

 1. window.admissible_rays: k = 2..18 (the last M is 9369318).  There are exactly four
    admissible rays: for k = 2 they are [2:1], [3:1], [5:2], [5:3]; for k >= 3 they are
    [P_k:P_(k-1)], [H_k:H_(k-1)], [P_(k+1):P_k] and one ray of m^2 - 2mn - n^2 = +-17,
    [16:7] for k = 3, then [m:n] -> [2m + n:m].
 2. window.maximum: the number of multisets that satisfy sum u_i >= 0 (25 for k = 2, 27 for
    odd k >= 3, 9 for even k >= 4); the largest S is S*, attained only by
    {[P_k:P_(k-1)] twice, [H_k:H_(k-1)] twice}.
 3. pell.gaussian_identity: (P_k + i P_(k-1)) (H_k + i H_(k-1)) = (1 + i) P_(2k-1), k = 1..40.

Needs mpmath.  Prints one JSON document; exit status 0 on success.
"""
from fractions import Fraction as Fr
import itertools
import json
import math
import sys

import mpmath as mp

mp.mp.dps = 80
RESULT = {}
FAILED = []
KMAX = 18


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


P = [0, 1]
while len(P) < 2 * 45:
    P.append(2 * P[-1] + P[-2])
H = [1] + [P[j] + P[j - 1] for j in range(1, len(P))]


def G(u):
    return 1 - mp.cos(u) + mp.sin(u) - u


def root(B, sign):
    """the u with G(u) = B on [0, 1/2] (sign +1) or [-1/2, 0] (sign -1), by bisection"""
    a, b = mp.mpf(0), mp.mpf(sign) / 2
    assert G(b) > B
    for _ in range(400):
        c = (a + b) / 2
        if G(c) > B:
            b = c
        else:
            a = c
    return b


def admissible(M, B):
    Bw = B * (1 + mp.mpf(10) ** -12)
    assert G(3 * mp.pi / 4) > Bw
    lo, hi = root(Bw, -1), root(Bw, 1)
    SC = 1 << 240
    tlo = int(mp.floor(mp.tan(mp.pi / 8 + lo / 2) * SC)) - 1      # n/m >= tlo/SC
    thi = int(mp.ceil(mp.tan(mp.pi / 8 + hi / 2) * SC)) + 1       # n/m <= thi/SC
    rays = []
    for m in range(1, M + 1):
        for n in range(max(-((-m * tlo) // SC), 0), min((m * thi) // SC, M) + 1):
            if math.gcd(m, n) == 1:
                rays.append((m, n))
    return rays


def window(k):
    M = H[k + 1] - 1
    Sstar = Fr(2 * H[2 * k - 1], P[2 * k - 1])
    B = 4 - mp.sqrt(2) * mp.mpf(Sstar.numerator) / Sstar.denominator
    rays = admissible(M, B)
    data = []
    for m, n in rays:
        a, b = m * m - n * n, 2 * m * n                          # z^2
        data.append(((m, n), Fr(a, m * m + n * n), (a + b, b - a)))  # (1 - i) z^2
    best, ties, feasible = None, [], 0
    for combo in itertools.combinations_with_replacement(range(len(data)), 4):
        re, im, S = 1, 0, Fr(0)
        for i in combo:
            v = data[i][2]
            re, im = re * v[0] - im * v[1], re * v[1] + im * v[0]
            S += data[i][1]
        assert re > 0
        if im < 0:
            continue
        feasible += 1
        if best is None or S > best:
            best, ties = S, [combo]
        elif S == best:
            ties.append(combo)
    winners = [sorted(data[i][0] for i in c) for c in ties]
    return M, Sstar, [d[0] for d in data], feasible, best, winners


ok1 = ok2 = True
rows = []
extra = (16, 7)
for k in range(2, KMAX + 1):
    M, Sstar, rays, feasible, best, winners = window(k)
    if k == 2:
        want = [(2, 1), (3, 1), (5, 2), (5, 3)]
    else:
        want = sorted([(P[k], P[k - 1]), (H[k], H[k - 1]), (P[k + 1], P[k]), extra])
        ok1 &= abs(extra[0] ** 2 - 2 * extra[0] * extra[1] - extra[1] ** 2) == 17
        extra = (2 * extra[0] + extra[1], extra[0])
    ok1 &= sorted(rays) == want
    ok2 &= feasible == (25 if k == 2 else 27 if k % 2 else 9)
    ok2 &= best == Sstar and winners == [sorted([(P[k], P[k - 1])] * 2 + [(H[k], H[k - 1])] * 2)]
    rows.append({"k": k, "M": M, "S_max": str(best), "admissible_rays": [list(r) for r in sorted(rays)],
                 "feasible_multisets": feasible})
ok2 &= [r["S_max"] for r in rows[:5]] == ["14/5", "82/29", "478/169", "2786/985", "16238/5741"]
check("window.admissible_rays", ok1, {"k_range": [2, KMAX], "largest_M": rows[-1]["M"]})
check("window.maximum", ok2, {"windows": rows})

ok = all((P[k] * H[k] - P[k - 1] * H[k - 1], P[k] * H[k - 1] + P[k - 1] * H[k]) == (P[2 * k - 1], P[2 * k - 1])
         for k in range(1, 41))
check("pell.gaussian_identity", ok, {"k_range": [1, 40]})

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
