#!/usr/bin/env python3
"""How small the record gap of a conjugate pair of D gates gets under a height cap.

Setting of gap_height.py, part 5.  A conjugate pair of D gates on the ray
q = (q0; q1, -q1, 0) (coprime integers, N = q0^2 + 2 q1^2) acting on one singlet pair
gives A = (1 + 8 x0)/9 with x0 = q0/sqrt(N).  So 9|A| = |1 + 8 q0/sqrt(N)|, which is
irrational for most rays.  All comparisons below are exact: 9|A| = |1 + s sqrt(r)| with
s the sign of q0 and r = 64 q0^2/N rational, and the sign of an expression
a + b sqrt(u) + c sqrt(v) with rational a, b, c, u, v is decided by squaring.

 1. height.ladder: the cap is on the height max(|q0|, |q1|) <= M, M = 1..60.  The
    program lists every M at which the smallest |A| changes, with the ray that attains it.
 2. layer_three.ladder: the cap is the third-layer reading of the book, where N may
    contain only the primes 2, 3 and 11 (those below 14 of the form q0^2 + 2 q1^2).
    Every primitive lambda = q0 - sqrt(-2) q1 of norm N = 2^a 3^b 11^c <= 10^13 is a unit
    times (sqrt(-2))^a (1 +- sqrt(-2))^b (3 +- sqrt(-2))^c with a <= 1 and one choice of
    sign per prime.  The program lists the record holders of |A| in order of N.

Decimal values in the output are rounded from exact integer square roots and are for
reading only; every comparison is exact.

The other two-gate facts restated in the book issue (81 n n' |A|^2 is an odd integer for
square N; |A| >= 2/(81 N) for conjugate pairs) are replayed in gap_height.py.

Standard library only.  Prints one JSON document; exit status 0 on success.
"""
from fractions import Fraction as Fr
import itertools
import json
import math
import sys

RESULT = {}
FAILED = []


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


def sgn(x):
    return (x > 0) - (x < 0)


def sign_one(a, b, u):
    """sign of a + b sqrt(u), rationals, u >= 0"""
    if b == 0 or u == 0:
        return sgn(a)
    sb = sgn(b)
    if a == 0 or sgn(a) == sb:
        return sb
    return sgn(a) * sgn(a * a - b * b * u)


def sign_two(a, b, u, c, v):
    """sign of a + b sqrt(u) + c sqrt(v)"""
    if c == 0 or v == 0:
        return sign_one(a, b, u)
    x = sign_one(a, b, u)
    sc = sgn(c)
    if x == 0 or x == sc:
        return sc if x == 0 else x
    # opposite signs: compare (a + b sqrt u)^2 with c^2 v
    d = sign_one(a * a + b * b * u - c * c * v, 2 * a * b, u)
    return x * d


def gap_key(q0, q1):
    """(s, r) with 9|A| = |1 + s sqrt(r)|"""
    N = q0 * q0 + 2 * q1 * q1
    return (sgn(q0), Fr(64 * q0 * q0, N))


def less(k1, k2):
    """|1 + s1 sqrt r1| < |1 + s2 sqrt r2|, compared through the squares
    1 + r + 2 s sqrt(r)"""
    (s1, r1), (s2, r2) = k1, k2
    return sign_two(r1 - r2, 2 * s1, r1, -2 * s2, r2) < 0


def decimal(q0, q1, digits=6):
    """|A| = |sqrt(N) + 8 q0| / (9 sqrt(N)), rounded to a string"""
    N = q0 * q0 + 2 * q1 * q1
    scale = 10 ** 30
    root = math.isqrt(N * scale * scale)                 # sqrt(N) * scale
    val = abs(root + 8 * q0 * scale) * scale // (9 * root)
    return "%.*e" % (digits - 1, val / scale)


# ---------- part 1: the height ladder ----------
best = None
steps = []
for M in range(1, 61):
    new = [(q0, q1) for q0 in range(-M, M + 1) for q1 in range(0, M + 1)
           if max(abs(q0), q1) == M and math.gcd(q0, q1) == 1]
    changed = None
    for q in new:
        k = gap_key(*q)
        if best is None or less(k, best[0]):
            best = (k, q)
            changed = q
    if changed is not None:
        q0, q1 = best[1]
        steps.append({"M": M, "q0": q0, "q1": q1, "N": q0 * q0 + 2 * q1 * q1, "abs_A": decimal(q0, q1)})
ok = steps[0]["q0"] == 0 and steps[0]["q1"] == 1                 # A = 1/9 at M = 1
want = {4: (-1, 4), 5: (-1, 5), 6: (-1, 6), 11: (-2, 11), 17: (-3, 17), 28: (-5, 28)}
at = {s["M"]: (s["q0"], s["q1"]) for s in steps}
ok &= all(at.get(M) == q for M, q in want.items())
check("height.ladder", ok, {"largest_M": 60, "steps": steps})

# ---------- part 2: the third-layer ladder ----------


def r_mul(a, b):
    return (a[0] * b[0] - 2 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def r_pow(a, k):
    out = (1, 0)
    for _ in range(k):
        out = r_mul(out, a)
    return out


LIM = 10 ** 13
cands = set()
for a in (0, 1):
    for b in range(0, 28):
        for c in range(0, 13):
            N = 2 ** a * 3 ** b * 11 ** c
            if N > LIM:
                continue
            for s3 in ((1, 1), (1, -1)):
                for s11 in ((3, 1), (3, -1)):
                    if (b == 0 and s3 == (1, -1)) or (c == 0 and s11 == (3, -1)):
                        continue
                    lam = r_mul(r_mul(r_pow((0, 1), a), r_pow(s3, b)), r_pow(s11, c))
                    q0, q1 = lam[0], abs(lam[1])                 # lambda = q0 + sqrt(-2) (-q1) up to conj
                    for sg in (1, -1):
                        if math.gcd(q0, q1) == 1:
                            cands.add((N, sg * q0, q1))
ok = all(q0 * q0 + 2 * q1 * q1 == N for N, q0, q1 in cands)
best = None
records = []
for N, q0, q1 in sorted(cands):
    k = gap_key(q0, q1)
    if best is None or less(k, best):
        best = k
        f = [p for p in (2, 3, 11)]
        expo = []
        m = N
        for p in f:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            expo.append(e)
        records.append({"N": N, "exponents_of_2_3_11": expo, "q0": q0, "q1": q1, "abs_A": decimal(q0, q1)})
ok &= [r["N"] for r in records][:5] == [1, 2, 33, 99, 16038]
check("layer_three.ladder", ok, {"largest_N": LIM, "rays": len(cands), "records": records})

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
