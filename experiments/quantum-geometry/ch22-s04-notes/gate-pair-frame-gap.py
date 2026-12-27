"""Checks for the frame gap between the constant-gate rays of gates 1 and 63.

Run with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/gate-pair-frame-gap.py

1. The residue-class tests for p^j | A_{3s} and p^j | B_{3s}, by brute force.
2. Every term of the mean formula is nonnegative, and the p = 5, j = 1 term is positive.
3. The partial sum over odd p <= 5000 and j <= 6 lies in
   (0.05014712792730, 0.05014712792732).
4. The two Dirichlet constructions give the divisibilities they claim for small y.
5. Endpoints are 1 mod 3 and exceed 5040.
"""

import sys
from math import gcd

from flint import arb, ctx, fmpz

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label, flush=True)
    if not condition:
        sys.exit(1)


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[:2] = b"\x00\x00"
    for p in range(2, int(n ** 0.5) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes(len(range(p * p, n + 1, p)))
    return [p for p in range(n + 1) if sieve[p]]


def factor(n):
    out, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def order(m):
    """Multiplicative order of 2 modulo odd m."""
    phi = 1
    for p, e in factor(m).items():
        phi *= (p - 1) * p ** (e - 1)
    k = phi
    for p in factor(phi):
        while k % p == 0 and pow(2, k // p, m) == 1:
            k //= p
    return k


def lcm(a, b):
    return a // gcd(a, b) * b


def data(p, j):
    o = order(p ** j)
    a = order(63 * p ** j)
    g = gcd(18, a)
    u = (g, a) if 6 % g == 0 else (0, 1)
    v = (1, o) if gcd(o, 18) == 1 else (0, 1)
    return o, a, u, v


# 1. residue-class tests
ok = True
for p in (3, 5, 7, 11, 13, 17, 19, 23, 31, 73):
    for j in (1, 2, 3):
        q = p ** j
        if q > 5000:
            continue
        o, a, u, v = data(p, j)
        for s in range(1, 400):
            A = (pow(2, 18 * s + 6, 63 * q) - 1) % (63 * q) == 0      # q | A_{3s} = (2^{18s+6} - 1)/63
            B = pow(2, 18 * s + 1, q) == 1                           # q | B_{3s} = 2^{18s+1} - 1
            ok &= A == ((18 * s + 6) % a == 0) and B == ((18 * s + 1) % o == 0)
        # frequencies over one full period
        period = lcm(a, o)
        fa = sum((18 * s + 6) % a == 0 for s in range(period))
        fb = sum((18 * s + 1) % o == 0 for s in range(period))
        ok &= fa * u[1] == u[0] * period and fb * v[1] == v[0] * period
check("p^j | A_{3s} iff ord(63 p^j) | 18s+6, p^j | B_{3s} iff ord(p^j) | 18s+1, with frequencies u, v", ok)

# 2 and 3. the partial sum
ctx.prec = 160
total = arb(0)
nonneg = True
first = None
for p in primes_upto(5000)[1:]:
    for j in range(1, 7):
        o, a, u, v = data(p, j)
        diff = (arb(u[0]) / u[1]) - (arb(v[0]) / v[1])
        nonneg &= u[0] * v[1] >= v[0] * u[1]
        term = (arb(p ** (j + 1) - 1) / (p * (p ** j - 1))).log() * diff
        if (p, j) == (5, 1):
            first = term
        total += term
total /= arb(64).log()
check("every term u - v is nonnegative", nonneg)
check(f"the p = 5, j = 1 term is positive: {first.str(8)}", first > 0)
check(f"partial mean {total.str(16)} lies in (0.05014712792730, 0.05014712792732)",
      arb("0.05014712792730") < total < arb("0.05014712792732"))

# 4. the two constructions for small y
def is_prime(n):
    return fmpz(n).is_prime()


def first_prime(residue, modulus):
    n = residue % modulus
    while not is_prime(n):
        n += modulus
    return n


y = 60
pos = [p for p in primes_upto(y) if p >= 5 and p % 3 == 2]
M = 1
for p in pos:
    M = lcm(M, order(p) // gcd(order(p), 6))        # ord_p(64) = ord_p(2) / gcd(ord_p(2), 6)
r = next(x for x in range(18 * M) if x % (6 * M) == 6 * M - 1 and x % 18 == 11)
ell = first_prime(r, 18 * M)
t = (5 * ell - 1) // 6
check(f"positive end, y = {y}: 3 does not divide M, ell = {ell}, t = {t}, 3 | t, every chosen prime divides A_t",
      M % 3 != 0 and t % 3 == 0 and all(pow(64, t + 1, p) == 1 for p in pos))
neg = [p for p in primes_upto(200) if p % 24 == 23]
M = 1
for p in neg:
    M = lcm(M, order(p))
r = next(x for x in range(3 * M) if (6 * x) % M == 1 and x % 3 == 2)
ell = first_prime(r, 3 * M)
t = 5 * ell - 1
check(f"negative end, primes 23 mod 24 below 200: gcd(M, 6) = 1, ell = {ell}, t = {t}, every prime divides B_t",
      gcd(M, 6) == 1 and t % 3 == 0 and all(pow(2, 6 * t + 1, p) == 1 for p in neg))

# 5. endpoints
ok = all((((64 ** (t + 1) - 1) // 63) % 3, (2 ** (6 * t + 1) - 1) % 3) == (1, 1) for t in range(3, 300, 3))
check("A_t and B_t are 1 mod 3 for 3 | t, and A_3 = 266305, B_3 = 524287 exceed 5040",
      ok and (64 ** 4 - 1) // 63 == 266305 and 2 ** 19 - 1 == 524287)

print(f"PASS {CHECKS} checks")
