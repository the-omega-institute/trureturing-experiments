"""Checks for fair-stream-truncation.md.

Run with python-flint 0.9.0. Prints PASS <n> checks.
"""

from fractions import Fraction
from math import gcd, lcm

from flint import arb, ctx, fmpz

ctx.prec = 120
C = arb.const_euler().exp()
checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def D(n):
    return Fraction(int(fmpz(n).divisor_sigma(1)), n)


# divisibility in a uniformly distributed layer
ok = True
for t in (1, 2, 3):
    lo, hi = 64**t, 2 * 64**t
    for d in list(range(1, 3000)) + [hi - 1, hi, hi + 5, 10 * hi]:
        count = hi // d - (lo - 1) // d
        ok &= Fraction(count, lo) <= Fraction(3, d)
check(ok, "Pr(d | q_t) <= 3/d for q_t uniform on [64^t, 2*64^t), t <= 3")

# D(q) - D(gcd(q, L_z)) is the sum of 1/d over divisors d of q with d > z
ok = True
for z in (5, 12, 30):
    Lz = lcm(*range(1, z + 1))
    for q in range(4096, 4096 + 1500):
        u = gcd(q, Lz)
        extra = sum(Fraction(1, d) for d in range(z + 1, q + 1) if q % d == 0 and Lz % d != 0)
        ok &= D(q) - D(u) == extra and all(Lz % d == 0 for d in range(1, z + 1))
check(ok, "D(q) - D(u) is the sum of 1/d over divisors of q that do not divide L_z, all larger than z")

# u | L_z gives F(u) <= prod_{p <= z} p/(p-1)
primes = [p for p in range(2, 200) if all(p % k for k in range(2, p))]
ok = True
for z in (10, 50, 150):
    Lz = lcm(*range(1, z + 1))
    P = Fraction(1)
    for p in primes:
        if p <= z:
            P *= Fraction(p, p - 1)
    for q in range(10**6, 10**6 + 400):
        u = gcd(q, Lz)
        odd = u // (u & -u)
        ok &= D(u) <= P and 2 * D(odd) <= P
check(ok, "D(u) and H(u) are at most the Mertens product over p <= z")

# the peak for c = 1
peak = C * arb(2).log()
check(bool(abs(peak - arb("1.23455")) < arb("1e-5")), "e^gamma ln 2 = 1.23455...")
check(all(bool(abs(C * (1 + 1 / arb(c)).log() - C * ((c + 1) / arb(c)).log()) < arb("1e-30"))
          for c in (1, 2, 3)), "C ln(1 + 1/c)")

# a block of r frames from any history covers 64^r consecutive integers
ok = True
for M in (7, 45, 1001, 4095):
    r = 0
    while 64**r < M:
        r += 1
    for q in (5, 64**3 + 17, 123456):
        hits = sum(1 for g in range(64**r) if (64**r * q + g) % M == 0)
        ok &= hits >= 1
check(ok, "64^r >= M consecutive endpoints contain a multiple of M")

print(f"PASS {checks} checks")
