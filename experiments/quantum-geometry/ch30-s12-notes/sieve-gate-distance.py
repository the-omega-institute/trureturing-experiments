"""Checks for sieve-gate-distance.md. Standard library only. Prints PASS <n> checks.

The elementary steps of the three-gate distance between sieve multiples:
the valuation agreement of the two changed digits, the lifting-the-exponent
identity, and the logarithmic inequality for small primes.
"""
from math import log

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def vp(n, p):
    if n == 0:
        return 10 ** 9
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


odd_primes_63 = [p for p in range(3, 64, 2) if all(p % q for q in range(3, int(p ** 0.5) + 1, 2))]

# 1. One changed gate: M | delta 64^j with 1 <= |delta| <= 63 is impossible once M > 63 is odd.
check(all((d * 64 ** j) % 65 != 0 for d in range(1, 64) for j in range(10)), "an odd M > 63 never divides delta 64^j")

# 2. Two changed gates: if v_p(d1) != v_p(d2) for an odd prime p <= 63, then v_p(d1 64^L +- d2) = min <= log_p 63,
#    which is below v_p(M) = floor(log_p z) once z >= 63^2.
z = 63 * 63 + 1
ok = True
for p in odd_primes_63:
    b = 0
    while p ** (b + 1) <= z:
        b += 1
    for d1 in range(1, 64):
        for d2 in range(1, 64):
            if vp(d1, p) == vp(d2, p):
                continue
            for L in range(1, 25):
                for sgn in (1, -1):
                    ok &= vp(d1 * 64 ** L + sgn * d2, p) == min(vp(d1, p), vp(d2, p)) < b
check(ok, "unequal valuations at p <= 63 make p^floor(log_p z) miss d1 64^L +- d2 for z >= 63^2")
ok = True
for d1 in range(1, 64):
    for d2 in range(1, 64):
        same = all(vp(d1, p) == vp(d2, p) for p in odd_primes_63)
        o1, o2 = d1 >> vp(d1, 2), d2 >> vp(d2, 2)
        ok &= same == (o1 == o2)
check(ok, "equal odd valuations at all p <= 63 means equal odd parts")
ok = True
for d in range(1, 64, 2):
    for a1 in range(6):
        for a2 in range(6):
            if d << a1 > 63 or d << a2 > 63:
                continue
            for L in range(1, 12):
                E = 6 * L + a1 - a2
                for sgn in (1, -1):
                    ok &= E >= 1 and (d << a1) * 64 ** L + sgn * (d << a2) == d * 2 ** a2 * (2 ** E + sgn)
check(ok, "d1 64^L +- d2 = d 2^a2 (2^E +- 1) with E = 6L + a1 - a2 >= 1")

# 3. Lifting the exponent: v_p(2^((p-1)m) - 1) = v_p(2^(p-1) - 1) + v_p(m) for odd primes p.
ok = True
for p in odd_primes_63[:10]:
    base = vp(2 ** (p - 1) - 1, p)
    for m in range(1, 120):
        ok &= vp(2 ** ((p - 1) * m) - 1, p) == base + vp(m, p)
check(ok, "lifting the exponent for p <= 31 and m < 120")
ok = True
for p in odd_primes_63:
    for k in range(1, 6):
        for E in range(1, 400):
            if (2 ** (2 * E) - 1) % p ** k == 0:
                ok &= (2 ** (2 * E * (p - 1)) - 1) % p ** k == 0
check(ok, "p^k | 2^(2E) - 1 implies p^k | 2^(2E(p-1)) - 1")

# 4. For p <= (ln z)/4 and ln z >= 16: ln z - ln p - (p-1) ln 2 >= (ln z)/2.
ok = True
for lz10 in range(160, 4001):
    lz = lz10 / 10
    p = lz / 4
    ok &= lz - log(p) - (p - 1) * log(2) >= lz / 2
check(ok, "ln z - ln p - (p-1) ln 2 >= (ln z)/2 for p <= (ln z)/4, 16 <= ln z <= 400")
check(all(16 - log(x) - (x - 1) * log(2) >= 8 for x in [1 + i / 100 for i in range(301)]), "the same at ln z = 16 for every real p in [1, 4]")
print(f"PASS {checks} checks")
