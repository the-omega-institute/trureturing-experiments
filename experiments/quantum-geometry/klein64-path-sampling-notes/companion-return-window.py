"""Return times of the two companion labelings under a fixed or growing sieve modulus.

Run from the repository root with Python 3 (no further packages):
python3 experiments/quantum-geometry/klein64-path-sampling-notes/companion-return-window.py

Part 1 computes h = ord_{3M}(64) for M the odd part of lcm(1, ..., 3157846).
Part 2 checks the local order algorithm, the single residue class of hit
times on small moduli, and the lifting formula used for growing moduli.
"""

import sys
from math import gcd, isqrt

CHECKS = 0
Q = 106 * 31 ** 3


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label)
    if not condition:
        sys.exit(1)


def smallest_factors(n):
    spf = list(range(n + 1))
    for i in range(2, isqrt(n) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


SPF = smallest_factors(Q)


def factor(n):
    out = {}
    while n > 1:
        p = SPF[n]
        out[p] = out.get(p, 0) + 1
        n //= p
    return out


def local_order(p, a):
    """Order of 64 modulo p^a for an odd prime p, by removing prime factors."""
    modulus = p ** a
    d = p ** (a - 1) * (p - 1)
    primes = factor(p - 1)
    if a > 1:
        primes[p] = primes.get(p, 0) + a - 1
    for r, e in primes.items():
        for _ in range(e):
            if pow(64, d // r, modulus) == 1:
                d //= r
            else:
                break
    return d


def brute_order(modulus):
    x, k = 64 % modulus, 1
    while x != 1:
        x, k = x * 64 % modulus, k + 1
    return k


def part1():
    exponents = {}
    count = 0
    for p in range(3, Q + 1, 2):
        if SPF[p] != p:
            continue
        count += 1
        a = 1
        while p ** (a + 1) <= Q:
            a += 1
        if p == 3:
            a += 1          # the extra factor 3 of 3M
            check("order of 64 modulo 3^14 is 3^12", a == 14 and local_order(3, a) == 3 ** 12)
        d = local_order(p, a)
        # d divides p^(a-1) (p - 1), so its primes are p and those of p - 1.
        for r in [p, *factor(p - 1)]:
            e = 0
            while d % r == 0:
                d //= r
                e += 1
            exponents[r] = max(exponents.get(r, 0), e)
        assert d == 1
    h = 1
    for r, e in exponents.items():
        h *= r ** e
    check("227,380 odd primes up to Q = 106 * 31^3", count == 227380)
    check("h has 631,803 binary digits", h.bit_length() == 631803)
    check("h has 190,192 decimal digits", 10 ** 190191 <= h < 10 ** 190192)


def part2():
    ok = all(local_order(p, a) == brute_order(p ** a)
             for p in range(3, 60, 2) if SPF[p] == p
             for a in range(1, 6) if p ** a <= 3 * 10 ** 4)
    check("local order algorithm agrees with brute force for p^a <= 30000", ok)
    single = True
    for top in (5, 7, 9, 11, 13):
        m = 1
        for n in range(2, top + 1):
            m = m * n // gcd(m, n)
        while m % 2 == 0:
            m //= 2
        modulus = 3 * m
        order = brute_order(modulus)
        for e, gate in ((1, 21), (2, 42)):
            for w0 in range(modulus):
                w, hits = w0, []
                for k in range(3 * order):
                    if w % m == 0:
                        hits.append(k)
                    w = (64 * w + gate) % modulus
                if hits and any((k - hits[0]) % order for k in hits):
                    single = False
                if hits and hits[:3] != [hits[0], hits[0] + order, hits[0] + 2 * order]:
                    single = False
    check("hit times of both companions form one residue class modulo ord_{3M}(64)", single)
    lte = True
    for p in range(5, 60, 2):
        if SPF[p] != p:
            continue
        d = brute_order(p)
        b = 0
        while (pow(64, d) - 1) % p ** (b + 1) == 0:
            b += 1
        lte = lte and p ** b < 64 ** p
        for mult in range(1, 60):
            v = 0
            x = pow(64, d * mult) - 1
            while x % p == 0:
                x //= p
                v += 1
            mv = 0
            y = mult
            while y % p == 0:
                y //= p
                mv += 1
            lte = lte and v == b + mv
    check("lifting formula v_p(64^(dm) - 1) = b_p + v_p(m) and p^(b_p) < 64^p", lte)


part1()
part2()
print(f"PASS {CHECKS} checks")
