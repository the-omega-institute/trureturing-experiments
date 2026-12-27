"""Checks for rational-address-margin.md. Standard library only. Prints PASS <n> checks.

Exact checks of the arithmetic steps behind the margin bound near a rational
address a/b, on exhaustive small instances, and of the constants.
"""
from fractions import Fraction
from math import gcd
import random

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def vp(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def odd_primes(n):
    out, p = [], 3
    n = abs(n)
    while n % 2 == 0:
        n //= 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 2
    if n > 1:
        out.append(n)
    return out


def sigma_ratio(n):
    s, d = 0, 1
    while d * d <= n:
        if n % d == 0:
            s += d
            if d * d != n:
                s += n // d
        d += 1
    return Fraction(s, n)


# 1. Case j != 0 with an odd prime p | AB: v_p(h) <= v_p(g) and p^(v_p(h)+1) <= max(a, |j|).
rng = random.Random(30)
ok_a = ok_b = True
cases_a = cases_b = 0
for t in range(1, 5):
    for _ in range(4000):
        h = rng.randrange(64 ** t, 2 * 64 ** t)
        a, b = rng.randrange(1, 3000), rng.randrange(1, 60)
        j = b * h - a * 64 ** t
        if j == 0:
            continue
        g = gcd(a, abs(j))
        A, B = a // g, abs(j) // g
        ps = odd_primes(A * B)
        if ps:
            cases_a += 1
            for p in ps:
                e = vp(h, p)
                ok_a &= e <= vp(g, p) and p ** (e + 1) <= max(a, abs(j))
        else:
            cases_b += 1
            beta = vp(B, 2)
            N = 6 * t + vp(A, 2) - beta
            ok_b &= N > 0 and (g * 2 ** beta * (2 ** (2 * N) - 1)) % (b * h) == 0
check(ok_a and cases_a > 10000, "odd p | AB: p^(e+1) <= max(a,|j|) with e = v_p(h) <= v_p(g)")
# powers-of-two case: construct instances directly
for t in range(1, 5):
    for alpha in range(0, 4):
        for beta in range(0, 4):
            for g in range(1, 40):
                for sgn in (1, -1):
                    num = g * (2 ** alpha * 64 ** t + sgn * 2 ** beta)
                    for b in range(1, 20):
                        if num % b:
                            continue
                        h = num // b
                        if not 64 ** t <= h < 2 * 64 ** t:
                            continue
                        a, j = g * 2 ** alpha, sgn * g * 2 ** beta
                        if b * h - a * 64 ** t != j or gcd(a, abs(j)) != g:
                            continue
                        cases_b += 1
                        N = 6 * t + alpha - beta
                        ok_b &= N > 0 and (g * 2 ** beta * (2 ** (2 * N) - 1)) % (b * h) == 0
check(ok_b and cases_b > 100, "A, B powers of 2: b h divides g 2^beta (2^(2N) - 1)")

# 2. j = 0: 64^k h divides a 64^(t+k), so D(64^k h) <= 2 D(a); and D(a) <= 1 + ln a via harmonic sums.
ok = True
for a in range(1, 400):
    Ha = sum(Fraction(1, d) for d in range(1, a + 1))
    ok &= sigma_ratio(a) <= Ha
check(ok, "D(a) <= H_a for a < 400")

# 3. The multiplier u when n is multiplied by an odd prime p with p^e || n.
ok = True
for p in (3, 5, 7, 11, 13):
    for e in range(0, 5):
        n = p ** e * 4
        u = sigma_ratio(p * n) / sigma_ratio(n) - 1
        ok &= u == Fraction(p - 1, p * (p ** (e + 1) - 1)) and Fraction(2, 3) / p ** (e + 1) <= u <= Fraction(1, 3)
check(ok, "u = (1-1/p)/(p^(e+1)-1) in [2/(3 p^(e+1)), 1/3]")

# 4. Constants: the limit of L^2 R / C is at least 2/3 - 0.1209 > 1/4.
check(Fraction(2, 3) - Fraction(1209, 10000) > Fraction(1, 4), "2/3 - 0.1209 > 1/4")

# 5. Parent cells: every depth-t descendant of a depth-(t-r) cell whose closure contains a/b has |bh - a 64^t| <= b 64^r.
ok = True
for t in range(2, 4):
    for r in range(0, 3):
        for P in range(64 ** (t - r), 2 * 64 ** (t - r), 7):
            for (a, b) in ((67, 63), (3, 2), (5, 4), (65, 64), (127, 126)):
                lo, hi = Fraction(P, 64 ** (t - r)), Fraction(P + 1, 64 ** (t - r))
                if not lo <= Fraction(a, b) <= hi:
                    continue
                for h in range(P * 64 ** r, (P + 1) * 64 ** r):
                    ok &= abs(b * h - a * 64 ** t) <= b * 64 ** r
check(ok, "parent cell containing a/b: |b h - a 64^t| <= b 64^r for all descendants")
check(Fraction(1) + Fraction(4, 63) == Fraction(67, 63), "repeating gate 4 has coordinate 67/63")
ok = True
for depth in range(1, 8):
    P = 64 ** depth + 4 * (64 ** depth - 1) // 63
    ok &= Fraction(P, 64 ** depth) <= Fraction(67, 63) < Fraction(P + 1, 64 ** depth)
check(ok, "every prefix cell of the gate-4 path contains 67/63")
print(f"PASS {checks} checks")
