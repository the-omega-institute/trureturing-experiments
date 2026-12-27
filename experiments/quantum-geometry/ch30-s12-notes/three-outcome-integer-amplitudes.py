"""Integer-amplitude pure states that realize three outcome probabilities.

Supports three-outcome-integer-amplitudes.md. Standard library only.
Prints PASS <n> checks.
"""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def is_square(n):
    return n >= 0 and isqrt(n) ** 2 == n


def bad(n):
    """n has the form 4^a (8b+7), so it is not a sum of three squares."""
    while n % 4 == 0:
        n //= 4
    return n % 8 == 7


def two_squares(n):
    m, p = n, 2
    while p * p <= m:
        e = 0
        while m % p == 0:
            m //= p
            e += 1
        if p % 4 == 3 and e % 2:
            return False
        p += 1
    return not (m > 1 and m % 4 == 3)


def least_squares(n):
    """Least number of positive squares with sum n (n >= 1)."""
    if is_square(n):
        return 1
    if two_squares(n):
        return 2
    return 4 if bad(n) else 3


def squarefree_part(n):
    out, p = 1, 2
    while p * p <= n:
        while n % (p * p) == 0:
            n //= p * p
        if n % p == 0:
            out *= p
            n //= p
        p += 1
    return out * n


def best_total(masses, limit):
    return min(sum(least_squares(t * m) for m in masses) for t in range(1, limit + 1))


# The example of the book.
groups = ((3, 2, 1, 1), (4,), (5, 2, 2))
check([sum(a * a for a in g) for g in groups] == [15, 16, 33], "sums 15, 16, 33")
check(sum(len(g) for g in groups) == 8, "eight amplitudes")

# Obstruction for 15:16:33.
classes = sorted(squarefree_part(a * b) for a, b in ((15, 16), (16, 33), (15, 33)))
check(classes == [15, 33, 55], "square classes 15, 33, 55")
check(all(not two_squares(c) for c in classes), "no class is a sum of two squares")
check(15 % 8 == 7 and 55 % 8 == 7, "classes 15 and 55 are 7 mod 8")
check(best_total((15, 16, 33), 20000) == 8, "no multiplier t <= 20000 needs fewer than eight")

# Every triple of positive integers has a good pair, and eight squares suffice.
for a, b, c in product(range(1, 41), repeat=3):
    pairs = (a * b, a * c, b * c)
    assert not all(bad(p) for p in pairs)
    pivot = {0: a, 1: a, 2: b}[next(k for k, p in enumerate(pairs) if not bad(p))]
    assert sum(least_squares(pivot * m) for m in (a, b, c)) <= 8
check(True, "good pair and eight squares for all triples up to 40")

# Every primitive dyadic triple with denominator at most 32 needs at most seven.
worst = {}
for s in range(2, 6):
    total = 2**s
    worst[total] = max(best_total((a, b, total - a - b), 256)
                       for a in range(1, total) for b in range(1, total - a)
                       if gcd(gcd(a, b), total - a - b) == 1)
check(all(v <= 7 for v in worst.values()), "denominators 4..32 need at most seven")
check(best_total((15, 16, 33), 256) == 8, "denominator 64 needs eight")

# Four primitive integers: the sum of squares has 2-adic valuation at most 2.
for v in product(range(-9, 10), repeat=4):
    if gcd(gcd(v[0], v[1]), gcd(v[2], v[3])) != 1:
        continue
    n = sum(x * x for x in v)
    assert n % 8 != 0
check(True, "valuation at most 2 for four primitive integers in [-9, 9]")

# Five amplitudes reach every open set: the construction on a grid of targets.
k = 12
N = 2**k
for p, q in product((Fraction(n, 13) for n in range(1, 12)), repeat=2):
    if p + q >= 1:
        continue
    a = isqrt(int(N * N * p))
    a -= 1 - a % 2
    b = isqrt(int(N * N * q))
    b -= 1 - b % 2
    m = N * N - a * a - b * b
    assert m > 0 and m % 8 == 6 and not bad(m)
    got = (Fraction(a * a, N * N), Fraction(b * b, N * N))
    assert abs(got[0] - p) < Fraction(4, N) and abs(got[1] - q) < Fraction(4, N)
    assert abs((1 - got[0] - got[1]) - (1 - p - q)) < Fraction(8, N)
check(True, "five-amplitude construction on a grid of targets")
calibration = ((109,), (101,), (1013, 18, 1))
check(sum(x * x for g in calibration for x in g) == 1024**2, "calibration (109)|(101)|(1013,18,1)")

print(f"PASS {checks} checks")
