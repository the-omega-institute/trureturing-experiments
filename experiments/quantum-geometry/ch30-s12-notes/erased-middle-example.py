"""The three-frame record 34 | ? | 29 and the odd-part maximum of its layer.

Supports erased-middle-example.md. Standard library only. Prints PASS <n> checks.
"""

from fractions import Fraction
from math import gcd

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def convergents(x):
    h0, h1, k0, k1 = 0, 1, 1, 0
    while True:
        a = x.numerator // x.denominator
        h0, h1, k0, k1 = h1, a * h1 + h0, k1, a * k1 + k0
        yield Fraction(h1, k1)
        x -= a
        if x == 0:
            return
        x = 1 / x


X = 64**3
n = 3 * 5 * 7 * 11 * 13 * 17
check(n <= X < n * 19, "largest odd primorial at most 64^3")
P, w, j, T = 64 + 34, 1, 1, 29
Z = 64**w - 1
L = (P * 64**w + T * pow(64, -j, n)) % n
completions = [(P * 64**w + x) * 64**j + T for x in range(Z + 1)]
check(all(gcd(q, n) == gcd(L + x, n) for x, q in enumerate(completions)), "gcd(q,n) = gcd(L+x,n)")
passing = [x for x, q in enumerate(completions) if Z * (n // gcd(q, n)) ** 2 < n]
check(passing == [62], "exactly one passing completion, x = 62")
q = completions[62]
check(q == 405405 == 3**4 * 5 * 7 * 11 * 13, "recovered address")
middle = Fraction(2 * L + Z, 2 * n)
check(Fraction(L + 62, n) == Fraction(6, 17) and Fraction(6, 17) in convergents(middle),
      "6/17 is a convergent of the midpoint")

# 405405 has the largest divisor ratio of the odd part in its layer.
sigma = [0] * (2 * X)
for d in range(1, 2 * X):
    for m in range(d, 2 * X, d):
        sigma[m] += d


def odd_ratio(m):
    while m % 2 == 0:
        m //= 2
    return Fraction(sigma[m], m)


best = max(odd_ratio(m) for m in range(X, 2 * X))
check(best == odd_ratio(405405) == Fraction(1408, 585), "maximum 1408/585")
check([m for m in range(X, 2 * X) if odd_ratio(m) == best] == [405405], "unique maximizer")

print(f"PASS {checks} checks")
