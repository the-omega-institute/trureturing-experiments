"""Exact arithmetic for the round bound and all 64 marked native letters."""

from fractions import Fraction
from itertools import product
from math import prod


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def cross(left, right):
    x, y, z = left
    u, v, w = right
    return (y * w - z * v, z * u - x * w, x * v - y * u)


assert Fraction(22, 7) ** 2 < 10
assert Fraction(17, 24) ** 2 > Fraction(1, 2)
mean_square_bound = Fraction(1, 6) + Fraction(17, 96) + Fraction(5, 64)
assert mean_square_bound == Fraction(27, 64) < Fraction(13, 20) ** 2
assert Fraction(13, 40) + 2 * Fraction(1, 240) == Fraction(1, 3)
assert (1 + Fraction(15, 32)) / 9 == Fraction(47, 288) < 1 - Fraction(8, 9) ** 2

trigrams = tuple(product((-1, 1), repeat=3))
primes = (2, 3, 5, 7, 11, 13)
admitted = set()
for left, right in product(trigrams, repeat=2):
    w = Fraction(1 + dot(left, right), 4)
    x, y, z = (Fraction(a - b - c, 4) for a, b, c in zip(left, right, cross(left, right)))
    assert dot((w, x, y, z), (w, x, y, z)) == 1
    hamming = sum(a != b for a, b in zip(left, right))
    assert (w == Fraction(1, 2)) == (hamming == 1)
    if w == Fraction(1, 2):
        admitted.add(prod(p for p, sign in zip(primes, left + right) if sign == 1))
        assert w * w + x * x - y * y - z * z == 0

assert len(admitted) == 24 and {2, 13, 2310} <= admitted
print('PASS. The exact round bound excludes two ordered half guards on the outer lift.')
print('PASS. The 24 registered first letters all have squared marked Hopf chord 2.')
print('PASS. At the stated product-clock calibration, eight guard legs fit the laboratory duration and nine do not.')
