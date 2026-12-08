"""Exact rational comparisons for the single-carrier timing budget."""

from fractions import Fraction
from math import isqrt


def hundredths_floor_of_sqrt(value):
    scaled = value * 10_000
    return isqrt(scaled.numerator // scaled.denominator)


lambda_bound = Fraction(27, 50)
endpoint_floors = []
for index in range(1, 5):
    u = Fraction(index, 4)
    square = lambda_bound ** 2 + (3 + u * u) / (4 * (1 + u * u) ** 2)
    endpoint_floors.append(hundredths_floor_of_sqrt(square))

assert sum(endpoint_floors) == 342
assert lambda_bound + Fraction(sum(endpoint_floors), 400) == Fraction(279, 200)
pi_lower, pi_upper = Fraction(157, 50), Fraction(22, 7)
sqrt3_upper = Fraction(7, 4)
assert sqrt3_upper ** 2 > 3
assert sqrt3_upper * pi_upper / 4 < Fraction(279, 200)
assert Fraction(17, 24) ** 2 > Fraction(1, 2)
forward_square = pi_upper ** 2 * (Fraction(17, 32) + lambda_bound ** 2 / 2)
assert forward_square < Fraction(13, 5) ** 2

assert 4 * pi_lower / (9 * sqrt3_upper) - Fraction(4, 9) > Fraction(7, 20)
assert Fraction(2, 3) * (1 - 3 * sqrt3_upper / (4 * pi_lower)) > Fraction(29, 75)
native_square = 5 * (pi_upper / 3) ** 2 / 3 - Fraction(7, 20) * Fraction(29, 75)
assert native_square < Fraction(131, 100) ** 2

total_length = Fraction(13, 5) + pi_upper / 2 + 4 * Fraction(131, 100)
assert total_length < 3 * pi_lower
print('PASS. The common single-carrier path fits inside its original laboratory duration.')
