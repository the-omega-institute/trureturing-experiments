"""Enclose a dual-Berger length lower bound for a registered body-diagonal step."""

from fractions import Fraction

from mpmath import iv


iv.dps = 32
target = 5 * iv.pi / 12


def angle(value):
    return iv.pi * value.numerator / value.denominator


def k_squared(value):
    square = iv.cos(angle(value)) ** 2
    return square * (1 + 2 * square)


def lower_integral(start, end, momentum, cells):
    if start == end:
        return iv.mpf(0)
    length = (end - start) / cells
    return angle(length) * sum(
        iv.sqrt(1 - momentum ** 2 / k_squared(start + index * length))
        for index in range(1, cells + 1)
    )


# Maximal excursion M lies between pi/4 and pi/3 if the putative path length
# is below target. In a bin, choose momentum strictly below k at its upper end.
end = Fraction(1, 4)
excursion_floor = None
for index in range(48):
    lo = end + Fraction(index, 576)
    hi = end + Fraction(index + 1, 576)
    momentum = iv.sqrt(k_squared(hi)).a - iv.mpf('0.0001')
    assert momentum.a > 0 and (momentum ** 2).b < k_squared(hi).a
    bound = momentum * angle(end) + lower_integral(Fraction(0), end, momentum, 128)
    bound += 2 * lower_integral(end, lo, momentum, 32)
    assert bound.a > target.b, (lo, hi, bound)
    excursion_floor = bound.a if excursion_floor is None else min(excursion_floor, bound.a)

assert Fraction(5, 3) ** 2 < 3
print('PASS. The dual-clock length of each body-diagonal step is at least 5*pi/12 in units of a.')
print('Smallest calibrated lower bound over the 48 excursion bins:', excursion_floor)
