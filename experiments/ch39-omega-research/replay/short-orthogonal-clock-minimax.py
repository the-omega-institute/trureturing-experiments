#!/usr/bin/env python3
"""Replay the exact tangent minimax certificates for five and six right-joined legs."""

from fractions import Fraction
from itertools import product
from math import isqrt


SCALE = 10**12
LOWER = 536_994_844_000
UPPER = 536_994_845_000
PRIMARY_SIGNS = (1, -1, 1, 1)
REVERSED_SIGNS = (1, 1, -1, 1)


class Interval:
    """Closed bounds in integer units of 1/SCALE."""

    def __init__(self, low, high):
        self.low = low
        self.high = high

    def __add__(self, other):
        return Interval(self.low + other.low, self.high + other.high)

    def __neg__(self):
        return Interval(-self.high, -self.low)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = (
            self.low * other.low,
            self.low * other.high,
            self.high * other.low,
            self.high * other.high,
        )
        return Interval(min(products) // SCALE, -(-max(products) // SCALE))

    def reciprocal(self):
        assert self.low * self.high > 0
        return Interval(SCALE**2 // self.high, -(-SCALE**2 // self.low))

    def missing_circle_coordinate(self, sign):
        nearest = 0 if self.low <= 0 <= self.high else min(abs(self.low), abs(self.high))
        farthest = max(abs(self.low), abs(self.high))
        lower_squared = SCALE**2 - farthest**2
        upper_squared = SCALE**2 - nearest**2
        lower = isqrt(lower_squared)
        upper = isqrt(upper_squared)
        if upper**2 < upper_squared:
            upper += 1
        result = Interval(lower, upper)
        return result if sign > 0 else -result

    def inside(self, outer):
        return outer.low <= self.low <= self.high <= outer.high

    def disjoint_from_symmetric(self, radius):
        return self.low > radius or self.high < -radius


ZERO = Interval(0, 0)
ONE = Interval(SCALE, SCALE)
PRIMARY_BOX = (
    Interval(536_000_000_000, 538_000_000_000),
    Interval(536_000_000_000, 538_000_000_000),
    Interval(234_000_000_000, 236_000_000_000),
    Interval(-538_000_000_000, -536_000_000_000),
)


class Differentiable:
    """An interval and its four outward-rounded first derivatives."""

    def __init__(self, value, derivatives):
        self.value = value
        self.derivatives = derivatives

    def __add__(self, other):
        return Differentiable(
            self.value + other.value,
            tuple(left + right for left, right in zip(self.derivatives, other.derivatives, strict=True)),
        )

    def __neg__(self):
        return Differentiable(-self.value, tuple(-value for value in self.derivatives))

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        return Differentiable(
            self.value * other.value,
            tuple(
                left * other.value + self.value * right
                for left, right in zip(self.derivatives, other.derivatives, strict=True)
            ),
        )


def long_block_sums(a, b, zero):
    """Return the three four-step, two five-step, and one six-step signed sums."""
    gap_three = [b[i] * b[i + 1] for i in range(3)]
    gap_four = [a[i] * a[i + 2] - b[i] * a[i + 1] * b[i + 2] for i in range(2)]
    gap_five = a[3] * gap_three[0] + b[3] * (a[2] * a[1] * b[0] + b[2] * a[0])
    four = [a[i] + a[i + 1] + gap_three[i] for i in range(3)]
    five = [
        sum(a[i:i + 3], zero) + gap_three[i] + gap_three[i + 1] + gap_four[i]
        for i in range(2)
    ]
    six = sum(a, zero) + sum(gap_three, zero) + sum(gap_four, zero) + gap_five
    return four, five, six


def could_satisfy(box, signs, bound):
    b = [coordinate.missing_circle_coordinate(sign) for coordinate, sign in zip(box, signs, strict=True)]
    four, five, six = long_block_sums(box, b, ZERO)
    return all(not block.disjoint_from_symmetric(bound) for block in (*four, *five, six))


def cover(bound, neighborhoods):
    visited = 0
    retained = set()
    for tail in product((1, -1), repeat=3):
        signs = (1, *tail)
        pending = [(Interval(-bound, bound),) * 4]
        target = neighborhoods.get(signs)
        while pending:
            box = pending.pop()
            visited += 1
            if not could_satisfy(box, signs, bound):
                continue
            if target and all(coordinate.inside(outer) for coordinate, outer in zip(box, target, strict=True)):
                retained.add(signs)
                continue
            index = max(range(4), key=lambda j: box[j].high - box[j].low)
            low, high = box[index].low, box[index].high
            assert high - low >= 2, (signs, index, low, high)
            middle = (low + high) // 2
            for half in (Interval(low, middle), Interval(middle, high)):
                pending.append(box[:index] + (half,) + box[index + 1:])
    assert retained == set(neighborhoods)
    return visited


def polynomial(e):
    return e**6 + 6 * e**5 - e**4 - 22 * e**3 - 11 * e**2 + 10 * e + 1


def certify_six_upper():
    lower, upper = Fraction(LOWER, SCALE), Fraction(UPPER, SCALE)
    assert polynomial(lower) > 0 > polynomial(upper)
    assert 6 * upper**5 + 30 * upper**4 + 10 - 66 * lower**2 - 22 * lower < 0
    # Cross multiplication gives two polynomials of degree at most eight.
    for e in range(-4, 5):
        factor = 2 - e**2
        numerator = 1 - e + e**3
        denominator = (1 + e) * factor
        shifted_numerator = numerator + factor * (e**2 + 3 * e - 1)
        identity = (1 - e**2) * (denominator**2 - numerator**2) - shifted_numerator**2
        assert identity == factor * polynomial(e)

    low, high = Fraction(536, 1000), Fraction(537, 1000)
    assert low <= lower <= upper <= high
    x_low = (1 - high + low**3) / ((1 + high) * (2 - low**2))
    x_high = (1 - low + high**3) / ((1 + low) * (2 - high**2))
    g_low = (low**2 + 3 * low - 1) / (1 + high)
    g_high = (high**2 + 3 * high - 1) / (1 + low)
    assert x_low > 0 and g_low > 0
    assert x_high < low
    assert 0 < low**2 + 2 * low - 1 < high**2 + 2 * high - 1 < low
    assert -low < low - g_high < high - g_low < low
    assert 0 < 2 * x_low - high + g_low < 2 * x_high - low + g_high < low
    assert 0 < x_low * (2 - high**2) - high**2 < x_high * (2 - low**2) - low**2 < low


def certify_six_monotonicity():
    first_coordinates = []
    second_coordinates = []
    for i, (value, sign) in enumerate(zip(PRIMARY_BOX, PRIMARY_SIGNS, strict=True)):
        first_coordinates.append(Differentiable(value, tuple(ONE if i == j else ZERO for j in range(4))))
        second = value.missing_circle_coordinate(sign)
        derivative = -(value * second.reciprocal())
        second_coordinates.append(Differentiable(second, tuple(derivative if i == j else ZERO for j in range(4))))
    zero = Differentiable(ZERO, (ZERO,) * 4)
    _, five, full = long_block_sums(first_coordinates, second_coordinates, zero)
    dg = full.derivatives
    df = five[0].derivatives
    assert all(df[i].low > 0 for i in (0, 1, 2))
    assert all(dg[i].low > 0 for i in (2, 3))
    for i in (0, 1):
        mixed = dg[i] * df[2] - dg[2] * df[i]
        assert mixed.high < 0


def certify_five_constants():
    low, high = Fraction(442, 1000), Fraction(443, 1000)
    assert (1 + low)**3 < 3 < (1 + high)**3
    assert 5 * high**2 < 1
    assert low**2 + 3 * low - 1 > 0
    assert high**2 + high - 1 < 0
    assert 2 - 3 * high - high**2 - high**3 > 0


if __name__ == "__main__":
    certify_five_constants()
    certify_six_upper()
    lower_count = cover(LOWER, {})
    upper_count = cover(UPPER, {PRIMARY_SIGNS: PRIMARY_BOX, REVERSED_SIGNS: PRIMARY_BOX[::-1]})
    certify_six_monotonicity()
    print(f"Five-leg coefficient bounds passed. Six-leg exclusion covered {lower_count:,} boxes.")
    print(f"Six-leg localization covered {upper_count:,} boxes, with both monotonicity inequalities certified.")
