"""Replay the three exact interval bounds in Equal-Time Waist Designs."""

from fractions import Fraction
from math import isqrt


SCALE = 1 << 100


def sqrt_floor(value):
    return isqrt(value.numerator * SCALE * SCALE // value.denominator)


class Interval:
    def __init__(self, low, high=None):
        self.low = Fraction(low)
        self.high = self.low if high is None else Fraction(high)

    @classmethod
    def coerce(cls, value):
        return value if isinstance(value, cls) else cls(value)

    def __add__(self, other):
        other = self.coerce(other)
        return Interval(self.low + other.low, self.high + other.high)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.high, -self.low)

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return self.coerce(other) + (-self)

    def __mul__(self, other):
        other = self.coerce(other)
        products = [a * b for a in (self.low, self.high) for b in (other.low, other.high)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def reciprocal(self):
        assert self.low > 0
        return Interval(1 / self.high, 1 / self.low)

    def __truediv__(self, other):
        return self * self.coerce(other).reciprocal()

    def __rtruediv__(self, other):
        return self.reciprocal() * other

    def sqrt(self):
        assert self.low >= 0
        return Interval(
            Fraction(sqrt_floor(self.low), SCALE),
            Fraction(sqrt_floor(self.high) + 1, SCALE),
        )


root_two = Interval(2).sqrt()
radius = (root_two - 1) / 2
meridian = 1 / root_two


def meridian_polynomial(s, k):
    return 1 - 2 * s + (s - 2) * s**4 + k * (1 + s) * (1 - s)**4


def verify_meridian_coefficient():
    s = Interval("0.46822469", "0.46822470")
    k = Fraction(3, 2) - root_two
    assert meridian_polynomial(s.low, k.low) > 0 > meridian_polynomial(s.high, k.high)
    m = (1 - s) * (1 - s)
    s_squared = s * s
    denominator_term = 1 + s_squared * s_squared + k * m * m
    coefficient = root_two * radius * m * s_squared / (8 * denominator_term * denominator_term.sqrt())
    assert Fraction("0.00209484") < coefficient.low <= coefficient.high < Fraction("0.00209486")
    print("Meridian maximizing root and coefficient", float(coefficient.low), float(coefficient.high))


def verify_tilted_coefficient():
    a, b, c = Fraction(1), Fraction(97, 100), Fraction(8, 5)
    cosine, sine = Fraction(12, 13), Fraction(5, 13)
    M = (a * cosine + c * sine) / root_two
    U = radius * Interval(b * b + (c * cosine - a * sine)**2).sqrt()
    first = Interval(a * a * cosine**2 / 2) + radius * radius * a * a * sine**2
    last = Interval(c * c * sine**2 / 2) + radius * radius * c * c * cosine**2
    total = first.sqrt() + radius * b + last.sqrt()
    assert M.low > U.high > 0
    assert (M * M + U * U).sqrt().high < total.low <= total.high < (M + U).low
    normal_square = Interval(a * a + b * b + c * c)
    coefficient = a * b * c / (8 * normal_square * normal_square.sqrt())
    assert Fraction("0.02031667") < coefficient.low <= coefficient.high < Fraction("0.02031669")
    print("Tilted length bracket and coefficient", float(coefficient.low), float(coefficient.high))


def verify_equal_angle_gap():
    h_squared, radius_squared = meridian * meridian, radius * radius
    difference = h_squared - radius_squared
    margins = []
    for index in range(128):
        left, right = Fraction(index, 128), Fraction(index + 1, 128)
        inner = 4 * h_squared * radius_squared + difference * difference * left**2
        lower_three = radius + (h_squared + radius_squared + inner.sqrt()).sqrt()
        upper_two = meridian * Interval(1 + right).sqrt() + radius * Interval(2 - left).sqrt()
        margins.append(lower_three.low - upper_two.high)
    assert min(margins) > Fraction("0.03")
    print("Equal-angle gap across 128 cells", float(min(margins)))


if __name__ == "__main__":
    verify_meridian_coefficient()
    verify_tilted_coefficient()
    verify_equal_angle_gap()
