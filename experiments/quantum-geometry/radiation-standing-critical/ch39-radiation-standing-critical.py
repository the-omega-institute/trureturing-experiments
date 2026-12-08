"""Exact rational enclosures of the three double directions and their transverse signs."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from pathlib import Path
from runpy import run_path


SOURCE_SHA = "3ce4bd32e0cc19716d1738f71d27b52752e89f76d6932111ad2b39c524b08526"
BRACKETS = (
    ("0.109821495", "0.109821498"),
    ("0.112300853", "0.112300857"),
    ("9.324965481", "9.324965484"),
)


@dataclass(frozen=True)
class Interval:
    lower: Fraction
    upper: Fraction

    @classmethod
    def point(cls, value):
        point = Fraction(value)
        return cls(point, point)

    def __add__(self, other):
        return Interval(self.lower + other.lower, self.upper + other.upper)

    def __neg__(self):
        return Interval(-self.upper, -self.lower)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        ends = [a * b for a in (self.lower, self.upper) for b in (other.lower, other.upper)]
        return Interval(min(ends), max(ends))

    def __truediv__(self, other):
        assert other.lower > 0 or other.upper < 0
        return self * Interval(1 / other.upper, 1 / other.lower)

    def display(self):
        with localcontext() as context:
            context.prec = 45
            midpoint = (self.lower + self.upper) / 2
            return f"{Decimal(midpoint.numerator) / Decimal(midpoint.denominator):.24f}"


def bisect(poly, bracket, evaluate):
    lower, upper = map(Fraction, bracket)
    lower_sign = evaluate(poly, lower) > 0
    assert (evaluate(poly, upper) > 0) != lower_sign
    for _ in range(112):
        midpoint = (lower + upper) / 2
        value = evaluate(poly, midpoint)
        if value == 0:
            return Interval.point(midpoint)
        if (value > 0) == lower_sign:
            lower = midpoint
        else:
            upper = midpoint
    return Interval(lower, upper)


def horner(coefficients, argument):
    value = Interval.point(0)
    for coefficient in reversed(coefficients):
        value = value * argument + Interval.point(coefficient)
    return value


def remainder(dividend, divisor):
    # Degrees are fixed. Pop the exactly canceled leading term instead of
    # subtracting two correlated intervals for that coefficient.
    dividend = list(dividend)
    while len(dividend) >= len(divisor):
        offset = len(dividend) - len(divisor)
        factor = dividend.pop() / divisor[-1]
        for degree, coefficient in enumerate(divisor[:-1]):
            dividend[offset + degree] -= factor * coefficient
    return dividend


def enclose_double_direction(quartic):
    _, _, c, b, a = quartic
    derivative = [Interval.point(i) * coefficient for i, coefficient in enumerate(quartic) if i]
    quadratic_remainder = remainder(quartic, derivative)
    constant_remainder, linear_remainder = remainder(derivative, quadratic_remainder)
    # Every common root with the derivative is a root of the linear remainder.
    slope = -constant_remainder / linear_remainder
    two, three, four, six = map(Interval.point, (2, 3, 4, 6))
    transverse = ((six * a * slope + three * b) * slope + c)
    complementary_linear = b + two * a * slope
    complementary_constant = c + two * b * slope + three * a * slope * slope
    complement = complementary_linear * complementary_linear - four * a * complementary_constant
    return slope, transverse, complement


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "source",
        nargs="?",
        type=Path,
        default=Path(__file__).resolve().parent.parent / "radiation-single-standing-quartic"
        / "ch39-radiation-single-standing-quartic.py",
        help="path to the pinned one-standing-mode quartic script",
    )
    source = parser.parse_args().source
    assert sha256(source.read_bytes()).hexdigest() == SOURCE_SHA
    quartic = run_path(str(source))
    with redirect_stdout(StringIO()):
        quartic["check_sturm"]()
        discriminant = quartic["discriminant"]()
    for index, bracket in enumerate(BRACKETS, 1):
        x_value = bisect(discriminant, bracket, quartic["evaluate"])
        coefficients = [horner(row, x_value) for row in quartic["ROWS"]]
        direction, transverse, complement = enclose_double_direction(coefficients)
        assert transverse.lower > 0
        assert complement.upper < 0 if index == 1 else complement.lower > 0
        print(f"threshold {index}: X={x_value.display()}, W/A={direction.display()}")
        print(f"  transverse p_X coefficient={transverse.display()}")
        print(f"  complementary quadratic discriminant={complement.display()}")


if __name__ == "__main__":
    main()
