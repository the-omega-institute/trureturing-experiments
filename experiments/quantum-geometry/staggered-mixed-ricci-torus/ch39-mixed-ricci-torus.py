"""Rational intervals for fixed and tuned finite-period Ricci resonances."""

from dataclasses import dataclass
from fractions import Fraction as F
from math import factorial, isqrt


@dataclass(frozen=True)
class Bounds:
    low: F
    high: F

    def __add__(self, other):
        return Bounds(self.low + other.low, self.high + other.high)

    def __sub__(self, other):
        return Bounds(self.low - other.high, self.high - other.low)

    def __mul__(self, other):
        endpoints = tuple(x * y for x in (self.low, self.high) for y in (other.low, other.high))
        return Bounds(min(endpoints), max(endpoints))

    def __truediv__(self, other):
        assert 0 < other.low
        return self * Bounds(1 / other.high, 1 / other.low)

    def sqrt(self):
        assert 0 <= self.low
        grid = 2**100

        def floor_scaled_sqrt(x):
            return isqrt(x.numerator * grid**2 // x.denominator)

        return Bounds(F(floor_scaled_sqrt(self.low), grid), F(floor_scaled_sqrt(self.high) + 1, grid))

    def square(self):
        assert 0 <= self.low
        return Bounds(self.low**2, self.high**2)

    def narrow(self):
        """Round outward to a common rational grid before further compositions."""
        grid = 2**100
        return Bounds(F(self.low * grid // 1, grid), F(-(-self.high * grid // 1), grid))


def fixed(x):
    return Bounds(F(x), F(x))


def arctan_remainder_bounds(x):
    total = sum((-1)**n * x**(2*n + 1) / (2*n + 1) for n in range(32))
    return Bounds(total, total + x**65 / 65)


def sine_bounds(angle):
    assert 0 <= angle.low <= angle.high < 1

    def partial(x, terms):
        return sum((-1)**n * x**(2*n + 1) / factorial(2*n + 1) for n in range(terms))

    return Bounds(partial(angle.low, 14), partial(angle.high, 15)).narrow()


PI = (fixed(16) * arctan_remainder_bounds(F(1, 5)) -
      fixed(4) * arctan_remainder_bounds(F(1, 239))).narrow()


def check_mesh(period):
    heavy_mass, light_mass = fixed(3), fixed(2)
    transverse, fixed_graviton = fixed(4), fixed(F(1, 2))
    mass_gap = heavy_mass.square() - light_mass.square()
    angle = PI / fixed(period)
    half_sine = sine_bounds(angle)
    ratio = half_sine / angle
    transverse_symbol = transverse * ratio
    fixed_symbol = fixed_graviton * ratio
    light_base = light_mass.square() + transverse_symbol.square()
    heavy_base = heavy_mass.square() + transverse_symbol.square()
    time_step = angle / (fixed(2) * transverse)
    scale = (time_step / fixed(2)).square()

    # The spatial-only gap is already positive at the unchanged physical box.
    heavy = heavy_base.sqrt()
    light = (light_base + fixed_symbol.square()).sqrt()
    gap = heavy - light - fixed_symbol
    assert gap.low > 0
    assert gap.low > (fixed_graviton * (fixed(1) - ratio)).high

    # The small root of U - scale * U * (U + light_base) = radius is
    # rationalized so that a narrow interval survives small scale.
    radius = mass_gap.square() / (fixed(4) * heavy_base)
    linear = fixed(1) - scale * light_base
    discriminant = linear.square() - fixed(4) * scale * radius
    symbol_square = (fixed(2) * radius / (linear + discriminant.sqrt())).narrow()
    assert radius.high < symbol_square.low and symbol_square.high < (fixed(2) * radius).low
    assert symbol_square.high < heavy_base.low
    assert (fixed(2) * scale * heavy_base * symbol_square).high < mass_gap.low
    assert (scale * (light_base + symbol_square)).high < 1
    assert (scale * heavy_base).high < 1
    assert symbol_square.low > fixed_graviton.high**2

    tuned_spacing = fixed(2) * half_sine / symbol_square.sqrt()
    fixed_spacing = fixed(2) * angle / fixed_graviton
    length_ratio = (tuned_spacing / fixed_spacing).narrow()
    assert 0 < length_ratio.low <= length_ratio.high < 1
    cfl = (time_step / tuned_spacing).square() + fixed(F(1, 8)) + scale * heavy_mass.square()
    assert cfl.high < 1
    assert (time_step / fixed_spacing).square().high < (time_step / tuned_spacing).square().low

    split_sine = sine_bounds(fixed(2) * angle)
    spatial_spacing_y = fixed(2) * angle / transverse
    normalized_vertex = (symbol_square * (split_sine / spatial_spacing_y).square() / fixed(2)).narrow()
    length_error = ((fixed(1) - length_ratio) / angle.square()).narrow()
    vertex_error = ((fixed(2) - normalized_vertex) / angle.square()).narrow()
    assert 0 < length_error.low <= length_error.high < F(1, 2)
    assert 0 < vertex_error.low <= vertex_error.high < 4

    print(
        f"N={period:3}: fixed gap > {float(gap.low):.8g}, "
        f"tuned Lx/Lx* ≈ {float(length_ratio.low):.10f}, "
        f"vertex times sqrt(2) ≈ {float(normalized_vertex.low):.10f}"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    for size in (8, 16, 32, 64, 128):
        check_mesh(size)
