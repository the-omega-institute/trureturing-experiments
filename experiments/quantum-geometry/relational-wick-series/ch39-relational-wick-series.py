"""Exact flat acoustic scaling fixtures for the relational Wick-series proof."""

from fractions import Fraction as F
from itertools import product
from math import factorial


def check_window(resolution):
    radius = F(1, 16 * resolution)
    offsets = (-radius, radius)
    inverse_scale = F(1, resolution)
    acoustic_speed = F(1, 2)
    # The common Minkowski metric uses physical light speed one.
    min_x = inverse_scale - 2 * radius
    max_x = inverse_scale + 2 * radius
    max_dt = 2 * radius
    min_denominator = min_x**2 - (acoustic_speed * max_dt)**2
    max_denominator = max_x**2 + 2 * (2 * radius)**2
    assert min_x**2 > max_dt**2
    assert min_denominator == F(195, 256) * inverse_scale**2
    assert max_denominator == F(83, 64) * inverse_scale**2

    for corner_a, corner_b in product(product(offsets, repeat=4), repeat=2):
        dt, x, y, z = tuple(b - a for a, b in zip(corner_a, corner_b))
        x += inverse_scale
        denominator = x*x + y*y + z*z - (acoustic_speed * dt)**2
        assert min_denominator <= denominator <= max_denominator
        assert 1 / denominator >= F(64, 83) * resolution**2
    return F(64, 83) * resolution**2


def main():
    orders = (0, 1, 4, 9, 16, 32)
    worst_ratios = {}
    for resolution in (8, 16, 32, 64):
        lower = check_window(resolution)
        for order in orders:
            degree = (8 + order) // 2 + 1
            exponent = 2 * degree - (8 + order)
            assert exponent > 0
            # Wick exponential at unit angle, with the common positive
            # flat-vacuum normalization removed.
            ratio = lower**degree / (factorial(degree) * resolution**(8 + order))
            if order in worst_ratios:
                assert ratio == worst_ratios[order] * 2**exponent
            worst_ratios[order] = ratio
    print("Passed 1,024 rational window-corner checks and 24 Wick growth checks.")
    print("Each selected degree grows faster than the test seminorm at its assigned order.")


if __name__ == "__main__":
    main()
