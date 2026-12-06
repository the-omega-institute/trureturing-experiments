"""Enclose the proper time and Ramsey phase for a de Sitter curvature probe."""

from fractions import Fraction
from math import factorial
from pathlib import Path
from runpy import run_path


fan = run_path(str(
    Path(__file__).resolve().parents[1]
    / "timelike-riemann-fan"
    / "ch39-timelike-riemann-fan.py"
))


def cosh_bounds(x):
    assert abs(x) <= 1
    lower = sum(x ** (2 * degree) / factorial(2 * degree) for degree in range(13))
    next_term = x**26 / factorial(26)
    return lower, lower + 2 * next_term


def proper_time_bounds(h):
    left = cosh_bounds(3 * h)
    right = cosh_bounds(5 * h)
    target = (3 * left[0] - right[1]) / 2, (3 * left[1] - right[0]) / 2
    lo, hi = Fraction(0), h
    assert 1 < target[0] <= target[1] < cosh_bounds(hi)[0]
    for _ in range(40):
        mid = (lo + hi) / 2
        test = cosh_bounds(mid)
        if test[1] < target[0]:
            lo = mid
        else:
            assert test[0] > target[1]
            hi = mid
    return lo, hi


def sine_bounds(x):
    assert 0 <= x <= 1
    return x - x**3 / 6, x - x**3 / 6 + x**5 / 120


def check():
    fan["check_de_sitter"]()
    h = Fraction(1, 64)
    for scale in (h, h / 2):
        lo, hi = proper_time_bounds(scale)
        assert 7 * scale**3 < scale - hi <= scale - lo < 9 * scale**3

        # At unit gap the flat phase after reference subtraction is zero.
        # The curved result has opposite sine sign and an order-s^3 bias.
        sin_lo = sine_bounds(scale - hi)[0]
        sin_hi = sine_bounds(scale - lo)[1]
        assert 7 * scale**3 < sin_lo <= sin_hi < 9 * scale**3

        coefficient = 3 * (lo**2 - scale**2) / scale**4, 3 * (hi**2 - scale**2) / scale**4
        assert -48 - 50 * scale**2 < coefficient[0] <= coefficient[1] < -48
        print(f"Scale {scale}: phase contrast lies between 7 and 9 times the cube of the scale.")

    # The two-scale estimator removes an arbitrary term linear in the scale.
    # Probability errors in a Ramsey reading contribute on the inverse cube scale.
    curvature, bias = Fraction(-48), Fraction(17, 5)
    assert 2 * (curvature + bias * h / 2) - (curvature + bias * h) == curvature
    assert 2 / (h / 2)**3 + 1 / h**3 == 17 / h**3

    # Pure equatorial product records differ at δτ, with
    # D^2 <= n sin(δτ/2)^2 <= n (δτ/2)^2 for any collective readout.
    clocks = 1 << 28
    assert clocks * (9 * h**3 / 2)**2 < Fraction(1, 8)
    print("The fixed-scale collective discrimination bound is below sqrt(1/8) for 2^28 clocks.")


if __name__ == "__main__":
    check()
