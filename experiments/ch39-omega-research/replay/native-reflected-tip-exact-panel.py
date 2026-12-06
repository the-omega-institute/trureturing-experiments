"""Check the gate enumeration and rational margin in the finite tip attainment proof."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


def check_rows():
    source = Path(__file__).with_name("matched-return-odd-zero.py")
    hamilton = run_path(str(source))["hamilton"]
    trigrams = [(1, *signs) for signs in product((-1, 1), repeat=3)]
    factors = {hamilton(first, second) for first, second in product(trigrams, repeat=2)}
    axial_count = 0
    for left, right in product(factors, repeat=2):
        row = tuple(
            Fraction(-(left[0] * y + right[0] * x), 8)
            for x, y in zip(left[1:], right[1:])
        )
        assert all(coefficient.denominator == 1 for coefficient in row)
        assert max(map(abs, row)) <= 2
        if abs(row[2]) == 2:
            axial_count += 1
            assert row[:2] == (0, 0)
            real, axial = (left, right) if left[0] else (right, left)
            assert real[0] and real[1:] == (0, 0, 0)
            assert axial[:3] == (0, 0, 0) and axial[3]
        elif abs(row[2]) == 1:
            assert max(map(abs, row[:2])) <= 1
    assert axial_count


def check_finite_margins():
    limit = Fraction(1, 2**64)
    scaled_log = 67 * limit  # x log(8/x) is increasing on this interval.
    assert 2**14 + 8 * 2**21 * limit**3 < 2**15
    assert 2**14 + 2**13 * scaled_log < 2**15
    even = Fraction(1, 64)
    assert 40 * 2**14 * limit**2 < even
    assert 2**50 * scaled_log + 6 * 2**8 * limit < Fraction(1, 64)
    assert 4 * (50**2 + 25**2 + (50 * 25)**2 * limit**4) < 128**2

    vertex, speed, deviation = 16, 32, 2**19
    generator_difference = 8 * (
        Fraction(1, 2) * (vertex + speed) * deviation
        + (2**10 * vertex**2 + 2**12 * vertex * speed) * deviation * limit
    )
    assert generator_difference < 2**29
    assert generator_difference + 8 * 2**21 * limit**2 < 2**30
    assert Fraction(1, 8) - 2**30 * limit > Fraction(1, 16)
    assert 2 * (128 + 2**30 * limit) < 2**9
    assert 2**9 * 2**44 + 2**31 * 4 < 2**54
    assert 2**56 * limit == Fraction(1, 256)

    for axial_lower, transverse_upper in (
        (Fraction(1, 4), Fraction(1, 256)),
        (Fraction(63, 64), Fraction(33, 64)),
    ):
        assert transverse_upper + even < axial_lower
        assert 2 * transverse_upper + even < 2 * axial_lower


def check_geometric_constants():
    chart_radius = Fraction(1, 32)
    tip_limit = Fraction(1, 2**64)
    depth_first = 2 * 2
    depth_second = 4 * 2**2 + 2 * 4
    depth_third = 32 * 2**3 + 3 * 4 * 2 * 4 + 2 * 16
    secant_second = 20 * depth_first**2 + 4 * depth_second
    secant_third = 256 * depth_first**3 + 3 * 20 * depth_first * depth_second + 4 * depth_third
    assert depth_second + 2 * 4 * depth_first + secant_second * chart_radius == 69
    assert depth_third + 3 * secant_second + secant_third * chart_radius == 2372
    assert 8 + Fraction(3, 2) * (2 + chart_radius) < 12
    assert 16**2 * (1 + 2**10 * tip_limit)**4 < 2**12
    assert 2**12 // 8 + 8 * 2**12 < 2**17
    assert 4**2 < 5**2 * (1 - (64 * tip_limit)**2)
    assert 4**2 < 10**2 * (1 - (64 * tip_limit)**2)**3
    assert 2 * 2**10 + 2 * 2**12 + Fraction(2**12 + 3 * 2**11, 2) < 2**20


if __name__ == "__main__":
    check_rows()
    check_finite_margins()
    check_geometric_constants()
    print("All native gate factors, finite tip margins, and geometric constants passed.")
