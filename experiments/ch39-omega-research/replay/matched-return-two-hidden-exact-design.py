"""Certify the exact radius of the fixed signed three-mean matrix at the physical ratio."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


def main():
    root = Path(__file__).resolve().parent
    signed_design = run_path(str(root / "matched-return-two-hidden-signed-design.py"))
    signed_design["matrix_certificate"]()
    matrix = signed_design["C"]
    slope_lower = Fraction(5801079872637440, 10**17)
    slope_upper = Fraction(5801079872637441, 10**17)
    slope_endpoints = (slope_lower, slope_upper)
    targets = tuple(1 + Fraction(965, 2636) * slope for slope in slope_endpoints)
    sine_squared = lambda t: 4 * t * t / (1 + t * t) ** 2
    assert sine_squared(slope_lower) < Fraction(405317, 30313442) < sine_squared(slope_upper)

    equality_directions = []
    for pivot, (axial, x_row, y_row) in enumerate(matrix):
        assert axial > 0
        others = [row for i, row in enumerate(matrix) if i != pivot]
        for signs in product((-1, 1), repeat=5):
            a, x, y = (
                sum(sign * row[column] for sign, row in zip(signs, others))
                for column in range(3)
            )
            remaining = tuple(1 - q * a for q in targets)
            cube_bounds = tuple(q * axial for q in targets)
            if any(all(sign * s > b for s, b in zip(remaining, cube_bounds)) for sign in (-1, 1)):
                continue

            x_values = tuple(q * axial * x + s * x_row for q, s in zip(targets, remaining))
            y_values = tuple(q * axial * y + s * y_row for q, s in zip(targets, remaining))
            if x_values == (0, 0) and y_values == tuple(-axial * t for t in slope_endpoints):
                # All quantities are affine in t, so endpoint equality and
                # feasibility at both endpoints imply exact contact throughout.
                assert all(abs(s) <= b for s, b in zip(remaining, cube_bounds))
                equality_directions.append((pivot, signs))
            else:
                outer_square = max(map(abs, x_values))**2 + max(map(abs, y_values))**2
                assert outer_square < (slope_lower * axial) ** 2
    assert equality_directions == [(0, (1, 1, 1, 1, 1))]
    print("Exact supported coefficient 965/2636, with equality in direction (0,-1).")


if __name__ == "__main__":
    main()
