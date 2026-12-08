#!/usr/bin/env python3
"""Read the aggregate exceptional offset contacts from exact Gaussian rulings."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

from flint import fmpq_poly


def specialize_ruling(projection, fixed_coordinate, gaussian_sign, width):
    real = [0] * (width + 1)
    imaginary = [0] * (width + 1)
    for powers, coefficient in projection.to_dict().items():
        fixed_power, free_power = powers[fixed_coordinate], powers[1 - fixed_coordinate]
        exponent = gaussian_sign * fixed_power % 4
        coefficients = real if exponent % 2 == 0 else imaginary
        coefficients[free_power] += coefficient if exponent < 2 else -coefficient
    return fmpq_poly(real), fmpq_poly(imaginary)


def gaussian_order(real, imaginary, sign):
    for order in range(max(real.degree(), imaginary.degree()) + 1):
        parts = [0, 0]
        for component, polynomial in enumerate((real, imaginary)):
            for exponent, coefficient in enumerate(polynomial.coeffs()):
                power = (component + sign * exponent) % 4
                parts[power % 2] += coefficient if power < 2 else -coefficient
        if any(parts):
            return order
        real, imaginary = real.derivative(), imaginary.derivative()
    raise AssertionError("identically zero ruling")


def main():
    root = Path(__file__).resolve().parent
    geometry = run_path(str(root / "waist-four-four-equal-first-elimination.py"))
    finiteness = run_path(str(root / "waist-four-four-global-finiteness.py"))
    rows = (root / "waist-four-four-offset-degree-exact.log").read_text().splitlines()
    census = [tuple(map(int, line.rsplit(" ", 5)[1:3])) for line in rows]
    assert len(census) == 32
    selected = set(map(int, sys.argv[1:])) or set(range(1, 33))
    assert selected <= set(range(1, 33))
    row = 0
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        for ring, reset, signs, phase_index, phase, _ in finiteness["phase_systems"](geometry, order, mounting):
            row += 1
            if row not in selected:
                continue
            width, base = census[row - 1]
            result = reset.resultant(phase, "tau")
            projection, = (factor for factor, _ in finiteness["factor_checked"](result, ring)
                           if factor.degrees() == (width, width, 0))
            on_s_equals_i = specialize_ruling(projection, 1, 1, width)
            on_t_equals_minus_i = specialize_ruling(projection, 0, -1, width)
            plus_base = gaussian_order(*on_s_equals_i, 1) - base
            minus_base = gaussian_order(*on_t_equals_minus_i, -1) - base
            first_cross = gaussian_order(*on_s_equals_i, -1)
            second_cross = gaussian_order(*on_t_equals_minus_i, 1)
            assert min(plus_base, minus_base) >= 0
            assert min(first_cross, second_cross) >= 0
            print(row, order, mounting, signs, phase_index,
                  "base contacts", (plus_base, minus_base),
                  "crossing contact", first_cross+second_cross,
                  "infinite contacts", (width-max(p.degree() for p in on_s_equals_i),
                                        width-max(p.degree() for p in on_t_equals_minus_i)), flush=True)
            if row == max(selected):
                return


if __name__ == "__main__":
    main()
