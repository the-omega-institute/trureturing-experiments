#!/usr/bin/env python3
"""Read the aggregate exceptional offset contacts from exact Gaussian rulings."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import re
from runpy import run_path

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


def ruling_support_degrees(real, imaginary):
    # A degree greater than two over Q rules out the Gaussian control
    # coordinates of every shared point, base point and ruling crossing.
    norm = real*real + imaginary*imaginary
    factors = [(factor.degree(), multiplicity) for factor, multiplicity in norm.factor()[1]]
    return sorted(factors), sum(degree > 2 for degree, _ in factors)


def verify_census(root, degree_rows, census):
    output = (root / "waist-four-four-offset-exceptional-fibres-full.log").read_text().splitlines()
    contacts = Counter()
    for ruling_row, degree_row, (width, multiplicity) in zip(output, degree_rows, census, strict=True):
        match = re.fullmatch(r"(.*) base contacts \(0, 0\) crossing contact (\d+) infinite contacts \(0, 0\)",
                             ruling_row)
        assert match, ruling_row
        assert degree_row.startswith(match[1] + " ")
        crossing = int(match[2])
        assert crossing == 48-2*multiplicity
        assert width-multiplicity-crossing > 4
        offset_degree = 2*(width-multiplicity)
        contacts[offset_degree, crossing] += 1
    assert contacts == {(68,16): 4, (72,16): 12, (84,32): 4, (88,32): 12}
    print("32 exact ruling rows", sorted(contacts.items()))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("rows", type=int, nargs="*")
    parser.add_argument("--supports", action="store_true", help="factor the norms of the ruling sections")
    parser.add_argument("--verify-log", action="store_true", help="verify the recorded full ruling census")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    rows = (root / "waist-four-four-offset-degree-exact.log").read_text().splitlines()
    census = [tuple(map(int, line.rsplit(" ", 5)[1:3])) for line in rows]
    assert len(census) == 32
    if args.verify_log:
        verify_census(root, rows, census)
        return
    geometry = run_path(str(root / "waist-four-four-equal-first-elimination.py"))
    finiteness = run_path(str(root / "waist-four-four-global-finiteness.py"))
    selected = set(args.rows) or set(range(1, 33))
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
            if args.supports:
                first, first_count = ruling_support_degrees(*on_s_equals_i)
                second, second_count = ruling_support_degrees(*on_t_equals_minus_i)
                print(" ruling norm factors", first, second,
                      "non-Gaussian supports at least", first_count+second_count, flush=True)
            if row == max(selected):
                return


if __name__ == "__main__":
    main()
