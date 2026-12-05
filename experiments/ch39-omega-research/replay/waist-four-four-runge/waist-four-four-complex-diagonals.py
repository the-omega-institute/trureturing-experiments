"""Check the two Gaussian diagonal intersection orders of the four-edge projections."""

from fractions import Fraction
from itertools import product
from math import comb, lcm
from pathlib import Path
from runpy import run_path
import sys

from flint import fmpz_poly


HERE = Path(__file__).resolve().parent
GAUSSIAN = fmpz_poly([1, 0, 1])


def diagonal_coefficients(terms, sign):
    """Return degrees zero, one and two in x after t = sign*tau + x."""
    width = max(t + power for t, _, power in terms) + 1
    shifted = [[0] * width for _ in range(3)]
    for (t, s, power), value in terms.items():
        assert s == 0
        for degree in range(min(2, t) + 1):
            shifted[degree][power + t - degree] += value * comb(t, degree) * sign**(t - degree)
    return tuple(fmpz_poly(row) for row in shifted)


def gaussian_norm(polynomial):
    remainder = polynomial % GAUSSIAN
    return int(remainder[0])**2 + int(remainder[1])**2


def verify_diagonal(terms, sign):
    constant, linear, quadratic = diagonal_coefficients(terms, sign)
    constant_quotient, remainder = divmod(constant, GAUSSIAN)
    assert not remainder and not linear % GAUSSIAN
    leading_norms = gaussian_norm(constant_quotient), gaussian_norm(quadratic)
    assert all(leading_norms)
    return leading_norms


def main():
    construction = run_path(str(HERE / "waist-four-four-equal-first-elimination.py"))
    projections = run_path(str(HERE / "waist-four-four-global-finiteness.py"))
    genus = run_path(str(HERE / "waist-four-four-component-genus.py"))
    mountings = tuple(product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)))
    if len(sys.argv) == 2:
        mountings = (mountings[int(sys.argv[1])],)
    checked = 0
    running_lcm = 2
    for order, mounting in mountings:
        systems = projections["phase_systems"](construction, order, mounting)
        for ring, reset, signs, index, phase, exceptional in systems:
            curve, _ = projections["main_projection"](reset, phase, 1, ring, genus, exceptional)
            terms = genus["integer_primitive"](curve)
            norms = tuple(verify_diagonal(terms, sign) for sign in (1, -1))
            for pair in norms:
                running_lcm = lcm(running_lcm, *pair)
            print(order, mounting, signs, index, norms, flush=True)
            checked += 1
    assert checked == 8 * len(mountings)
    print("Projections", checked, "common exceptional modulus", hex(running_lcm), flush=True)


if __name__ == "__main__":
    main()
