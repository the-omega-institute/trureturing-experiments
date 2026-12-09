#!/usr/bin/env python3
"""Look for large Frobenius cycles and simple ramification in the offset cover."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import fmpz, nmod_poly


def control_coefficients(polynomial, degree, prime):
    terms = polynomial.to_dict()
    return tuple(nmod_poly([terms.get((i, j, 0), 0) for i in range(degree + 1)], prime)
                 for j in range(degree + 1))


def offset_fibre(coefficients, prime, residue, base, derivatives=False):
    degree = len(coefficients) - 1
    t = nmod_poly([0, 1], prime)
    low, high = t + residue, 1 - residue * t
    low_power = [low**j for j in range(degree + 1)]
    high_power = [high**j for j in range(degree + 1)]
    result = nmod_poly([], prime)
    if derivatives:
        for j, coefficient in enumerate(coefficients):
            if j:
                result += j * coefficient * low_power[j - 1] * high_power[degree - j]
            if j < degree:
                result -= (degree - j) * t * coefficient * low_power[j] * high_power[degree - j - 1]
    else:
        for j, coefficient in enumerate(coefficients):
            result += coefficient * low_power[j] * high_power[degree - j]
    quotient, remainder = divmod(result, base)
    assert not remainder
    return quotient


def certificates(projection, degree, multiplicity, prime):
    coeffs = control_coefficients(projection, degree, prime)
    base = nmod_poly([1, 0, 1], prime)**multiplicity
    expected = 2 * (degree - multiplicity)
    large_cycle = None
    simple_branch = None
    for c in range(prime):
        fibre = offset_fibre(coeffs, prime, c, base)
        if fibre.degree() != expected:
            continue
        factors = fibre.factor()[1]
        if large_cycle is None and all(multiplicity == 1 for _, multiplicity in factors):
            pattern = sorted(factor.degree() for factor, _ in factors)
            if any(length > expected / 2 and fmpz(length).is_prime() for length in pattern):
                large_cycle = c, pattern
        if simple_branch is None:
            repeated = [(factor, count) for factor, count in factors if count > 1]
            if len(repeated) == 1 and repeated[0][0].degree() == 1 and repeated[0][1] == 2:
                t = int(repeated[0][0].roots()[0][0])
                derivative = offset_fibre(coeffs, prime, c, base, derivatives=True)
                if derivative(t):
                    simple_branch = c, t, int(derivative(t))
        if large_cycle and simple_branch:
            break
    return large_cycle, simple_branch


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    offset = run_path(str(root / "waist-four-four-offset-residues.py"))
    degree_check = run_path(str(root / "waist-four-four-offset-degree-bound.py"))
    finiteness = run_path(str(root / "waist-four-four-global-finiteness.py"))
    geometry = run_path(str(root / "waist-four-four-equal-first-elimination.py"))
    census = [tuple(map(int, row.rsplit(" ", 5)[1:3]))
              for row in (root / "waist-four-four-offset-degree-exact.log").read_text().splitlines()]
    assert len(census) == 32
    primes = (59, 67, 71, 79, 83, 103, 107, 127, 131, 139, 151, 163)
    rows = 0
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        for _, reset, signs, index, phase, _ in finiteness["phase_systems"](geometry, order, mounting):
            degree, multiplicity = census[rows]
            f, h = [offset["integral_data"](equation) for equation in (reset, phase)]
            cycle_witness, branch_witness = None, None
            for prime in primes:
                projection = degree_check["control_image"](f, h, degree, prime)
                if projection is None:
                    continue
                cycle, simple_branch = certificates(projection, degree, multiplicity, prime)
                if cycle is not None and cycle_witness is None:
                    cycle_witness = (prime, *cycle)
                if simple_branch is not None:
                    branch_witness = (prime, *simple_branch)
                if cycle_witness and branch_witness:
                    break
            rows += 1
            print(rows, order, mounting, signs, index, cycle_witness, branch_witness, flush=True)
    assert rows == 32
