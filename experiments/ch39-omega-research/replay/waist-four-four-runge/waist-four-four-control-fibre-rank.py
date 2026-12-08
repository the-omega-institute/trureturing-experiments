#!/usr/bin/env python3
"""Certify transport Sylvester rank on the marked Gaussian branches."""

from collections import Counter
from fractions import Fraction
from itertools import chain, product
from pathlib import Path
from runpy import run_path

from flint import fmpz_mat


ROOT = Path(__file__).resolve().parent
GEOMETRY = run_path(str(ROOT / "waist-four-four-equal-first-elimination.py"))
FINITENESS = run_path(str(ROOT / "waist-four-four-global-finiteness.py"))
DIAGONAL = run_path(str(ROOT / "waist-four-four-double-diagonal.py"))
PRECISION = 28
PRIME = 101


def modular_rational(value, modulus):
    return int(value.numerator) * pow(int(value.denominator), -1, modulus) % modulus


def lifted_i(prime, modulus):
    root = next(x for x in range(prime) if (x * x + 1) % prime == 0)
    while (root * root + 1) % modulus:
        root = (root - (root * root + 1) * pow(2 * root, -1, modulus)) % modulus
    return root


def coefficients_at(terms, t, s, degrees, modulus):
    left = [pow(t, i, modulus) for i in range(degrees[0] + 1)]
    right = [pow(s, j, modulus) for j in range(degrees[1] + 1)]
    coefficients = [0] * (degrees[2] + 1)
    for (i, j, k), value in terms:
        coefficients[k] += value * left[i] * right[j]
    return [value % modulus for value in coefficients]


def value_at(coefficients, tau, modulus):
    answer = 0
    for value in reversed(coefficients):
        answer = (answer * tau + value) % modulus
    return answer


def sylvester(reset, phase):
    left, right = len(reset) - 1, len(phase) - 1
    rows = []
    for values, shifts in ((reset, right), (phase, left)):
        for shift in range(shifts):
            rows.append([0] * shift + values + [0] * (shifts - shift - 1))
    return rows


def certified_rank(matrix, prime, precision):
    modulus = prime ** precision
    size = len(matrix)
    row_order = list(range(size))

    def valuation(value):
        if value == 0:
            return precision
        order = 0
        while value % prime == 0:
            value //= prime
            order += 1
        return order

    determinant_order = 0
    for pivot in range(size):
        order, row, column = min((valuation(matrix[r][c]), r, c)
                                 for r in range(pivot, size) for c in range(pivot, size))
        if determinant_order + order >= precision:
            return row_order[:pivot], determinant_order
        determinant_order += order
        matrix[pivot], matrix[row] = matrix[row], matrix[pivot]
        row_order[pivot], row_order[row] = row_order[row], row_order[pivot]
        for values in matrix:
            values[pivot], values[column] = values[column], values[pivot]
        scale = prime ** order
        inverse = pow(matrix[pivot][pivot] // scale, -1, modulus // scale)
        for r in range(pivot + 1, size):
            factor = matrix[r][pivot] // scale * inverse % (modulus // scale)
            for c in range(pivot, size):
                matrix[r][c] = (matrix[r][c] - factor * matrix[pivot][c]) % modulus
            assert matrix[r][pivot] == 0
    return row_order, determinant_order


def evaluate_branch(reset, phase, active_site, prime):
    (axis, sign), (root, opposite_seed, transport_seed) = active_site
    modulus = prime ** (PRECISION + 4)
    solver_modulus = prime ** PRECISION
    i = lifted_i(prime, modulus)

    def gaussian(value):
        return (modular_rational(value.x, modulus) + i * modular_rational(value.y, modulus)) % modulus

    terms = [([(powers, modular_rational(coefficient, modulus))
              for powers, coefficient in poly.to_dict().items()], poly.degrees()) for poly in (reset, phase)]
    shared = (sign * i + prime) % modulus
    opposite = gaussian(root)

    def controls(y):
        displaced = (opposite + prime * prime * y) % modulus
        return (shared, displaced) if axis == 0 else (displaced, shared)

    def residual(y, k):
        t, s = controls(y)
        tau = (i + prime * prime * k) % modulus
        result = []
        for data, shift in zip(terms, (4, 2), strict=True):
            polynomial, degrees = data
            raw = value_at(coefficients_at(polynomial, t, s, degrees, modulus), tau, modulus)
            scale = prime ** shift
            assert raw % scale == 0
            result.append(raw // scale % solver_modulus)
        return result

    y, k = gaussian(opposite_seed) % prime, gaussian(transport_seed) % prime
    start = residual(y, k)
    assert all(value % prime == 0 for value in start)
    y_derivatives = [((new - old) // prime) % prime for new, old in zip(residual(y + prime, k), start)]
    k_derivatives = [((new - old) // prime) % prime for new, old in zip(residual(y, k + prime), start)]
    fy, hy = y_derivatives
    fk, hk = k_derivatives
    inverse = pow((fy * hk - fk * hy) % prime, -1, prime)
    for order in range(1, PRECISION):
        scale = prime ** order
        f, h = residual(y, k)
        assert f % scale == h % scale == 0
        dy = (-hk * (f // scale) + fk * (h // scale)) * inverse % prime
        dk = (hy * (f // scale) - fy * (h // scale)) * inverse % prime
        y += scale * dy
        k += scale * dk
    assert residual(y, k) == [0, 0]
    t, s = controls(y)
    polynomials = [coefficients_at(poly, t, s, degrees, solver_modulus) for poly, degrees in terms]
    matrix = sylvester(*polynomials)
    pivot_rows, order = certified_rank([row.copy() for row in matrix], prime, PRECISION)
    assert len(pivot_rows) == len(matrix) - 1
    rows = [matrix[row] for row in pivot_rows]
    v0 = int(fmpz_mat([row[1:] for row in rows]).det()) % solver_modulus
    v1 = -int(fmpz_mat([row[:1] + row[2:] for row in rows]).det()) % solver_modulus
    scale = prime ** order
    assert v0 % scale == v1 % scale == 0 and (v0 // scale) % prime
    recovered_modulus = solver_modulus // scale
    recovered = (v1 // scale) * pow(v0 // scale, -1, recovered_modulus) % recovered_modulus
    assert recovered == (i + prime * prime * k) % recovered_modulus
    return order


if __name__ == "__main__":
    valuations = Counter()
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        cases = FINITENESS["phase_systems"](GEOMETRY, order, mounting)
        first = next(cases)
        boundary, jets = DIAGONAL["reset_boundary"](first[1].to_dict(), order, mounting)
        for _, reset, signs, index, phase, _ in chain((first,), cases):
            _, active = DIAGONAL["transport_modulus"](phase, boundary, jets)
            assert reset.degrees()[2] == 8 and phase.degrees()[2] == 6
            valuation = evaluate_branch(reset, phase, next(iter(active.items())), PRIME)
            valuations[valuation] += 1
            print(order, mounting, signs, index, PRIME, 1, valuation, flush=True)
    assert valuations == {6: 31, 8: 1}
    print("Certified 32 generic transport fibres of degree one", dict(valuations))
