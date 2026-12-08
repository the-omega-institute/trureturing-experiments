"""Classify registered first letters with a freely controlled purification."""

from fractions import Fraction
from itertools import product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path

import sympy as sp
from sympy.polys.matrices import DomainMatrix


proof = run_path(str(Path(__file__).with_name('native-quotient-two-parameter-optimum-replay.py')))
exact_density = proof['matrix'] / 4
interval = proof['interval']
reduce_radical = proof['reduce_radical']
axes = proof['pauli']
center = dict(zip(proof['parameters'], map(sp.Rational, proof['center'])))
center[proof['radical']] = sp.Rational(sum(proof['sqrt3_box']) / 2)
center_density = exact_density.subs(center).applyfunc(sp.expand)
for entry in exact_density - center_density:
    for quadrature in entry.as_real_imag():
        assert max(map(abs, interval(reduce_radical(quadrature)))) < Fraction(1, 10**9)

# For a 4 by 4 matrix the component bounds give trace norm below 12e-9.
# Regularization adds at most 8e-8 in trace norm compared with exact density.
# Powers–Størmer and the Hilbert–Schmidt product inequality give a trace
# overlap change of at most 2 sqrt(1e-7), strictly below 1/1000.
regularization = sp.Rational(1, 10**8)
reference = ((center_density + regularization * sp.eye(4)) / (1 + 4 * regularization)).applyfunc(sp.expand)
assert reference.trace() == 1 and reference == reference.H
assert all(reference[:k, :k].det() > 0 for k in range(1, 5))
assert Fraction(12, 10**9) + Fraction(8, 10**8) < Fraction(1, 10**7)
assert Fraction(4, 10**7) < Fraction(1, 1000)**2

eigenvalue_centers = {
    (2, 165, 182, 15015): (2514, 21512, 271626),
    (3, 10010): (678, 49789, 132676),
    (5, 11, 2730, 6006): (339, 24670, 220362),
    (7, 42, 715, 4290): (483, 54390, 315436),
    (13, 2310): (774, 35368, 72342),
    (66, 455): (2339, 33045, 183900),
    (70, 429): (607, 84583, 173873),
    (130, 231): (3271, 9962, 304869),
    (154, 195): (5852, 11129, 165198),
}
centers = {address: values for group, values in eigenvalue_centers.items() for address in group}


def spin(signs):
    return (sp.eye(2) - sp.I * sum(
        (coefficient * axis for coefficient, axis in zip(signs, axes)), sp.zeros(2)
    )) / 2


def sqrt_bounds(rational):
    assert rational >= 0
    scale = 10**8
    scaled = rational * scale**2
    lower = isqrt(int(scaled))
    return sp.Rational(lower, scale), sp.Rational(lower + 1, scale)


trigrams = list(product((-1, 1), repeat=3))
primes = (2, 3, 5, 7, 11, 13)
admitted, excluded = [], []
for left, right in product(trigrams, repeat=2):
    if sum(a != b for a, b in zip(left, right)) != 1:
        continue
    address = prod(p for p, sign in zip(primes, left + right) if sign == 1)
    gate = sp.kronecker_product(spin(left), spin(right).conjugate())
    if address == 2:
        commutator_entry = (
            exact_density * (gate * exact_density * gate.H - gate.H * exact_density * gate)
            * exact_density
        )[0, 0]
        real_entry, imaginary_entry = reduce_radical(commutator_entry).as_real_imag()
        assert imaginary_entry == 0
        assert interval(real_entry)[0] > Fraction(67, 10_000)
    # This product is similar to (sqrt(reference) gate sqrt(reference))
    # times its adjoint, and has real nonnegative eigenvalues.
    product_matrix = (reference * gate * reference * gate.H).applyfunc(sp.expand)
    coefficients = DomainMatrix.from_Matrix(product_matrix).convert_to(sp.QQ_I).charpoly()
    assert all(coefficient.y == 0 for coefficient in coefficients)
    polynomial = sp.Poly.from_list([sp.QQ_I.to_sympy(c) for c in coefficients], sp.Symbol('t'))
    bounds = [(sp.Rational(k - 2, 10**6), sp.Rational(k + 2, 10**6)) for k in centers[address]]
    assert all(polynomial.eval(a) * polynomial.eval(b) < 0 for a, b in bounds)
    assert all(bounds[j][1] < bounds[j+1][0] for j in range(2))
    last_upper = product_matrix.trace().expand() - sum(a for a, _ in bounds)
    inner_lower = sum(sqrt_bounds(a)[0] for a, _ in bounds)
    inner_upper = sum(sqrt_bounds(b)[1] for _, b in bounds) + sqrt_bounds(last_upper)[1]
    if inner_lower - sp.Rational(1, 1000) > sp.Rational(1, 2):
        admitted.append(address)
    else:
        assert inner_upper + sp.Rational(1, 1000) < sp.Rational(1, 2)
        excluded.append(address)

assert sorted(excluded) == [13, 2310] and len(admitted) == 22
print('PASS. Joint purification control admits 22 first letters and excludes addresses 13 and 2310.')
print('The purification overlap matrix for address 2 is nonnormal on the rank-three support.')
