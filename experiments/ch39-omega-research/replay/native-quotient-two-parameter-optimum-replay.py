"""Exact restricted optimum for the two-parameter density with both evolving guards.

The first three leading minors are positive at the isolated zero of
det G, so G has rank three and is positive semidefinite. The zero
coupling derivative of det G makes the kernel expectation of the
coupling coefficient zero. Evaluation on the strictly positive test
point with smaller score parameter makes the kernel expectation of the
score coefficient strictly negative. Thus positive semidefiniteness
excludes every larger score parameter in this affine family. The XX
and YZ labels have calibrated score |m|, so for m >= 0 this also bounds
the actual minimum six-phase score. The replay checks attainment on
all 48 projective classes and the exact jointly admitted letters.
"""

from fractions import Fraction
from itertools import product

import sympy as sp


score, coupling, radical = sp.symbols('m b k', real=True)
parameters = (score, coupling)
variables = (*parameters, radical)
center = tuple(map(Fraction, ('0.205942949254405', '0.365951020051047')))
radius = Fraction(1, 10**11)
sqrt3_box = tuple(map(Fraction, ('1.732050807568877', '1.732050807568878')))
assert sqrt3_box[0] ** 2 < 3 < sqrt3_box[1] ** 2
box = tuple((x - radius, x + radius) for x in center) + (sqrt3_box,)


def multiply_intervals(left, right):
    products = [a * b for a, b in product(left, right)]
    return min(products), max(products)


def interval(expression):
    lower = upper = Fraction(0)
    for exponents, coefficient in sp.Poly(expression, *variables).terms():
        term = (Fraction(coefficient),) * 2
        for bounds, exponent in zip(box, exponents):
            for _ in range(exponent):
                term = multiply_intervals(term, bounds)
        lower += term[0]
        upper += term[1]
    return lower, upper


def reduce_radical(expression):
    return sp.rem(sp.expand(expression), radical**2 - 3, radical).expand()


left_scale = 2 * score * radical / 3
rate = 1 - 2 * score - coupling
cross = 3 * score - coupling
left_bloch = sp.Matrix([-left_scale, left_scale, left_scale])
right_bloch = sp.Matrix([-left_scale, 3 * left_scale, left_scale])
correlation = sp.Matrix([
    [score, -coupling, cross],
    [cross, coupling, score],
    [-rate, 1 - 2 * coupling, rate],
])
pauli = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1)]
identity = sp.eye(2)
matrix = sp.eye(4)
for i, left_pauli in enumerate(pauli):
    matrix += left_bloch[i] * sp.kronecker_product(left_pauli, identity)
    matrix += right_bloch[i] * sp.kronecker_product(identity, left_pauli.conjugate())
    for j, right_pauli in enumerate(pauli):
        matrix += correlation[i, j] * sp.kronecker_product(left_pauli, right_pauli.conjugate())

determinant = reduce_radical(matrix.det(method='domain-ge'))
assert not determinant.has(radical)
conditions = sp.Matrix([determinant, sp.diff(determinant, coupling)])
jacobian = conditions.jacobian(parameters)
center_substitution = dict(zip(parameters, map(sp.Rational, center)))
inverse = jacobian.subs(center_substitution).inv()
displacement = max(abs(Fraction(x)) for x in inverse * conditions.subs(center_substitution))
derivative = sp.eye(len(parameters)) - inverse * jacobian
lipschitz = max(sum(max(map(abs, interval(x))) for x in derivative.row(i)) for i in range(len(parameters)))
assert lipschitz < Fraction(1, 10**6)
assert displacement < Fraction(1, 10**14)
assert displacement + lipschitz * radius < radius
for size in range(1, 4):
    assert interval(reduce_radical(matrix[:size, :size].det(method='domain-ge')))[0] > 0
strict_reference = matrix.subs({score: sp.Rational(205, 1000), coupling: sp.Rational(366, 1000)})
assert all(interval(reduce_radical(strict_reference[:k, :k].det(method="domain-ge")))[0] > 0
           for k in range(1, 5))


def overlap(left, right):
    # The quaternion coordinates are doubled integers.
    lv, rv = sp.Matrix(left[1:]), sp.Matrix(right[1:])
    real = (left[0] * right[0] + lv.dot(correlation * rv)) / 4
    imaginary = (left[0] * rv.dot(right_bloch) - right[0] * lv.dot(left_bloch)) / 4
    return real, imaginary


coordinate_units = [tuple(2 * int(i == j) for i in range(4)) for j in range(4)]
half_units = [(1, *signs) for signs in product((-1, 1), repeat=3)]
half_pairs = [(left, right) for left, right in product(half_units, repeat=2)
              if sp.prod(left[1:]) != sp.prod(right[1:])]
endpoints = list(product(coordinate_units, repeat=2)) + half_pairs
assert len(endpoints) == 48
for left, right in endpoints:
    real, imaginary = overlap(left, right)
    alternatives = [real, -real] + [(p * real + q * radical * imaginary) / 2
                                   for p, q in product((-1, 1), repeat=2)]
    assert any(interval(reduce_radical(candidate - score))[0] >= 0 for candidate in alternatives)

letters = []
for left, right in half_pairs:
    if sum(a * b for a, b in zip(left[1:], right[1:])) != 1:
        continue
    real, imaginary = overlap(left, right)
    residuals = [sp.expand(real - sp.Rational(1, 2)), sp.expand(imaginary)]
    if residuals == [0, 0]:
        letters.append((left, right))
    else:
        assert any(lo > 0 or hi < 0 for lo, hi in map(interval, residuals))
assert sorted(sp.prod(p for p, s in zip((2, 3, 5, 7, 11, 13), left[1:] + right[1:]) if s == 1)
              for left, right in letters) == [2, 130, 165, 182, 231, 15015]


def compose(left, right):
    w, x, y, z = left
    a, b, c, d = right
    result = (w*a-x*b-y*c-z*d, w*b+x*a+y*d-z*c,
              w*c-x*d+y*a+z*b, w*d+x*c-y*b+z*a)
    assert all(value % 2 == 0 for value in result)
    return tuple(value // 2 for value in result)


def projective(unit):
    return min(unit, tuple(-x for x in unit))


unit = projective((2, 0, 0, 0))
layer = {(unit, unit)}
counts = []
for _ in range(3):
    layer = {(projective(compose(left, l)), projective(compose(right, r)))
             for (left, right), (l, r) in product(layer, letters)}
    counts.append(len(layer))
assert counts == [6, 25, 48]
print('PASS: the selected two-parameter family attains its optimal score at the isolated rank-three density.')
print('Score lies between', center[0] - radius, 'and', center[0] + radius)
print('The six common addresses reach all 48 projective classes at depth three.')
