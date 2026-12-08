"""Exact certificate for the three-parameter Bell density family, m >= 0.

The fixed-point check uses only rational boxes. At the root, the first
three leading minors and zero determinant imply positive semidefiniteness
and rank three by the Schur complement. The zero determinant derivatives
in b and d make the kernel project orthogonal to those two matrix
derivatives. The kernel expectation of the affine derivative in m is
strictly negative, as witnessed by G(0, 0, 1/2) > 0. This separates every
larger m from the positive semidefinite cone in the same affine family.
One real Pauli expectation is always -m, so the score is at most m.
"""

from fractions import Fraction
from itertools import product

import sympy as sp


score, coupling, rate, radical = sp.symbols('m b d k', real=True)
parameters = (score, coupling, rate)
variables = (*parameters, radical)
center = tuple(map(Fraction, ('0.179717834162', '0.206352442527', '0.330297123611')))
radius = Fraction(1, 10**9)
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
left_bloch = sp.Matrix([left_scale, -left_scale, -left_scale])
right_bloch = sp.Matrix([-left_scale] * 3)
correlation = sp.Matrix([
    [-score, -coupling, score + rate - 1],
    [4 * score, coupling, -rate],
    [score, -2 * score, score],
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
conditions = sp.Matrix([determinant, sp.diff(determinant, coupling), sp.diff(determinant, rate)])
jacobian = conditions.jacobian(parameters)
center_substitution = dict(zip(parameters, map(sp.Rational, center)))
inverse = jacobian.subs(center_substitution).inv()
displacement = max(abs(Fraction(x)) for x in inverse * conditions.subs(center_substitution))
derivative = sp.eye(3) - inverse * jacobian
lipschitz = max(sum(max(map(abs, interval(x))) for x in derivative.row(i)) for i in range(3))
assert lipschitz < Fraction(1, 10**6)
assert displacement < Fraction(13, 10**14)
assert displacement + lipschitz * radius < radius
for size in range(1, 4):
    assert interval(reduce_radical(matrix[:size, :size].det(method='domain-ge')))[0] > 0
strict_reference = matrix.subs({score: 0, coupling: 0, rate: sp.Rational(1, 2)})
assert all(strict_reference[:k, :k].det() > 0 for k in range(1, 5))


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
              for left, right in letters) == [13, 42, 66, 455, 715, 2310]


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
print('PASS: the three-parameter optimum is the unique root in the certified rational box.')
print('Score lies between', center[0] - radius, 'and', center[0] + radius)
print('The six common addresses reach all 48 projective classes at depth three.')
