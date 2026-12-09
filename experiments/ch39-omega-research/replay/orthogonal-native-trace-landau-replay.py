"""Check native tangent traces and the translated-offset phase factors."""

from itertools import product

import sympy as sp


def cross_matrix(v):
    x, y, z = v
    return sp.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def native_rotation(s):
    return (s * s.T - sp.eye(3) + cross_matrix(s)) / 2


def trace_readout(s, rotation):
    return sp.expand(sp.trace(native_rotation(s) * rotation) / 3)


a, x, y, z = sp.symbols("a x y z", real=True)
p = sp.Matrix([x, y, z])
rotation = (a**2 - p.dot(p)) * sp.eye(3) + 2 * p * p.T + 2 * a * cross_matrix(p)
q = sp.Matrix([sp.Rational(2, 7), -sp.Rational(3, 7), sp.Rational(6, 7)])
m = max(abs(component) for component in q)
signed_mean = 0
probability_mass = 0
for signs in product((-1, 1), repeat=3):
    s = sp.Matrix(signs)
    rotation_s = native_rotation(s)
    assert rotation_s.T * rotation_s == sp.eye(3) and rotation_s.det() == 1
    difference = trace_readout(s, rotation) - trace_readout(-s, rotation)
    assert sp.expand(difference + 4 * a * s.dot(p) / 3) == 0
    probability = sp.prod((1 + sign * component / m) / 2 for sign, component in zip(s, q))
    probability_mass += probability
    signed_mean += probability * (trace_readout(-s, rotation) - trace_readout(s, rotation)) / 2
assert probability_mass == 1
assert sp.expand(signed_mean - 2 * a * p.dot(q) / (3 * m)) == 0

angle = sp.Symbol("angle", real=True)
for r in range(1, 11):
    if r % 2:
        positive_half = sp.integrate(sp.cos(r * angle), (angle, -sp.pi / 2, sp.pi / 2))
        measured = positive_half / sp.pi
        expected = 2 * sp.sin(sp.pi * r / 2) / (sp.pi * r)
    else:
        delta = sp.pi / (2 * r)
        negative_intervals = [
            (sp.pi / 2 - delta, sp.pi / 2 + delta),
            (3 * sp.pi / 2 - delta, 3 * sp.pi / 2 + delta),
        ]
        measured = -sum(sp.integrate(sp.cos(r * angle), (angle, lo, hi))
                        for lo, hi in negative_intervals) / sp.pi
        expected = -4 * sp.cos(sp.pi * r / 2) / (sp.pi * r)
    assert sp.simplify(measured - expected) == 0 and expected != 0

theta = sp.Symbol("theta", real=True)
positive_start = -sp.pi / 2 - theta
positive_end = sp.pi / 2 - theta
ordinary_means = {}
for r in (1, 3, 5, 7, 9):
    # The sign is +1 on the translated positive semicircle. Expand the
    # ordinary offset density into its three exponential terms.
    measured = 0
    for harmonic, weight in ((r, 1), (r - 1, sp.S.Half), (r + 1, sp.S.Half)):
        if harmonic == 0:
            mean = (positive_end - positive_start) / sp.pi - 1
        else:
            antiderivative = sp.exp(-sp.I * harmonic * angle) / (-sp.I * harmonic)
            mean = (antiderivative.subs(angle, positive_end)
                    - antiderivative.subs(angle, positive_start)) / sp.pi
        measured += weight * mean
    expected = 2 * sp.sin(sp.pi * r / 2) / (sp.pi * r) * sp.exp(sp.I * r * theta)
    assert sp.simplify(measured - expected) == 0
    ordinary_means[r] = measured
for r in (2, 4, 6, 8, 10):
    gain = 4 * sp.sin(sp.pi * (r - 1) / 2) / (sp.pi**2 * (r - 1))
    product_mean = ordinary_means[1] * ordinary_means[r - 1]
    assert sp.simplify(product_mean - gain * sp.exp(sp.I * r * theta)) == 0

folded_cosine = sp.integrate(sp.cos(angle), (angle, 0, sp.pi / 2))
folded_cosine -= sp.integrate(sp.cos(angle), (angle, sp.pi / 2, sp.pi))
assert folded_cosine / sp.pi == 2 / sp.pi

program = sp.Matrix([1, sp.exp(sp.I * theta), 0]) / sp.sqrt(2)
cycle = sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
output = cycle * program
pauli_x = sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]])
pauli_y = sp.Matrix([[0, 0, sp.I], [0, 0, 0], [-sp.I, 0, 0]])
for observable, expected in ((pauli_x, sp.cos(theta)), (pauli_y, sp.sin(theta))):
    measured = sp.expand_complex((output.H * observable * output)[0])
    assert sp.simplify(measured - expected) == 0

print("PASS. All native terminal signs, oriented trace, phase quadratures, and both offset constructions.")
