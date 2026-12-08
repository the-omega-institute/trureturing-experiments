"""Exact checks for signed chord, program, and finite conditional calibration."""

from fractions import Fraction as F
from itertools import product

import sympy as sp


def quaternion_product(q, p):
    w, x, y, z = q
    a, b, c, d = p
    return (w*a-x*b-y*c-z*d, w*b+x*a+y*d-z*c,
            w*c-x*d+y*a+z*b, w*d+x*c-y*b+z*a)


def conjugate(q):
    return (q[0], *(-x for x in q[1:]))


def multiply_all(sequence):
    value = (1, 0, 0, 0)
    for q in sequence:
        value = quaternion_product(value, q)
    return value


def spin(q):
    w, x, y, z = q
    return sp.Matrix([[w+sp.I*x, y+sp.I*z], [-y+sp.I*z, w-sp.I*x]])


identity, i_axis, j_axis, k_axis = (
    tuple(int(i == j) for i in range(4)) for j in range(4)
)
r = (F(12, 13), F(3, 13), F(4, 13), 0)
turns = [(F(3, 5), F(4, 5), 0, 0), (F(5, 13), -F(12, 13), 0, 0), identity]
observed = multiply_all(quaternion_product(r, s) for s in reversed(turns))
comparator = multiply_all(reversed(turns))
relative = quaternion_product(observed, conjugate(comparator))
suffix = identity
rotations = []
for s in reversed(turns):
    rotations.append(multiply_all((suffix, r, conjugate(suffix))))
    suffix = quaternion_product(suffix, s)
assert relative == multiply_all(rotations)
assert all(q[1] == r[1] for q in rotations)
assert sp.expand((spin(i_axis).H * spin(relative)).trace() / 2) == sp.Rational(relative[1])

# A residue moving the directed chord can cancel two nontrivial echoes.
s = k_axis  # Its conjugation reverses an axis in the i,j plane.
assert multiply_all((r, s, r, conjugate(s))) == identity

u = (F(1, 2),) * 4
assert [multiply_all((u, q, conjugate(u))) for q in (i_axis, j_axis, k_axis)] == [j_axis, k_axis, i_axis]
z = sp.Symbol('z')
phase_program = sp.Matrix([1, z, 0]) / sp.sqrt(2)
program_cycle = sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
assert (phase_program.H * program_cycle * phase_program)[0] == z / 2

# Enumerate the conditional reference experiment exactly at a rational interior
# amplitude. It checks the capped mean and the same squared-moment majorant.
c, h = F(2, 5), F(3, 5)
cap = 6
first, second = F(0), F(0)
for outcomes in product((-1, 1), repeat=cap):
    probability, prefix, calibration = F(1), F(1), c
    for outcome in outcomes:
        probability *= (1+outcome*h)/2
        prefix *= 1-c*outcome
        calibration += c*prefix
    first += probability*calibration
    second += probability*calibration**2
assert h*first == 1-(1-c*h)**(cap+1)
assert second <= 4/c**2
print('PASS. Shared quaternion residues, signed chord, staged prime phase, and capped calibration.')
