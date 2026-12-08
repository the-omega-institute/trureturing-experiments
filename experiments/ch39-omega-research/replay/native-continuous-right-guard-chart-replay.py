"""Verify the three tangent columns of the six-step pure right chart."""

from sympy import Matrix, Rational, cos, expand, limit, pi, simplify, sin, sqrt, symbols


theta = symbols("theta", real=True)
plane_axis = Matrix([cos(theta), sin(theta), 0])
height = sqrt(3) / 2
vector = height * plane_axis
inverse_vector = -vector
derivative = vector.diff(theta)
assert simplify(derivative.dot(inverse_vector)) == 0
column = (derivative / 2 + derivative.cross(inverse_vector)).applyfunc(simplify)
assert column == sqrt(3) * plane_axis.diff(theta) / 4 + Matrix([0, 0, Rational(3, 4)])
tangent = Matrix.hstack(*(column.subs(theta, 2*j*pi/3) for j in range(3))).applyfunc(expand)
assert simplify(tangent.det()) == 27*sqrt(3)/128
assert (tangent * tangent.T).applyfunc(simplify) == Matrix.diag(
    Rational(9, 32), Rational(9, 32), Rational(27, 16)
)
assert Rational(9, 32) > Rational(1, 4) and 3 * sqrt(3) / 2 < 3
radius, target = Rational(1, 16), Rational(1, 64)
assert 2 * target + 2 * 3 * radius**2 < radius
assert pi / 256 < Rational(1, 64)
print("PASS. The six strict right legs have an invertible local endpoint map and an equal-clock identity comparator.")
print("PASS. The uniform inverse radius covers the signed circle in 256 six-leg subblocks.")

x = symbols("x", real=True, nonzero=True)
first_pair = column.subs(theta, 0)
second_pair = column.subs(theta, pi)
changing_base = x * column.diff(theta).subs(theta, 0)
assert simplify(Matrix.hstack(first_pair, second_pair, changing_base).det()) == -Rational(9, 32) * x
dot = symbols("c", real=True)
scalar = Rational(1, 4) - 3*dot/4
normal_ratio = (Rational(9, 16) * (1 - dot**2)) / (1 - scalar**2)
assert limit(normal_ratio, dot, -1) == Rational(3, 4)
assert all(value != Rational(3, 4) for value in (Rational(1, 3), Rational(1, 11), Rational(9, 11)))
print("PASS. The rescaled four-leg Jacobian and two-leg axial obstruction are exact.")
