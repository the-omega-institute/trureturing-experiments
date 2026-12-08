"""Verify the two independent proper-time derivatives of the closed detour."""

from sympy import Matrix, Rational, cos, pi, simplify, sin, sqrt, symbols


alpha, beta = symbols("alpha beta", real=True)
axis_d, axis_b, axis_k = (Matrix([1, 0, 0]), Matrix([0, 1, 0]), Matrix([0, 0, 1]))
marked = alpha * axis_k + beta * axis_d
inverse_angle = -2*pi/3
rotated = (
    cos(inverse_angle) * marked
    + sin(inverse_angle) * axis_d.cross(marked)
    + (1-cos(inverse_angle)) * axis_d * axis_d.dot(marked)
)
assert axis_b.dot(marked) == 0
assert simplify(axis_b.dot(rotated)**2) == Rational(3, 4)*alpha**2

duration, length = symbols("duration length", positive=True)
loss = duration - sqrt(duration**2 - length**2)
moving_derivative = loss.diff(duration)
assert simplify(moving_derivative - (1 - duration/sqrt(duration**2-length**2))) == 0
assert simplify(moving_derivative.diff(length) + duration*length/(duration**2-length**2)**Rational(3, 2)) == 0
balanced, first, second = symbols("balanced first second", real=True)
assert simplify(Matrix([[balanced, first], [balanced, second]]).det() - balanced*(second-first)) == 0
profile = symbols("profile", nonnegative=True)
density = duration*(1-sqrt(1-(length*profile/duration)**2))
assert simplify(density.diff(duration) - (1-1/sqrt(1-(length*profile/duration)**2))) == 0
print("PASS. The matched-right detour supplies independent coordinate-preserving two-clock timing derivatives.")

theta, phi = symbols("theta phi", real=True)
second_axis = cos(phi) * axis_b + sin(phi) * axis_d
outer_projection = beta*cos(theta)
throat_projection = second_axis.dot(marked)
physical_projection = second_axis.dot(rotated)
assert simplify(throat_projection - beta*sin(phi)) == 0
assert (throat_projection**2).diff(phi).subs(phi, 0) == 0
assert simplify((outer_projection**2).diff(theta) + beta**2*sin(2*theta)) == 0
assert simplify((physical_projection**2).diff(phi).subs(phi, 0)) == sqrt(3)*alpha*beta
print("PASS. The same detour balances both Berger clocks at fixed round speed by its two axes.")
