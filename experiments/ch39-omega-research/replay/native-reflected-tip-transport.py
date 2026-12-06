"""Exact leading geometry for reflected shortest routes at a tip."""

from sympy import Function, Matrix, Rational, acos, diff, eye, integrate, log, series, simplify, sqrt, symbols


def reflected_vertex(start, first_join, second_join, finish):
    normal = (start-first_join).cross(finish-first_join)
    reflection = eye(3) - 2 * normal * normal.T / normal.dot(normal)
    return first_join + reflection * (second_join-first_join)


def polygon_area(vertices):
    return sum((a.cross(b) for a, b in zip(vertices, vertices[1:] + vertices[:1])),
               Matrix.zeros(3, 1)) / 2


def deep_reference_polygon(start, first_join, second_join, finish):
    # The angular motion of each long leg takes place at the smaller depth.
    return [start, Matrix([start[0], first_join[1], first_join[2]]),
            first_join, second_join, Matrix([finish[0], second_join[1], second_join[2]]),
            finish]


def verify_tip_geometry():
    start, first_join, second_join, finish = map(Matrix, (
        (1, 1, 0), (0, 1, 1), (0, -1, 1), (-1, -1, 0)))
    fitted = reflected_vertex(start, first_join, second_join, finish)
    assert fitted == Matrix([Rational(-4, 3), Rational(1, 3), Rational(-1, 3)])

    x, thin = symbols("x thin", positive=True)
    start, first_join, finish = map(Matrix, ((0, x, 0), (x, 0, 0), (0, -x, 0)))
    plus, minus = map(Matrix, ((x, 0, thin / 2), (x, 0, -thin / 2)))
    round_delta = (polygon_area([start, first_join, plus, finish])
                   - polygon_area([start, first_join, minus, finish]))
    deep_delta = (polygon_area(deep_reference_polygon(start, first_join, plus, finish))
                  - polygon_area(deep_reference_polygon(start, first_join, minus, finish)))
    assert round_delta == Matrix([x*thin/2, -x*thin/2, 0])
    assert deep_delta == Matrix([x*thin/2, -x*thin, 0])

    chord_direction = Matrix([0, -1, 0])
    assert 2 * round_delta.dot(chord_direction) == x*thin
    assert 2 * deep_delta.dot(chord_direction) == 2*x*thin
    assert Rational(2, 4**4) == Rational(1, 128)


def verify_clairaut_leading_integral():
    lower, upper, depth = symbols("h D d", positive=True)
    denominator = integrate(depth**-2, (depth, lower, upper))
    numerator = integrate(depth**-1, (depth, lower, upper))
    assert simplify(denominator - (1/lower-1/upper)) == 0
    assert simplify(numerator - log(upper/lower)) == 0
    assert simplify(numerator/denominator - lower*log(upper/lower)/(1-lower/upper)) == 0

    momentum = symbols("J", positive=True)
    radius = Function("F", positive=True)(depth)
    phase_derivative = momentum * diff(radius, depth) / (radius * sqrt(radius**2-momentum**2))
    assert simplify(diff(acos(momentum/radius), depth) - phase_derivative) == 0


def verify_shallow_strip_correction():
    angular_coefficient, fraction = symbols("a u", real=True)
    for depth_sign in (-1, 1):
        corrections = []
        for depth_change in (Rational(-depth_sign, 2), Rational(3*depth_sign, 2)):
            acceleration = angular_coefficient**2/4 + 4*depth_change**2
            profile = acceleration * fraction * (fraction - 1) / 2
            corrections.append(integrate(profile, (fraction, 0, 1)))
        assert simplify(corrections[0] - corrections[1]) == Rational(2, 3)
        axis = Matrix([0, 0, depth_sign]).cross(Matrix([-1, -1, 0]))
        assert axis.dot(Matrix([0, -1, 0])) == depth_sign


def verify_cayley_scale():
    reciprocal_height = symbols("u", positive=True)
    overlap = 1 / sqrt(1 + reciprocal_height**2 / 4)
    assert series((1-overlap)/2, reciprocal_height, 0, 4).removeO() == reciprocal_height**2/16
    assert Rational(1, 4)**5 == Rational(1, 1024)
    assert Rational(2, 3) / 4**5 == Rational(1, 1536)


if __name__ == "__main__":
    verify_tip_geometry()
    verify_clairaut_leading_integral()
    verify_shallow_strip_correction()
    verify_cayley_scale()
    print("Verified the tip reflection, cubic strip coefficients, Clairaut phase, and Cayley scale.")
