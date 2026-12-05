"""Check the two possible native comparison legs by exact interval bounds."""

from fractions import Fraction
from itertools import product
from math import isqrt

from sympy import Add, Matrix, Mul, Pow, Rational, expand, eye, linear_eq_to_matrix, simplify, sqrt, symbols


SQRT_6 = sqrt(6)
D = (5 - 2 * SQRT_6) / 6
N = Matrix([1, 1, 1])
G = D * eye(3) + (Rational(1, 2) - D) * N * N.T / 3
Z = (4 + 36 * SQRT_6) / 97
V = Matrix([-1, 1, Z])
H = Matrix([[0, 1, 0], [0, 0, -1], [-1, 0, 0]])
K = Matrix([[0, 0, 1], [-1, 0, 0], [0, -1, 0]])
F = Matrix([[0, 0, -1], [-1, 0, 0], [0, 1, 0]])
U = Matrix([-Z, 1, 1])
END = K * H * V
A, C = H * V - V, END - H * V
P, Q = U - V, END - U
ROOT_SCALE = 2**192


def physical(left, right):
    return simplify(left.dot(G * right))


def angular(left, right):
    return left.dot(right) - sum(left) * sum(right) / 3


def metric_derivative(at, left, right):
    angular_term = (SQRT_6 - 2) * sum(at) * angular(left, right)
    mixed = sum(right) * angular(at, left) + sum(left) * angular(at, right)
    return simplify((angular_term + (SQRT_6 - 1) * mixed) / 9)


def connection(vector, test):
    return metric_derivative(vector, vector, test) - metric_derivative(test, vector, vector) / 2


def length_correction(chord, chord_correction, start, end, length):
    metric_term = metric_derivative((start + end) / 2, chord, chord) / 2
    return (chord.dot(G * chord_correction) + metric_term) / length


def tetrahedral_actions():
    for shift, first, second in product(range(3), (1, -1), (1, -1)):
        signs = (first, second, first * second)
        yield Matrix(3, 3, lambda i, j: signs[i] if j == (i - shift) % 3 else 0)


def multiply(left, right):
    corners = [x * y for x, y in product(left, right)]
    return min(corners), max(corners)


def square_root_floor(value):
    assert value >= 0
    return Fraction(isqrt((value.numerator * ROOT_SCALE**2) // value.denominator), ROOT_SCALE)


def enclose(value):
    if value.is_Rational:
        exact = Fraction(int(value.p), int(value.q))
        return exact, exact
    if value.func == Add:
        bounds = [enclose(term) for term in value.args]
        return sum(lo for lo, _ in bounds), sum(hi for _, hi in bounds)
    if value.func == Mul:
        answer = (Fraction(1), Fraction(1))
        for factor in value.args:
            answer = multiply(answer, enclose(factor))
        return answer
    assert value.func == Pow, value
    base, power = value.args
    lo, hi = enclose(base)
    if power.q == 2:
        lo = square_root_floor(lo)
        hi = square_root_floor(hi) + Fraction(1, ROOT_SCALE)
    else:
        assert power.q == 1, power
    exponent = int(power.p)
    if exponent < 0:
        assert lo * hi > 0
        lo, hi = 1 / hi, 1 / lo
    answer = (Fraction(1), Fraction(1))
    for _ in range(abs(exponent)):
        answer = multiply(answer, (lo, hi))
    return answer


def check():
    assert [rotation for rotation in tetrahedral_actions()
            if (rotation * V - U).applyfunc(simplify).is_zero_matrix] == [F]
    assert [rotation for rotation in tetrahedral_actions()
            if (rotation * U - END).applyfunc(simplify).is_zero_matrix] == [H]
    length_a, length_c = sqrt(physical(A, A)), sqrt(physical(C, C))
    assert physical(P, P) == physical(C, C) and physical(Q, Q) == physical(A, A)

    plane_normal = (G * A).cross(G * C).applyfunc(simplify)
    meridian = -sqrt(Rational(2, 3)) * N
    f = (SQRT_6 - 2) / 4
    curvature_factor = (1 / sqrt(2 * D) - 1) * (-1 / (2 * f))
    projected = physical(plane_normal, meridian) / physical(plane_normal, plane_normal)
    delta = (simplify((physical(A, A) - physical(C, C)) * curvature_factor * projected / 3)
             * plane_normal).applyfunc(simplify)
    middle_length = sqrt(physical(delta, delta))

    eta, height = symbols("eta height")
    seed_correction = Matrix([0, eta, height])
    outer_join = H * seed_correction
    intervals = {"first": (19, 20), "last": (-20, -19)}
    endpoint = K * (outer_join + delta)
    a1, c1 = outer_join - seed_correction, endpoint - outer_join - delta
    for native_leg, (expected_lo, expected_hi) in intervals.items():
        waypoint = F * seed_correction if native_leg == "first" else H.T * endpoint
        p1, q1 = waypoint - seed_correction, endpoint - waypoint

        right = (P.dot(G * q1) + Q.dot(G * p1) + metric_derivative(U, P, Q)
                 + (connection(Q, P) - connection(P, Q)) / 2)
        clock = A.dot(a1) + C.dot(c1) - P.dot(p1) - Q.dot(q1)
        matrix, target = linear_eq_to_matrix([expand(right), expand(clock)], eta, height)
        matrix = matrix.applyfunc(simplify)
        target = target.applyfunc(simplify)
        assert simplify(matrix.det()) != 0
        fixed_seed = dict(zip((eta, height), (matrix.inv() * target).applyfunc(simplify)))

        difference = (length_correction(A, a1, V, H * V, length_a)
                      + length_correction(C, c1, H * V, END, length_c) + middle_length
                      - length_correction(P, p1, V, U, length_c)
                      - length_correction(Q, q1, U, END, length_a))
        lower, upper = enclose(difference.subs(fixed_seed))
        assert Fraction(expected_lo, 100) < lower <= upper < Fraction(expected_hi, 100)
        print(f"Native {native_leg} leg: length coefficient in "
              f"({Fraction(expected_lo, 100)}, {Fraction(expected_hi, 100)})")


if __name__ == "__main__":
    check()
