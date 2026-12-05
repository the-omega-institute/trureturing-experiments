"""Exact waist pairing coefficients for native double-collapse limits."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Rational, expand, eye, simplify, sqrt, symbols


orbit = run_path(str(Path(__file__).with_name("native-short-all-clock-obstruction-replay.py")))
identity = eye(3)
basis = tuple(identity[:, i] for i in range(3))
tetrahedron = orbit["tetrahedron"]
stabilizer = orbit["finite_stabilizer"]
coordinate = basis[0]
face_diagonal = (basis[0] + basis[1]) / sqrt(2)
angular = (3 - 2 * sqrt(2)) / 4
angular_second = (1 - sqrt(2)) / 4
d, x = symbols("d x")


def leading_metric(meridian):
    return angular * identity + (Rational(1, 2) - angular) * meridian * meridian.T


def half_turn(axis):
    return 2 * axis * axis.T - identity


def pairing_coefficients(meridian, previous, middle, following):
    """Coefficients of t^2 and t^4 in the physical tangent pairing."""
    incoming, outgoing = middle - previous, following - middle
    meridian_form = meridian * meridian.T
    second_form = angular_second * identity + (Rational(1, 2) - angular - angular_second) * meridian_form

    def metric_derivative(position, direction, left, right):
        return (angular * (direction.dot(left) * position.dot(right) + position.dot(left) * direction.dot(right))
                + 2 * meridian.dot(position) * meridian.dot(direction) * left.dot(second_form * right))

    def connection(position, direction, test):
        return (metric_derivative(position, direction, direction, test)
                - metric_derivative(position, test, direction, direction) / 2)

    quadratic_metric = angular * middle * middle.T + meridian.dot(middle)**2 * second_form
    second = incoming.dot(leading_metric(meridian) * outgoing)
    fourth = (incoming.dot(quadratic_metric * outgoing)
              + (connection(middle, outgoing, incoming) - connection(middle, incoming, outgoing)) / 2
              + (connection(outgoing, outgoing, incoming) + connection(incoming, incoming, outgoing)) / 6)
    return expand(second), expand(fourth)


def joins(meridian, path, factor):
    return [tuple(expand(term / factor) for term in pairing_coefficients(meridian, *vertices))
            for vertices in zip(path, path[1:], path[2:])]


def check_consecutive():
    for meridian in (coordinate, face_diagonal):
        metric = leading_metric(meridian)
        count = 0
        for v, z in product(tetrahedron, repeat=2):
            if v == z:
                continue
            weak = v.cross(metric * (z - v)).applyfunc(expand)
            assert not weak.is_zero_matrix
            for turn in stabilizer(v):
                assert expand((turn.T * weak).dot(metric * weak)) != 0
                count += 1
        assert count == 24
    print("Excluded all 48 consecutive tetrahedral limits at the two waist types.")


def check_tetrahedra():
    respective_gaps = []
    for meridian in (coordinate, face_diagonal):
        gaps = Counter()
        for axis, v in product(basis, tetrahedron):
            p = half_turn(axis)
            weak = v.cross(p * v)
            if expand(meridian.dot(weak) * meridian.dot(p * v - v)) != 0:
                continue
            for h in stabilizer(v):
                offset = (identity - h + v * v.T).inv() * (weak + x * v.cross(weak))
                seed = v + d * offset
                path = (h * seed, seed, p * h * seed, p * seed)
                rec = joins(meridian, path, d)
                assert all(second.subs(x, 0) == 0 for second, _ in rec)
                slopes = [second.diff(x).subs(x, 0) for second, _ in rec]
                assert all(slope.subs(d, 0) != 0 for slope in slopes)
                coefficients = [fourth.subs(x, 0) for _, fourth in rec]
                assert all(value.subs(d, 0) == 0 for value in coefficients)
                # Difference of first t^2 derivatives of the two azimuthal roots.
                gap = coefficients[0] / slopes[0] - coefficients[1] / slopes[1]
                gaps[simplify(gap.diff(d).subs(d, 0))] += 1
        respective_gaps.append(gaps)
    assert respective_gaps == [Counter({-4: 8}), Counter({-4 + 2 * sqrt(2): 4, -8 - 4 * sqrt(2): 4})]
    print("Checked the nonzero mixed root differences in all 16 separated tetrahedral limits.")


def check_face_diagonal_rectangles():
    for v_index, weak_index in ((2, 0), (0, 2)):
        v, weak = basis[v_index], basis[weak_index]
        other = basis[3 - v_index - weak_index]
        h, p = half_turn(v), half_turn(weak)
        seed = v + d * (weak + x * other)
        path = (h * seed, seed, p * seed, p * h * seed)
        factor = d**2 if v_index == 2 else d
        first, second = joins(face_diagonal, path, factor)
        origin = {d: 0, x: 0}
        assert first[0].subs(x, 0) == second[0].subs(x, 0) == 0
        derivative = Rational(1, 2) - sqrt(2)
        assert first[0].diff(x).subs(origin) == derivative
        if v_index == 2:
            assert second[0].diff(x).subs(origin) == -derivative
            assert all(record[1].subs(origin) == (5 - 3 * sqrt(2)) / 2 for record in (first, second))
        else:
            assert first == second
            assert expand(first[1].subs(x, 0) - d * (5 - 3 * sqrt(2)) / 2) == 0
            ratio_coefficient = simplify(12 - 16 * angular / basis[0].dot(leading_metric(face_diagonal) * basis[0]))
            assert ratio_coefficient == -Rational(20, 17) + 128 * sqrt(2) / 17
    print("Checked both face-diagonal rectangle alternatives and the leading clock coefficient.")


if __name__ == "__main__":
    check_consecutive()
    check_tetrahedra()
    check_face_diagonal_rectangles()
