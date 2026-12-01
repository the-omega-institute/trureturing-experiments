"""Exact finite checks for the stationary Randers volume obstruction."""

import json
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product


BASE = range(2)
AXES = range(4)
FIBRE = (2, 3)
SIGN = (1, 1, -1, 1)
UNIT_DIRECTIONS = ((1, 0), (0, -1), (Q(3, 5), Q(4, 5)), (Q(-5, 13), Q(12, 13)))


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def rotate(vector):
    x, y = vector
    return (-y, x)


def metric_jet(curvature, flux, flux_gradient):
    """Metric derivatives at the origin in coordinates (x, y, t, z)."""
    first = defaultdict(Q)
    second = defaultdict(Q)
    for index, vertical in enumerate(FIBRE):
        # Each potential is (f*x + f_x*x²/2 + f_y*x*y) dy.
        first[0, 1, vertical] = first[0, vertical, 1] = SIGN[vertical] * flux[index]
        derivative_x, derivative_y = flux_gradient[index]
        for i, j, entry in ((0, 0, derivative_x), (0, 1, derivative_y), (1, 0, derivative_y)):
            second[i, j, 1, vertical] = second[i, j, vertical, 1] = SIGN[vertical] * entry

    # The base metric is exp(-K*(x²+y²)/2) times the flat metric.
    for direction, component in product(BASE, repeat=2):
        second[direction, direction, component, component] = -curvature
    second[0, 0, 1, 1] += 2 * (flux[1] ** 2 - flux[0] ** 2)
    return first, second


def coordinate_ricci(first, second):
    """Compute Ricci using the full metric jet, with g(0)=diag(SIGN)."""
    gamma = {}
    derivative = {}
    for upper, j, k in product(AXES, repeat=3):
        lowered = [(first[j, i, k] + first[k, i, j] - first[i, j, k]) / 2 for i in AXES]
        gamma[upper, j, k] = SIGN[upper] * lowered[upper]
        for a in AXES:
            inverse_term = -sum(
                SIGN[i] * first[a, upper, i] * lowered[i] for i in AXES
            )
            second_term = (
                second[a, j, upper, k] + second[a, k, upper, j] - second[a, upper, j, k]
            ) / 2
            derivative[a, upper, j, k] = SIGN[upper] * (inverse_term + second_term)

    return tuple(tuple(
        sum(derivative[i, i, j, k] - derivative[k, i, j, i] for i in AXES)
        + sum(
            gamma[i, i, m] * gamma[m, j, k] - gamma[i, j, m] * gamma[m, i, k]
            for i, m in product(AXES, repeat=2)
        )
        for k in AXES
    ) for j in AXES)


def check_ricci():
    cases = (
        (Q(-4), (Q(0), Q(0)), ((Q(0), Q(0)), (Q(0), Q(0)))),
        (Q(-4), (Q(2), Q(0)), ((Q(1, 10), Q(2, 7)), (Q(0), Q(1, 10)))),
        (Q(3, 4), (Q(-5, 3), Q(7, 4)), ((Q(2, 9), Q(-3, 8)), (Q(-1, 13), Q(3, 5)))),
        (Q(0), (Q(0), Q(1)), ((Q(-2), Q(2)), (Q(1), Q(-2)))),
    )
    checks = 0
    for curvature, flux, gradients in cases:
        a, b = flux
        (ax, ay), (bx, by) = gradients
        ricci = coordinate_ricci(*metric_jet(curvature, flux, gradients))
        horizontal = curvature + (a**2 - b**2) / 2
        expected = (
            (horizontal, 0, -ay / 2, by / 2),
            (0, horizontal, ax / 2, -bx / 2),
            (-ay / 2, ax / 2, a**2 / 2, -a * b / 2),
            (by / 2, -bx / 2, -a * b / 2, b**2 / 2),
        )
        assert ricci == expected, (curvature, flux, gradients, ricci, expected)
        for v, sign in product(UNIT_DIRECTIONS, (1, -1)):
            direction = (sign * v[0], sign * v[1], 1, 0)
            assert sum(SIGN[i] * direction[i] ** 2 for i in AXES) == 0
            contraction = sum(direction[i] * ricci[i][j] * direction[j] for i, j in product(AXES, repeat=2))
            magnetic_curvature = curvature + a**2 - sign * dot(gradients[0], rotate(v))
            assert contraction == magnetic_curvature - b**2 / 2
            checks += 1
    return {"metric_jets": len(cases), "normalized_null_directions": checks}


def check_magnetic_jet():
    """Differentiate the Cartesian trajectory jet before projecting to its moving frame."""
    checks = 0
    for velocity, sign in product(UNIT_DIRECTIONS, (1, -1)):
        normal = rotate(velocity)
        c = sign * Q(5, 4)
        dc = (sign * Q(2, 3), sign * Q(-3, 7))
        along = dot(dc, velocity)
        transverse = dot(dc, normal)

        # r'''(0) = dc(v)*Jv - c²*v. Differentiate each r jet in initial angle.
        w1 = normal
        w2 = tuple(-c * component / 2 for component in velocity)
        w3 = tuple(((transverse - c**2) * n - along * v) / 6 for v, n in zip(velocity, normal))
        v1 = tuple(c * n for n in normal)
        v2 = tuple((along * n - c**2 * v) / 2 for v, n in zip(velocity, normal))
        n1, n2 = rotate(v1), rotate(v2)
        x2 = dot(w1, v1) + dot(w2, velocity)
        x3 = dot(w1, v2) + dot(w2, v1) + dot(w3, velocity)
        y2 = dot(w1, n1) + dot(w2, normal)
        y3 = dot(w1, n2) + dot(w2, n1) + dot(w3, normal)
        assert (dot(w1, velocity), x2, x3) == (0, c / 2, along / 3)
        assert (dot(w1, normal), y2, y3) == (1, 0, -(c**2 - transverse) / 6)
        checks += 1
    return checks


def check_endpoint_parameters():
    # Exact cosine and sine pairs on the flat c=1 orbit, through the first conjugate point.
    phases = ((1, 0), (Q(3, 5), Q(4, 5)), (0, 1), (Q(-3, 5), Q(4, 5)), (-1, 0), (0, -1))
    for cosine, sine in phases:
        velocity = (cosine, sine)
        normal = rotate(velocity)
        endpoint = (sine, 1 - cosine)
        fixed_s_angle = rotate(endpoint)
        tau_speed = 1 - dot(((1 - endpoint[1]) * Q(1, 2), endpoint[0] * Q(1, 2)), velocity)
        # The angular part of the length comes from the exact term -dx/2.
        tau_angle = -Q(1, 2) * fixed_s_angle[0]
        time_shift = -tau_angle / tau_speed
        fixed_tau_angle = tuple(component + time_shift * v for component, v in zip(fixed_s_angle, velocity))
        assert dot(fixed_s_angle, velocity) == 1 - cosine
        assert dot(fixed_s_angle, normal) == sine
        assert tau_speed == Q(1, 2)
        assert time_shift == cosine - 1
        assert fixed_tau_angle == tuple(sine * n for n in normal)
        assert dot(fixed_tau_angle, normal) / tau_speed == 2 * sine

    # At s=pi the fixed-s angular derivative is twice the radial velocity.
    first_conjugate_endpoint = (0, 2)
    assert rotate(first_conjugate_endpoint) == (-2, 0)
    return {"phase_samples": len(phases), "first_conjugate_fixed_s_tangential_coefficient": 2}


def check_two_signs():
    alpha = Q(3, 5)
    length = Q(2, 3)
    for v in UNIT_DIRECTIONS:
        # A is the constant covector alpha*dx along each straight segment.
        distances = tuple(length * (1 - sign * alpha * v[0]) for sign in (1, -1))
        assert sum(distances) == 2 * length
        assert min(distances) <= length
        assert all((1 - alpha) * length <= distance <= (1 + alpha) * length for distance in distances)
        assert min(distances) / (1 - alpha) <= length / (1 - alpha)
    return len(UNIT_DIRECTIONS)


def check_word_balls(radius):
    letters = (1, -1, 2, -2)
    frontier = {()}
    total = 1
    for depth in range(1, radius + 1):
        frontier = {word + (letter,) for word in frontier for letter in letters if not word or word[-1] != -letter}
        assert len(frontier) == 4 * 3 ** (depth - 1)
        total += len(frontier)
        assert total == 2 * 3**depth - 1
    return {"radius": radius, "free_group_ball": total}


if __name__ == "__main__":
    print(json.dumps({
        "coordinate_ricci": check_ricci(),
        "magnetic_trajectory_jets": check_magnetic_jet(),
        "endpoint_parameters": check_endpoint_parameters(),
        "two_sign_lengths": check_two_signs(),
        "word_balls": check_word_balls(6),
    }, indent=2, sort_keys=True))
