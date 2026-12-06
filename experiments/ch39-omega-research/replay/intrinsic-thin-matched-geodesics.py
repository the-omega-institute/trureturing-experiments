"""Numerically reproduce the matched short-geodesic branch.

The analytic proof establishes existence. This diagnostic shoots actual body
geodesics, integrates their tangent transport and solves the three exact
matching equations with floating-point tolerances.
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root


N1, V, E2, E3 = np.eye(4)
D = 1 / np.sqrt(2)
R0 = D - 0.5
ETA = R0 / D
ANISOTROPY = 1 / ETA**2 - 1
FIRST_SCALE = 0.12


def unit(vector):
    return vector / np.linalg.norm(vector)


def section_geodesic(start, finish, axis, *, transport=False):
    """Shoot in the two-dimensional section fixed by the endpoint reflection."""
    first_height = np.arcsin(start @ axis)
    last_height = np.arcsin(finish @ axis)
    section_start = unit(start - (start @ axis) * axis)
    section_end = unit(finish - (finish @ axis) * axis)
    angular_cosine = section_start @ section_end
    angular_vector = section_end - angular_cosine * section_start
    angular_sine = np.linalg.norm(angular_vector)
    angular_end = np.arctan2(angular_sine, angular_cosine)
    section_direction = angular_vector / angular_sine

    def normal_state(state):
        latitude, azimuth, latitude_rate, azimuth_rate = state
        direction = np.cos(azimuth) * section_start + np.sin(azimuth) * section_direction
        angular_derivative = -np.sin(azimuth) * section_start + np.cos(azimuth) * section_direction
        normal = np.sin(latitude) * axis + np.cos(latitude) * direction
        meridional = np.cos(latitude) * axis - np.sin(latitude) * direction
        normal_rate = latitude_rate * meridional + azimuth_rate * np.cos(latitude) * angular_derivative
        return normal, normal_rate

    def equation(_, state):
        latitude, _, latitude_rate, azimuth_rate = state[:4]
        radius = ETA + np.cos(latitude) - 1
        derivative = -np.sin(latitude)
        result = np.array([
            latitude_rate, azimuth_rate,
            radius * derivative * azimuth_rate**2,
            -2 * derivative / radius * latitude_rate * azimuth_rate,
        ])
        if len(state) == 4:
            return result
        normal, normal_rate = normal_state(state[:4])
        generator = np.outer(normal_rate, normal) - np.outer(normal, normal_rate)
        return np.r_[result, (generator @ state[4:].reshape(4, 4)).ravel()]

    coordinate_difference = np.array([last_height - first_height, angular_end])
    angle_scale = np.linalg.norm(coordinate_difference)

    def integrate(velocity, rotation=False):
        initial = np.r_[first_height, 0, velocity]
        if rotation:
            initial = np.r_[initial, np.eye(4).ravel()]
        result = solve_ivp(equation, [0, 1], initial, method="DOP853",
                           atol=3e-15, rtol=3e-13)
        assert result.success
        return result.y[:, -1]

    def boundary_error(normalized_velocity):
        end = integrate(normalized_velocity * angle_scale)
        return (end[:2] - [last_height, angular_end]) / angle_scale

    shot = root(boundary_error, coordinate_difference / angle_scale, tol=1e-10)
    assert np.linalg.norm(boundary_error(shot.x), ord=np.inf) < 1e-11
    velocity = shot.x * angle_scale
    end = integrate(velocity, transport)
    physical_length = D * np.hypot(velocity[0], (ETA + np.cos(first_height) - 1) * velocity[1])
    departure = normal_state(np.r_[first_height, 0, velocity])[1]
    arrival = normal_state(end[:4])[1]
    matrix = end[4:].reshape(4, 4) if transport else None
    return physical_length, departure, arrival, matrix


def body_inner_product(normal, first, second, axis):
    latitude_sine = normal @ axis
    latitude_cosine = np.sqrt(1 - latitude_sine**2)
    meridian = (axis - latitude_sine * normal) / latitude_cosine
    angular_scale = D - 0.5 / latitude_cosine
    return (angular_scale**2 * (first @ second)
            + (D**2 - angular_scale**2) * (first @ meridian) * (second @ meridian))


def bearing_basis(start, finish):
    chord = unit(finish - (start @ finish) * start)
    azimuth_one = unit(E2 - (E2 @ start) * start - (E2 @ chord) * chord)
    azimuth_two = unit(V - (V @ start) * start - (V @ chord) * chord - (V @ azimuth_one) * azimuth_one)
    return np.column_stack([chord, azimuth_one, azimuth_two])


def skew_vector(rotation):
    return np.array([rotation[2, 1] - rotation[1, 2],
                     rotation[0, 2] - rotation[2, 0],
                     rotation[1, 0] - rotation[0, 1]]) / 2


def leading_seed(first_scale):
    def length_gap(alpha):
        height = first_scale * np.cos(alpha) + np.sin(alpha)
        return (first_scale + np.sqrt(1 + ANISOTROPY * height**2)
                - first_scale * np.sqrt(1 + ANISOTROPY * np.cos(alpha)**2)
                - np.sqrt(1 + ANISOTROPY * np.sin(alpha)**2))

    alpha = brentq(length_gap, 0, 1)
    meridian = np.array([np.cos(alpha), 0, np.sin(alpha)])
    chord = np.array([first_scale, 0, 1])
    horizontal = chord - (chord @ meridian) * meridian
    horizontal_length = np.linalg.norm(horizontal)
    assert horizontal_length > first_scale
    direction = (first_scale / horizontal_length * unit(horizontal)
                 + np.sqrt(1 - (first_scale / horizontal_length)**2)
                 * unit(np.cross(meridian, horizontal)))
    first_axis = np.array([0, 1, 0])
    second_axis = unit(np.array([1, 0, 0]) - chord * first_scale / (chord @ chord))
    return [np.arctan2(direction @ second_axis, direction @ first_axis), first_scale, alpha]


def solve_configuration(scale, first_scale, seed):
    middle_angle = scale**2
    start = np.cos(scale * first_scale) * N1 - np.sin(scale * first_scale) * V
    next_waist = np.cos(middle_angle) * N1 + np.sin(middle_angle) * E2
    finish = np.cos(scale) * next_waist + np.sin(scale) * E3
    basis = bearing_basis(start, finish)
    overlap = start @ finish

    def measurements(parameters, *, report=False):
        theta, pair_scale, alpha = parameters
        meridian = np.cos(alpha) * V + np.sin(alpha) * E3
        angle = scale * pair_scale
        second_cosine = overlap / np.cos(angle)
        chord_component = np.sin(angle) * second_cosine / np.linalg.norm(finish - overlap * start)
        bearing = (chord_component * basis[:, 0]
                   + np.sqrt(1 - chord_component**2)
                   * (np.cos(theta) * basis[:, 1] + np.sin(theta) * basis[:, 2]))
        join = np.cos(angle) * start + np.sin(angle) * bearing
        assert abs(join @ finish - second_cosine) < 5e-15

        def legs(vertices):
            return [section_geodesic(x, y, meridian, transport=True)
                    for x, y in zip(vertices, vertices[1:])]

        pair = legs([start, join, finish])
        triple = legs([start, N1, next_waist, finish])
        closing = section_geodesic(finish, start, meridian, transport=True)[3]

        def closed_skew(route):
            matrix = np.eye(4)
            for _, _, _, leg in route:
                matrix = leg @ matrix
            rotation = basis.T @ closing @ matrix @ basis
            return skew_vector(rotation)

        pair_axis = closed_skew(pair)
        triple_axis = closed_skew(triple)
        rightness = body_inner_product(join, pair[0][2], pair[1][1], meridian)
        for corner, previous, following in zip([N1, next_waist], triple, triple[1:]):
            assert abs(body_inner_product(corner, previous[2], following[1], meridian)) < 2e-13
        length_gap = sum(leg[0] for leg in pair) - sum(leg[0] for leg in triple)
        trace_equation = 4 * (pair_axis @ pair_axis - triple_axis @ triple_axis)
        residual = [rightness / (R0 * scale)**2, trace_equation / scale**4, length_gap / (R0 * scale)]
        if report:
            pair_latitude = np.arcsin(unit(pair_axis)[0])
            triple_latitude = np.arcsin(unit(triple_axis)[0])
            return residual, pair_latitude, triple_latitude
        return residual

    solution = root(measurements, seed, tol=1e-9)
    residual, pair_latitude, triple_latitude = measurements(solution.x, report=True)
    assert max(map(abs, residual)) < 5e-10
    assert abs(triple_latitude) > abs(pair_latitude)
    ratio = abs(np.tan((pair_latitude + triple_latitude) / 2))
    return solution.x, pair_latitude, triple_latitude, ratio


def main():
    seed = leading_seed(FIRST_SCALE)
    expected = 1 / (2 * np.sqrt(1 + FIRST_SCALE**2))
    print("epsilon      |lambda2|        |lambda3|       (R/d)/epsilon")
    for scale in [0.02, 0.01, 0.005, 0.0025]:
        seed, pair_latitude, triple_latitude, ratio = solve_configuration(scale, FIRST_SCALE, seed)
        print(f"{scale:8.4f}   {abs(pair_latitude):13.7g}   {abs(triple_latitude):13.7g}   {ratio / scale:14.9f}")
        assert abs(ratio / scale - expected) < 0.04
    print(f"Expected limit: {expected:.9f}")


if __name__ == "__main__":
    main()
