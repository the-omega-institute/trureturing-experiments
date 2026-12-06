"""Replay the two-variable cubic waist construction.

Symbolic checks cover the limiting junction equations. The shooting diagnostic
uses actual geodesics at positive scales; the analytic implicit-function argument
supplies the exact existence theorem.
"""

from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.optimize import root
from sympy import Matrix, cancel, lambdify, simplify, sin, sqrt, symbols


def limiting_system():
    eta, theta, tilt = symbols("eta theta tilt", positive=True)
    metric = Matrix.diag(1, eta**2, eta**2)
    first_outer = Matrix([-1, 1, 0])
    second_outer = Matrix([-1, -1, 0])
    moving_vertex = first_outer / sqrt(2)
    curvature = eta * (1 - eta) / 2
    tilt_response = 1 - eta**2
    first_response = (first_outer.T * metric * moving_vertex)[0]
    second_response = -(second_outer.T * metric * moving_vertex)[0]
    dots = Matrix([
        -curvature + first_response * theta - tilt_response * tilt,
        -curvature + second_response * theta + tilt_response * tilt,
    ])
    jacobian = dots.jacobian([theta, tilt])
    limits = Matrix([(1 - eta) / (sqrt(2) * eta), 1 / (2 * eta * (1 + eta))])
    assert simplify(jacobian.det() - sqrt(2) * eta**2 * (1 - eta**2)) == 0
    assert dots.subs(dict(zip((theta, tilt), limits))).applyfunc(simplify) == Matrix.zeros(2, 1)
    first_right_slope = tilt_response / first_response
    assert simplify(
        second_response * first_right_slope + tilt_response
        - 2 * eta**2 * (1 - eta**2) / (1 + eta**2)
    ) == 0
    endpoint_speed = sqrt(1 + eta**2)
    length_tilt = 2 * sqrt(1 + eta**2 - tilt_response * sin(tilt)**2)
    assert simplify(length_tilt.diff(tilt, 2).subs(tilt, 0) + 2 * tilt_response / endpoint_speed) == 0
    dot_slope, length_slope = sqrt(2) * eta**2, -sqrt(2) * tilt_response / endpoint_speed
    equal_length_jacobian = Matrix([[dot_slope, -tilt_response], [length_slope, 0]])
    assert simplify(equal_length_jacobian.det() - length_slope * tilt_response) == 0
    mean_correction = tilt_response * tilt**2 / (endpoint_speed * length_slope)
    assert simplify(2 * dot_slope * mean_correction + 2 * eta**2 * tilt**2) == 0
    scale, mean, difference = symbols("scale mean difference")

    def identity_trace(cross_defect):
        excess_square = (2 * scale - cross_defect**2) / (4 + cross_defect)**2
        return 4 / (1 + excess_square)

    trace_gap = (identity_trace(sqrt(2) * scale * (mean + difference))
                 - identity_trace(sqrt(2) * scale * (mean - difference)))
    assert simplify(trace_gap.diff(scale, 2).subs(scale, 0) / 2
                    - difference * (2 * mean + sqrt(2) / 2)) == 0
    return lambdify(eta, limits, "numpy"), lambdify(eta, jacobian, "numpy")


def cubic_template(directory, scale):
    branch = run_path(str(directory / "native-tip-induced-gap.py"))
    first, _, endpoint = branch["equations"](branch["classification"]["CUBIC"])
    a, b, radius, t, z = (branch[name] for name in ("a", "b", "R", "t", "z"))
    scaled = Matrix([first / (-2 * radius**2), endpoint / (-radius)])
    scaled = scaled.subs({t: -radius**2 * a, z: radius * b}).applyfunc(cancel)
    equations = lambdify((a, b, radius), scaled, "numpy")
    solution = root(lambda pair: np.ravel(equations(*pair, scale**2)), [0.25, -0.5], tol=1e-11)
    assert np.linalg.norm(solution.fun, ord=np.inf) < 1e-13
    y, z = scale**5 * solution.x[0], scale**3 * solution.x[1]
    scalar = np.sqrt(1 - scale**2 - y**2 - z**2)
    return np.array([
        [scalar, z, scale, y],
        [scalar, scale, y, z],
        [scalar, scale, -y, -z],
        [scalar, z, -scale, -y],
    ])


def fibre_and_mount(vertices, scale, unit):
    q0, q1, q2, q3 = vertices
    outer = unit(q0 - (q0 @ q1) * q1)
    diagonal = unit(q3 - (q3 @ q1) * q1)
    centre = (q2 @ q1) * q1 + (q2 @ diagonal) * diagonal
    radial = q2 - centre
    radius = np.linalg.norm(radial)

    endpoint_basis = np.column_stack([unit(q0 + q3), unit(q0 - q3)])
    complement = np.eye(4) - endpoint_basis @ endpoint_basis.T
    a = unit(complement[:, 1])
    b = unit(complement[:, 3] - a[3] * a)

    def construct(parameters):
        theta, tilt = np.asarray(parameters) * scale**4
        fitted = vertices.copy()
        fitted[2] = centre + np.cos(theta) * radial + np.sin(theta) * radius * outer
        rotation = np.eye(4) + (np.cos(tilt) - 1) * (np.outer(a, a) + np.outer(b, b))
        rotation += np.sin(tilt) * (np.outer(a, b) - np.outer(b, a))
        return fitted @ rotation.T

    return construct


def symmetric_clock_fibre(vertices, scale, unit):
    q0, q1, q2, q3 = vertices
    endpoint_sum = q0 + q3
    endpoint_difference = q0 - q3
    e_plus = unit(endpoint_sum)
    e_minus = unit(endpoint_difference)
    complement = np.eye(4) - np.outer(e_plus, e_plus) - np.outer(e_minus, e_minus)
    a = unit(complement @ (q1 + q2))
    b = unit(complement @ (q2 - q1))
    adjacent = q0 @ q1
    cross = q1 @ q3
    diagonal = unit(q3 - cross * q1)
    circle_radius = np.linalg.norm(q2 - (q2 @ q1) * q1 - (q2 @ diagonal) * diagonal)
    cross_scale = np.linalg.norm(q0 - adjacent * q1) * circle_radius
    middle_square = (q2 - q1) @ (q2 - q1)

    def construct(mean, skew, tilt):
        first_cross = cross + cross_scale * scale**4 * (mean - skew)
        second_cross = cross + cross_scale * scale**4 * (mean + skew)
        p1 = ((adjacent + first_cross) / np.linalg.norm(endpoint_sum) * e_plus
              + (adjacent - first_cross) / np.linalg.norm(endpoint_difference) * e_minus)
        p2 = ((adjacent + second_cross) / np.linalg.norm(endpoint_sum) * e_plus
              + (second_cross - adjacent) / np.linalg.norm(endpoint_difference) * e_minus)
        r1, r2 = np.sqrt(1 - p1 @ p1), np.sqrt(1 - p2 @ p2)
        sine = np.sqrt((middle_square - (p2 - p1) @ (p2 - p1) - (r2 - r1)**2) / (4 * r1 * r2))
        angle = np.arcsin(sine)
        mount = scale**4 * tilt
        return np.array([q0,
                         p1 + r1 * (np.cos(mount + angle) * a - np.sin(mount + angle) * b),
                         p2 + r2 * (np.cos(mount - angle) * a - np.sin(mount - angle) * b),
                         q3])

    return construct


def geodesic_measurements(route, model, height):
    first_len, _, first_at_join, _ = model["section_geodesic"](route[0], route[1], height)
    middle_len, middle_departure, middle_arrival, _ = model["section_geodesic"](route[1], route[2], height)
    final_len, final_departure, _, _ = model["section_geodesic"](route[2], route[3], height)
    pair = [
        model["body_inner_product"](route[1], -first_at_join, middle_departure, height),
        model["body_inner_product"](route[2], -middle_arrival, final_departure, height),
    ]
    return 2 * np.array(pair), np.sqrt(2) * (first_len + middle_len + final_len)


def check_equal_induced_length(vertices, scale, model, height):
    eta = model["ETA"]
    anisotropy = 1 - eta**2
    dot_slope = np.sqrt(2) * eta**2
    length_slope = -np.sqrt(2) * anisotropy / np.sqrt(1 + eta**2)
    construct = symmetric_clock_fibre(vertices, scale, model["unit"])
    initial_mean = eta * (1 - eta) / (2 * dot_slope)

    def double_dot(mean):
        dots, _ = geodesic_measurements(construct(mean[0], 0, 0), model, height)
        return dots[:1] / scale**8

    double = root(double_dot, [initial_mean], jac=lambda _: [[dot_slope]], tol=1e-8)
    mean = double.x[0]
    double_route = construct(mean, 0, 0)
    double_dots, target_length = geodesic_measurements(double_route, model, height)
    assert np.linalg.norm(double_dots, ord=np.inf) < 2e-6 * scale**8
    skew = 0.25
    expected_tilt = np.sqrt(2) * skew / anisotropy

    def equal_length_and_first_right(parameters):
        dots, length = geodesic_measurements(construct(parameters[0], skew, parameters[1]), model, height)
        return np.array([dots[0] / scale**8, (length - target_length) / scale**7])

    jacobian = np.array([[dot_slope, -anisotropy], [length_slope, 0]])
    once = root(equal_length_and_first_right, [mean, expected_tilt], jac=lambda _: jacobian, tol=1e-8)
    assert np.linalg.norm(once.fun, ord=np.inf) < 2e-6
    single_route = construct(once.x[0], skew, once.x[1])
    single_dots, single_length = geodesic_measurements(single_route, model, height)
    assert abs(single_length - target_length) < 2e-14
    assert np.max(np.abs(single_route[[0, 3]] - double_route[[0, 3]])) < 3e-14
    assert np.max(np.abs(np.sum(single_route[:-1] * single_route[1:], axis=1)
                         - np.sum(double_route[:-1] * double_route[1:], axis=1))) < 3e-14
    scaled_second = single_dots[1] / scale**10
    expected_second = -2 * eta**2 * expected_tilt**2
    assert scaled_second < 0
    print(f"  equal induced length at x={scale:.2f}, difference={single_length-target_length:.2e}, "
          f"second affine dot / x^10={scaled_second:.6g}, limit={expected_second:.6g}")


def check_geodesics(limits, jacobian):
    directory = Path(__file__).with_name("intrinsic-thin-matched-geodesics.py").parent
    model = run_path(str(directory / "intrinsic-thin-matched-geodesics.py"))
    eta = model["ETA"]
    seed = limits(eta).ravel()
    jacobian = jacobian(eta)
    height = np.eye(4)[1]
    errors = []

    for scale in (0.14, 0.10, 0.07):
        vertices = cubic_template(directory, scale)
        construct = fibre_and_mount(vertices, scale, model["unit"])

        def dots(controls):
            route = construct(controls)
            result = []
            for join, outer, middle in ((1, 0, 2), (2, 3, 1)):
                first = model["section_geodesic"](route[join], route[outer], height)[1]
                second = model["section_geodesic"](route[join], route[middle], height)[1]
                value = model["body_inner_product"](route[join], first, second, height)
                result.append(2 * value / scale**8)
            return np.array(result)

        double = root(dots, seed, jac=lambda _: jacobian, tol=1e-8)
        assert np.linalg.norm(double.fun, ord=np.inf) < 2e-6
        errors.append(np.linalg.norm(double.x - seed, ord=np.inf))
        for offset in (-0.25, 0.25):
            tilt = double.x[1] + offset
            first_only = root(lambda angle: dots([angle[0], tilt])[:1], [double.x[0]],
                              jac=lambda _: jacobian[:1, :1], tol=1e-8)
            assert np.linalg.norm(first_only.fun, ord=np.inf) < 2e-6
            assert offset * dots([first_only.x[0], tilt])[1] > 0.001
            route = construct(np.array([first_only.x[0], tilt]))
            assert np.max(np.abs(route[[0, 3]] - vertices[[0, 3]])) < 3e-14
            assert np.max(np.abs(np.sum(route[:-1] * route[1:], axis=1)
                                 - np.sum(vertices[:-1] * vertices[1:], axis=1))) < 3e-14
        print(f"x={scale:.2f} scaled controls={double.x} max scaled affine-dot residual="
              f"{np.linalg.norm(double.fun, ord=np.inf):.2e}")
        check_equal_induced_length(vertices, scale, model, height)
    assert errors[2] < errors[1] < errors[0] < 0.3


if __name__ == "__main__":
    check_geodesics(*limiting_system())
