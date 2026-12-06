"""Shoot the two equal-length routes and replay their full induced returns."""

from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.optimize import root


def spin_measurements(route, model, height):
    closing_normal = route[0]
    end_normal = route[-1]
    departure = model["unit"](end_normal - (end_normal @ closing_normal) * closing_normal)
    transport = np.eye(4)
    for start, finish in zip(route, np.roll(route, -1, axis=0)):
        leg = model["section_geodesic"](start, finish, height, transport=True)[3]
        transport = leg @ transport
    first = model["unit"](height - (height @ closing_normal) * closing_normal
                         - (height @ departure) * departure)
    vertical = np.eye(4)[3]
    second = model["unit"](vertical - (vertical @ closing_normal) * closing_normal
                          - (vertical @ departure) * departure - (vertical @ first) * first)
    frame = np.column_stack([first, second, departure])
    tangent_return = frame.T @ transport @ frame
    scalar = np.sqrt(1 + np.trace(tangent_return)) / 2
    vector = model["skew_vector"](tangent_return) / (2 * scalar)
    return scalar, vector[2], scalar * np.linalg.norm(vector[:2])


def match_length_and_first_join(scale, controls, model, height, eta, skew):
    dot_slope = np.sqrt(2) * eta**2
    anisotropy = 1 - eta**2
    length_slope = -np.sqrt(2) * anisotropy / np.sqrt(1 + eta**2)

    def double_dot(mean):
        dots, _ = model["geodesic_measurements"](controls(mean[0], 0, 0), model, height)
        return dots[:1] / scale**8

    mean = root(double_dot, [(1 - eta) / (2 * np.sqrt(2) * eta)],
                jac=lambda _: [[dot_slope]], tol=1e-8).x[0]
    twice = controls(mean, 0, 0)
    double_dots, target_length = model["geodesic_measurements"](twice, model, height)
    assert np.linalg.norm(double_dots, ord=np.inf) < 2e-6 * scale**8

    def length_and_dot(parameters):
        dots, length = model["geodesic_measurements"](
            controls(parameters[0], skew, parameters[1]), model, height
        )
        return np.array([dots[0] / scale**8, (length - target_length) / scale**7])

    limit_tilt = np.sqrt(2) * skew / anisotropy
    jacobian = np.array([[dot_slope, -anisotropy], [length_slope, 0]])
    solution = root(length_and_dot, [mean, limit_tilt], jac=lambda _: jacobian, tol=1e-8)
    assert np.linalg.norm(solution.fun, ord=np.inf) < 2e-6
    once = controls(solution.x[0], skew, solution.x[1])
    once_dots, _ = model["geodesic_measurements"](once, model, height)
    assert once_dots[1] < 0
    return once, twice, limit_tilt


def verify_induced_returns():
    directory = Path(__file__).parent
    geometry = run_path(str(directory / "intrinsic-thin-matched-geodesics.py"))
    fibre = run_path(str(directory / "cubic-clock-fibre-intrinsic-joins.py"))
    model = geometry | fibre
    height = np.eye(4)[1]
    previous_transverse_error = 1
    previous_axial_error = 1
    skew = 0.25
    for scale in (0.19, 0.15, 0.12):
        vertices = model["cubic_template"](directory, scale)
        controls = model["symmetric_clock_fibre"](vertices, scale, model["unit"])
        eta = model["ETA"]
        once, twice, limit_tilt = match_length_and_first_join(scale, controls, model, height, eta, skew)
        difference = (np.array(spin_measurements(once, model, height))
                      - np.array(spin_measurements(twice, model, height)))
        scalar, axial, transverse = difference / [scale**12, scale**12, scale**10]
        expected = limit_tilt**2 / 2
        expected_axial = -skew**2 / 4 + (1 - eta) * limit_tilt / 12
        transverse_error = abs(transverse - expected)
        axial_error = abs(axial - expected_axial)
        assert scalar < 0 and abs(scalar + expected / 2) < 0.01
        assert transverse_error < previous_transverse_error and axial_error < previous_axial_error
        previous_transverse_error = transverse_error
        previous_axial_error = axial_error
        print(f"x={scale:.2f} scalar/x^12={scalar:.6f} axial/x^12={axial:.6f} "
              f"axial limit={expected_axial:.6f} weighted transverse/x^10={transverse:.6f} "
              f"transverse limit={expected:.6f}")


if __name__ == "__main__":
    verify_induced_returns()
