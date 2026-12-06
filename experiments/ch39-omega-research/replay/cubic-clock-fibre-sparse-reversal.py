"""Certify sparse gate selections and replay reversal-symmetric endpoint registration."""

from fractions import Fraction
from math import sqrt
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, arb, ctx


def verify_selected_zero_addresses(hamilton):
    doubled_axes = {13: 1, 22: 0, 142: 2}
    paired_corners = {5, 12, 18, 19}
    forward_corners = {-1: {5, 19, 20, 59}, 1: {12, 18, 79, 118}}
    requested = set(doubled_axes) | paired_corners | set.union(*forward_corners.values())
    ctx.prec = 160
    logs = [arb(prime).log() for prime in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)]
    corner_signs = {}
    for index, zero in enumerate(acb.zeta_zeros(1, 142), 1):
        if index not in requested:
            continue
        phases = [(zero.imag * log).cos() for log in logs]
        assert all(not value.contains(0) for value in phases)
        signs = [1 if value > 0 else -1 for value in phases]
        a, b, c, d = [(1, *signs[offset:offset + 3]) for offset in (0, 3, 6, 9)]
        left, right = hamilton(c, a), hamilton(d, b)
        assert any(factor[1:] == (0, 0, 0) for factor in (left, right))
        row = tuple(Fraction(-left[0] * right[k] - right[0] * left[k], 8) for k in (1, 2, 3))
        if index in doubled_axes:
            assert row == tuple(row[doubled_axes[index]] if k == doubled_axes[index] else 0
                                for k in range(3))
            assert abs(row[doubled_axes[index]]) == 2
        else:
            assert all(abs(coefficient) == 1 for coefficient in row)
            # Normalize the horizontal first coefficient to +1. The larger
            # weighted transverse radius has the smaller scalar square.
            even = -row[0] * Fraction(left[0] * right[0], 8)
            assert abs(even) == 1
            corner_signs[index] = row[0] * row[1], row[0] * row[2], even
    all_corners = {(-1, -1), (-1, 1), (1, -1), (1, 1)}
    assert {corner_signs[index][:2] for index in paired_corners} == all_corners
    for sigma, indices in forward_corners.items():
        assert {corner_signs[index][:2] for index in indices} == all_corners
        assert all(corner_signs[index][2] == sigma * corner_signs[index][1] for index in indices)


def weighted_return(route, model, height, frame, section_transport):
    return_map = np.eye(4)
    for start, end in zip(route[:-1], route[1:]):
        return_map = model["section_geodesic"](start, end, height, transport=True)[3] @ return_map
    # Reverse the common closing leg's orthogonal transport to close at departure.
    tangent = frame.T @ section_transport.T @ return_map @ frame
    scalar = sqrt(1 + np.trace(tangent)) / 2
    weighted_spin = frame @ (model["skew_vector"](tangent) / 2)
    return scalar, weighted_spin


def verify_reversal_shooting(directory):
    # The even-term bound is strictly below the remaining gap for b<=1/4, rho<=1/8.
    assert Fraction(17, 63) < Fraction(3, 4)**2
    geometry = run_path(str(directory / "intrinsic-thin-matched-geodesics.py"))
    geometry |= run_path(str(directory / "cubic-clock-fibre-intrinsic-joins.py"))
    match_length = run_path(str(directory / "cubic-clock-fibre-full-induced-readout.py"))
    height, vertical = np.eye(4)[1], np.eye(4)[3]
    reflection = np.diag([1, 1, -1, -1])
    eta = geometry["ETA"]
    previous_error = 1
    for x in (0.23, 0.19, 0.15):
        vertices = geometry["cubic_template"](directory, x)
        controls = geometry["symmetric_clock_fibre"](vertices, x, geometry["unit"])
        route, _, u0 = match_length["match_length_and_first_join"](x, controls, geometry, height, eta, 0.25)
        reverse = route[::-1] @ reflection
        start, finish = route[0], route[-1]
        np.testing.assert_allclose(reverse[[0, -1]], route[[0, -1]], atol=5e-15)
        np.testing.assert_allclose(
            np.sum(reverse[:-1] * reverse[1:], axis=1),
            np.sum(route[:-1] * route[1:], axis=1), atol=5e-15,
        )
        original_dots, original_length = geometry["geodesic_measurements"](route, geometry, height)
        reversed_dots, reversed_length = geometry["geodesic_measurements"](reverse, geometry, height)
        np.testing.assert_allclose(reversed_dots, original_dots[::-1], atol=2e-14)
        assert abs(reversed_length - original_length) < 2e-14

        overlap = finish @ start
        n0 = geometry["unit"](finish - overlap * start)
        n3 = geometry["unit"](start - overlap * finish)
        _, departure_tangent, _, section_transport = geometry["section_geodesic"](
            start, finish, height, transport=True
        )
        first = geometry["unit"](height - (height @ start) * start - (height @ n0) * n0)
        second = geometry["unit"](vertical - (vertical @ start) * start
                                  - (vertical @ n0) * n0 - (vertical @ first) * first)
        frame = np.column_stack([first, second, n0])
        assert np.linalg.det(np.column_stack([start, frame])) > 0
        involution = reflection @ section_transport
        np.testing.assert_allclose(involution @ involution @ frame, frame, atol=4e-14)
        first_scalar, first_spin = weighted_return(route, geometry, height, frame, section_transport)
        last_scalar, last_spin = weighted_return(reverse, geometry, height, frame, section_transport)
        np.testing.assert_allclose(last_spin, -involution @ first_spin, atol=4e-14)
        assert abs(first_scalar - last_scalar) < 4e-14
        symmetric_axis = geometry["unit"](n0 - section_transport.T @ n3)
        latitude_sine = height @ start
        latitude_cosine = sqrt(1 - latitude_sine**2)
        meridian = (height - latitude_sine * start) / latitude_cosine
        radial_velocity = (meridian @ departure_tangent) * meridian
        angular_velocity = departure_tangent - radial_velocity
        # The geodesic integrator returns the derivative of the Gauss image.
        # Use the inverse Gauss differential for the tangent in the ambient body.
        physical = (geometry["D"] * radial_velocity
                    + (geometry["D"] - 0.5 / latitude_cosine) * angular_velocity)
        np.testing.assert_allclose(symmetric_axis, geometry["unit"](physical), rtol=0, atol=4e-13)
        assert abs((first_spin - last_spin) @ symmetric_axis) < 4e-14
        symmetry_normal = geometry["unit"](first + involution @ first)
        np.testing.assert_allclose(first_spin - last_spin,
                                   2 * (first_spin @ symmetry_normal) * symmetry_normal, atol=4e-14)
        for sine in (-0.75, 0, 0.6, 1):
            axis = sqrt(1 - sine**2) * symmetric_axis + sine * symmetry_normal
            axial_gap = (first_spin - last_spin) @ axis
            assert abs(axial_gap - 2 * (first_spin @ symmetry_normal) * sine) < 4e-14
            first_axial, last_axial = first_spin @ axis, last_spin @ axis
            horizontal_sum = (np.linalg.norm(first_spin - first_axial * axis)
                              + np.linalg.norm(last_spin - last_axial * axis))
            assert abs(first_axial + last_axial) / horizontal_sum <= 0.25
            assert np.linalg.norm(first_spin) / first_scalar <= 0.125
        original_gap = (first_spin - last_spin) @ n0
        expected = (1 - eta) * u0 / 6
        scaled_gap = original_gap / x**12
        error = abs(scaled_gap - expected)
        assert original_gap > 0 and error < previous_error
        previous_error = error
        print(f"x={x:.2f}, original axial gap / x^12={scaled_gap:.7f}, limit={expected:.7f}, "
              f"symmetric registration residual={abs((first_spin-last_spin) @ symmetric_axis):.1e}")


if __name__ == "__main__":
    directory = Path(__file__).parent
    rows = run_path(str(directory / "matched-return-odd-zero.py"))
    verify_selected_zero_addresses(rows["hamilton"])
    verify_reversal_shooting(directory)
    print("Verified the sparse zero addresses and three reversal comparisons.")
