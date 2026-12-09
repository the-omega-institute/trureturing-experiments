"""Replay the analytic finite-radius bound on the elastic cross tide."""

from fractions import Fraction as Q
from math import comb, prod
from pathlib import Path
from runpy import run_path


def check_geometric_bounds():
    max_inverse_radius = Q(1, 8)
    max_arrival_coordinate = Q(1, 16)
    min_longitudinal_branch = Q(15, 16)
    min_arrival_denominator = Q(15, 32)
    max_transverse_squared = 2
    max_axial_velocity = Q(1, 2)
    max_axial_numerator = Q(3, 4)
    min_axis_denominator = 1 - max_axial_velocity
    max_axis_denominator = 1 + max_axial_velocity
    min_arrival_distance = 1 - max_inverse_radius * max_arrival_coordinate
    assert min_arrival_distance**2 - max_inverse_radius**2 * max_transverse_squared > min_longitudinal_branch**2
    assert min_arrival_distance / 2 >= min_arrival_denominator

    displacement = Q(16, 15)
    displacement_remainder = Q(1, 7)
    jacobian_error = Q(6, 5)
    jacobian_derivative = Q(5, 2)
    assert Q(1) / min_longitudinal_branch == displacement
    assert (2*max_arrival_coordinate + displacement*max_inverse_radius) / (2*min_longitudinal_branch) < displacement_remainder
    assert displacement / min_longitudinal_branch < jacobian_error
    assert max_transverse_squared / min_longitudinal_branch**3 < jacobian_derivative
    spatial_radius = max_arrival_coordinate + max_inverse_radius * displacement
    assert spatial_radius < Q(1, 5)

    max_denominator_slope = Q(13, 16)
    assert (max_denominator_slope - max_axis_denominator * max_arrival_coordinate)**2 > Q(1, 2)
    assert max_denominator_slope + max_axial_velocity * displacement * max_inverse_radius < 1
    assert max_axial_velocity**2 * (spatial_radius**2 + 2) < (
        1 - max_axial_velocity**2 * max_arrival_coordinate
    )**2

    inverse_arrival = 1 / min_arrival_denominator
    inverse_axis = 1 / min_axis_denominator
    inverse_error = inverse_axis**2 * (max_axial_velocity * displacement + inverse_arrival)
    derivative_error = (inverse_arrival**2 + inverse_axis * inverse_arrival
                        + max_axial_velocity * jacobian_error * max_inverse_radius * inverse_arrival**2)
    derivative_bound = (max_axis_denominator + max_axial_velocity * jacobian_error
                        * max_inverse_radius**2) * inverse_arrival**2
    jacobian_squared_error = 2 * jacobian_error + jacobian_error**2 * max_inverse_radius**2
    assert inverse_error < 11 and derivative_error < 10 and derivative_bound < 7
    assert jacobian_squared_error < Q(5, 2)
    assert 11 + jacobian_squared_error * inverse_arrival < 17
    assert 10 + max_inverse_radius * (jacobian_error * 7 + jacobian_derivative * inverse_arrival) < 12

    time_derivative_error = (inverse_arrival**3 + 3 * max_axial_numerator * inverse_arrival**4
                             + jacobian_error * max_inverse_radius
                             * (max_axial_numerator + max_inverse_radius) * inverse_arrival**3)
    assert time_derivative_error < 60
    assert inverse_axis + max_axial_numerator * inverse_axis**3 <= 8

    # The bulk inverse norm is at most four and its scaled numerator at most one.
    assert Q(7, 4)**2 > 3
    assert min_axis_denominator - max_inverse_radius * (Q(7, 4) + Q(1, 32)) > Q(1, 4)
    assert max_axial_velocity * (1 + max_inverse_radius * Q(7, 4)) + Q(1, 4) * (
        1 + max_inverse_radius * max_arrival_coordinate
    ) < 1
    return 3 * 4**5 + Q(1, 4) * 4**3


def source_norms(pulse):
    symbols = pulse["stress_symbols"]()
    assert symbols[1, 1] == {(1, 1, 1): 2}
    assert symbols[2, 2] == {(1, 1, 1): -2}
    assert symbols[1, 2] == {(0, 2, 1): 1, (2, 0, 1): -1}
    assert symbols[1, 3] == {(2, 1, 0): -1, (0, 3, 0): -1}
    assert symbols[2, 3] == {(3, 0, 0): 1, (1, 2, 0): 1}
    assert not symbols[3, 3]
    assert all(symbols[i, j] == symbols[j, i] for i, j in symbols)
    assert pulse["SPEED"] == Q(1, 2)
    assert pulse["BUMP_POWER"] == 6
    assert pulse["PULSE_WIDTH"] == Q(1, 16)
    assert pulse["PULSE_TIME"] == 4

    # L1 norms of the longitudinal bump and its derivatives on the full line.
    assert pulse["bump_moment"](0) < 1
    assert Q(48)**2 * Q(10, 11)**10 < 11 * 10**2
    assert 24 + 96 * Q(8, 11)**4 < 52
    whole_line = (1, 2, 10, 52)
    local = tuple(sum(comb(6, j) * prod(range(2*j-k+1, 2*j+1)) * Q(1, 5)**(2*j-k)
                      for j in range(7) if 2*j >= k)
                  for k in range(7))

    coefficients = (Q(3, 5), Q(3, 20), Q(1, 30), Q(1, 120))
    global_norm = sum(weight * norm for weight, norm in zip(coefficients, whole_line))
    local_norms = tuple(sum(weight * local[j+k] for k, weight in enumerate(coefficients))
                        for j in range(4))
    assert global_norm == Q(5, 3)
    return global_norm, local_norms


def main():
    pulse = run_path(str(Path(__file__).with_name("ch39-causal-elastic-shear.py")))
    bulk = check_geometric_bounds()
    global_norm, local_norms = source_norms(pulse)
    time_integral = pulse["PULSE_WIDTH"] * pulse["bump_moment"](0)
    boundary = sum(weight * norm for weight, norm in zip((72, 26, 4, Q(6, 5)), local_norms))
    error_constant = (boundary * time_integral + bulk * global_norm / 8) / 2
    assert error_constant == Q(1295316690898129, 3665771484375)
    rounded_constant = 354
    assert error_constant < rounded_constant

    fourth = pulse["fourth_pulse_derivative"]()
    lower = fourth * pulse["angular_enclosure"]()[0]
    radius = 108
    assert rounded_constant / Q(radius)**2 < lower <= rounded_constant / Q(radius - 1)**2
    assert lower - rounded_constant / Q(128)**2 > Q("0.0091")
    print("Coefficient of 1/R vanishes at u=4 by inversion parity")
    print(f"Error constant {error_constant} < {rounded_constant} for R >= 8")
    print(f"Finite-radius normalized cross tide is strictly positive for R >= {radius}")
    print("At R=128 the normalized cross tide exceeds 0.0091")


if __name__ == "__main__":
    main()
