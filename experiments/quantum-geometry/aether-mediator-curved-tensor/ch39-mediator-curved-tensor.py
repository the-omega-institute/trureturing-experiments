from fractions import Fraction as Q


def check_homogeneous_data():
    planck_squared = Q(1)
    alpha, c2 = Q(1, 2), Q(1, 4)
    amplitude, mass_squared, speed_squared = Q(1, 10), Q(1, 4), Q(1, 2)
    active_coupling_squared, active_mass_squared = Q(1, 4), Q(1, 4)
    assert active_coupling_squared / active_mass_squared < (2 - alpha) / alpha
    energy = mass_squared * amplitude**2 / 2
    expansion_squared = energy / (3 * planck_squared * (1 + 3 * c2 / 2))
    assert expansion_squared == Q(1, 3300)

    # X_z=a_parallel x. The spatial scale derivative cancels from the time projection.
    scale, scale_velocity, amplitude_velocity = Q(4, 3), Q(2, 7), Q(-1, 8)
    coordinate_vector = scale * amplitude
    coordinate_velocity = scale_velocity * amplitude + scale * amplitude_velocity
    projected_velocity = (coordinate_velocity - scale_velocity * coordinate_vector / scale) / scale
    assert projected_velocity == amplitude_velocity
    return planck_squared, amplitude, speed_squared


def check_tensor_principal(planck_squared, amplitude, speed_squared):
    longitudinal_metric_derivative = (
        (Q(2, 3), Q(-1, 5), 0),
        (Q(-1, 5), Q(-2, 3), 0),
        (0, 0, 0),
    )
    assert sum(longitudinal_metric_derivative[i][i] for i in range(3)) == 0
    spatial_connection = [
        [-entry / Q(2) for entry in row] for row in longitudinal_metric_derivative
    ]
    mediator_gradient = [[-amplitude * entry for entry in row] for row in spatial_connection]
    metric_norm_sq = sum(value**2 for row in longitudinal_metric_derivative for value in row)
    mediator_norm_sq = sum(value**2 for row in mediator_gradient for value in row)
    assert mediator_norm_sq == amplitude**2 * metric_norm_sq / 4
    gradient_coefficient = planck_squared / 8 + speed_squared * mediator_norm_sq / (2 * metric_norm_sq)
    kinetic_coefficient = planck_squared / 8
    assert gradient_coefficient / kinetic_coefficient == Q(201, 200)


if __name__ == "__main__":
    check_tensor_principal(*check_homogeneous_data())
    print("Exact homogeneous constraint and supermetric parallel tensor coefficient verified.")
