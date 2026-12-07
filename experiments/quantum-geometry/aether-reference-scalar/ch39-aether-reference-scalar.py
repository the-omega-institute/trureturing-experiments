from fractions import Fraction as Q


def replay():
    planck_mass_sq = Q(1)
    k = Q(1)
    kappa_sq = 4 / planck_mass_sq
    eta = Q(72, 25) / kappa_sq
    strain = Q(1, 2)
    clock_speed_sq = Q(1, 8)
    c2 = Q(1, 4)
    c14 = Q(1, 2)

    lapse_coefficient = eta + planck_mass_sq * c14 * k**2
    shift_coefficient = eta - planck_mass_sq * c2 * k**2
    lapse_curvature = 2 * planck_mass_sq * k**2
    shift_metric_velocity = planck_mass_sq * (2 + 3 * c2) * k
    assert lapse_coefficient == Q(61, 50)
    assert shift_coefficient == Q(47, 100)

    kinetic_metric = (
        -planck_mass_sq * (6 + 9 * c2)
        - shift_metric_velocity**2 / shift_coefficient
    )
    kinetic_metric_rod = eta * shift_metric_velocity / shift_coefficient
    kinetic_rod = eta - eta**2 / shift_coefficient
    kinetic_clock = eta - eta**2 / lapse_coefficient
    kinetic_block_determinant = kinetic_metric * kinetic_rod - kinetic_metric_rod**2
    assert kinetic_clock == Q(18, 61) > 0
    assert kinetic_block_determinant == Q(-396, 47) < 0
    assert kinetic_block_determinant == (
        -eta * planck_mass_sq**2 * (4 + 6 * c2) * k**2 / shift_coefficient
    )

    potential_metric = (
        -2 * planck_mass_sq * k**2
        + lapse_curvature**2 / lapse_coefficient
        + 3 * eta * strain
    )
    potential_metric_rod = -eta * strain * k
    potential_rod = eta * strain * k**2
    potential_clock = eta * clock_speed_sq * k**2
    velocity_coupling = eta * lapse_curvature / lapse_coefficient
    assert potential_rod > 0 and potential_clock > 0
    assert potential_metric * potential_rod - potential_metric_rod**2 > 0

    def dispersion_determinant(squared_frequency):
        metric = potential_metric - squared_frequency * kinetic_metric
        metric_rod = potential_metric_rod - squared_frequency * kinetic_metric_rod
        rod = potential_rod - squared_frequency * kinetic_rod
        clock = potential_clock - squared_frequency * kinetic_clock
        return clock * (metric * rod - metric_rod**2) - (
            squared_frequency * velocity_coupling**2 * rod
        )

    left = Q(-1, 4)
    right = Q(-1, 8)
    left_value = dispersion_determinant(left)
    right_value = dispersion_determinant(right)
    assert left_value == Q(-106025031, 716750000) < 0
    assert right_value == Q(34046163, 1433500000) > 0
    assert dispersion_determinant(0) == Q(61722, 953125) > 0

    print(f"Longitudinal kinetic block determinant at k = 1 is {kinetic_block_determinant}.")
    print(f"Clock kinetic coefficient is {kinetic_clock}.")
    print("The potential matrix is positive definite.")
    print(f"Dispersion determinant at {left} is {left_value}.")
    print(f"Dispersion determinant at {right} is {right_value}.")
    print(f"An unstable squared frequency lies in ({left}, {right}).")


if __name__ == "__main__":
    replay()
