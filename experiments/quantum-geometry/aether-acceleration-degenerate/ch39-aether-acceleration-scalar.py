from fractions import Fraction as Q


def scalar_lagrangian_coefficients(k, clock_speed_sq, c2):
    x = k**2
    # M_P²=eta=c14=gamma=1, rod stiffness a=1/2, c13=0.
    rod = Q(1, 2)
    momentum_constraint = 1 - c2 * x
    lapse_stiffness = 1 + (1 - 1 / momentum_constraint) * x
    clock_stiffness = clock_speed_sq * x + rod * x**2

    # Augmented L has n' and S as a pair of auxiliaries.
    # The third column is the lapse, fourth the shift.
    matrix = [
        [-6 - 9 * c2 + 4 * x**2 / clock_stiffness, 0, 0, (2 + 3 * c2) * k],
        [0, 1, -k, -1],
        [0, -k, 1 + x, k],
        [(2 + 3 * c2) * k, -1, k, momentum_constraint],
    ]
    auxiliary_det = matrix[2][2] * matrix[3][3] - matrix[2][3] ** 2
    assert auxiliary_det == lapse_stiffness * momentum_constraint > 0

    d, e, f = matrix[2][2], matrix[2][3], matrix[3][3]

    def reduced(i, j):
        p, q = matrix[i][2:]
        s, t = matrix[j][2:]
        return matrix[i][j] - (f * p * s - e * (p * t + q * s) + d * q * t) / auxiliary_det

    k_metric = reduced(0, 0)
    k_mixed = reduced(0, 1)
    k_rod = reduced(1, 1)
    determinant = k_metric * k_rod - k_mixed**2
    return k_metric, k_rod, determinant, lapse_stiffness


def main():
    for k in (Q(1, 64), Q(1, 2), Q(1), Q(3)):
        k_metric, k_rod, determinant, lapse_stiffness = scalar_lagrangian_coefficients(k, Q(0), Q(-1, 2))
        assert k_metric > 0 and k_rod > 0 and determinant > 0
        x = k**2
        metric_stiffness_over_two = Q(1, 2) - x + 2 * x**2 / lapse_stiffness
        assert metric_stiffness_over_two == (x**3 + Q(7, 2) * x**2 - Q(3, 2) * x + 1) / (x**2 + x + 2)
        assert metric_stiffness_over_two > 0
    k_metric, k_rod, determinant, _ = scalar_lagrangian_coefficients(Q(1, 16), Q(1, 8), Q(-1, 2))
    assert k_metric < 0 and k_rod > 0 and determinant < 0
    _, k_rod, determinant, _ = scalar_lagrangian_coefficients(Q(1), Q(0), Q(0))
    assert k_rod == 0 and determinant == -4
    print("At c2=-1/2 and s²=0 the tested reduced scalar kinetic forms are positive.")
    print("The clock eliminates the spatial stiffness of the longitudinal rod. A static zero direction remains.")
    print("At positive s²=1/8 an exact long-wavelength scalar kinetic ghost survives.")
    print("At c2=0 the mixed direction is a scalar kinetic ghost even for s²=0.")


if __name__ == "__main__":
    main()
