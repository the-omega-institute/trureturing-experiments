from fractions import Fraction as Q


def norm_bound(matrix):
    return max(sum(abs(value) for value in row) for row in matrix)


def main():
    alpha, c2 = Q(1), Q(2, 5)
    scalar_inertia = Q(16)
    scalar_inertia_root = Q(4)
    assert scalar_inertia == 2 * (2 + 3 * c2) / c2
    assert scalar_inertia_root**2 == scalar_inertia
    speeds_sq = (Q(1, 8), Q(1, 2), Q(1, 2))
    assert speeds_sq[0] == 2 * (2 - alpha) / (alpha * scalar_inertia)
    x_parallel = x_transverse = Q(1, 100)

    # In the relevant wave/mediator block, the shift Hessian is diag(1/2,−c₂)+x xᵀ.
    a, b = Q(1, 2) + x_transverse**2, x_transverse * x_parallel
    d = -c2 + x_parallel**2
    determinant = a * d - b**2
    assert determinant != 0
    shift_inverse_form = (
        d * x_transverse**2 - 2 * b * x_transverse * x_parallel + a * x_parallel**2
    ) / determinant
    electric_coefficient = 1 - shift_inverse_form
    assert electric_coefficient == Q(20000, 19999)

    # A transverse phase rotation lets i K a_T be represented by a real amplitude at K=1.
    # q is ordered as the metric scalar, axial-plane transverse æther and longitudinal mediator.
    shift_velocity = (2 + 3 * c2) / (c2 * scalar_inertia_root)
    electric_velocity = (-shift_velocity * x_parallel, Q(0), Q(1))
    electric_gradient = (Q(0), x_transverse, Q(0))
    divergence = (x_parallel / scalar_inertia_root, Q(0), Q(1))
    mediator = (Q(0), Q(0), Q(1))

    mass_delta = [
        [electric_coefficient * electric_velocity[i] * electric_velocity[j] - mediator[i] * mediator[j]
         for j in range(3)] for i in range(3)
    ]
    stiffness_delta = [
        [speeds_sq[2] * (divergence[i] * divergence[j] - mediator[i] * mediator[j])
         - electric_coefficient * electric_gradient[i] * electric_gradient[j]
         for j in range(3)] for i in range(3)
    ]
    velocity_antisymmetry = [
        [electric_coefficient * (electric_velocity[i] * electric_gradient[j]
                                 - electric_gradient[i] * electric_velocity[j])
         for j in range(3)] for i in range(3)
    ]
    epsilon = Q(1, 16)
    for matrix in (mass_delta, stiffness_delta, velocity_antisymmetry):
        assert norm_bound(matrix) <= epsilon
    assert min(speeds_sq) > epsilon and 1 > epsilon
    assert max(speeds_sq) - 1 + 3 * epsilon < 0
    print("Exact oblique shift reduction and uniform physical-pencil gap certificate verified.")


if __name__ == "__main__":
    main()
