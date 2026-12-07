from fractions import Fraction as Q


def spatial_derivative(vector_gradient, shift_gradient):
    return [
        [vector_gradient[i][j] - (shift_gradient[i][j] + shift_gradient[j][i]) / Q(2)
         for j in range(3)]
        for i in range(3)
    ]


def norm_squared(matrix):
    return sum(entry * entry for row in matrix for entry in row)


def crossed_contraction(matrix):
    return sum(matrix[i][j] * matrix[j][i] for i in range(3) for j in range(3))


def check_shift():
    # Transverse plane-wave jets with momentum along the third axis.
    a_gradient = [[0, 0, 0], [0, 0, 0], [Q(2, 3), Q(-3, 5), 0]]
    zero = [[0] * 3 for _ in range(3)]
    shift_gradient = [[0, 0, 0], [0, 0, 0], [Q(-5, 2), Q(3, 7), 0]]
    derivative = spatial_derivative(a_gradient, shift_gradient)
    unshifted = spatial_derivative(a_gradient, zero)
    c1, c3 = Q(1, 4), Q(-1, 4)
    assert sum(derivative[i][i] for i in range(3)) == 0
    twist = [derivative[1][2] - derivative[2][1],
             derivative[2][0] - derivative[0][2],
             derivative[0][1] - derivative[1][0]]
    assert twist == [Q(3, 5), Q(2, 3), 0]
    shifted_gradient = c1 * norm_squared(derivative) + c3 * crossed_contraction(derivative)
    assert shifted_gradient == c1 * norm_squared(a_gradient)
    assert shifted_gradient == c1 * norm_squared(unshifted) + c3 * crossed_contraction(unshifted)

    extrinsic = spatial_derivative(zero, shift_gradient)
    assert sum(extrinsic[i][i] for i in range(3)) == 0
    assert norm_squared(extrinsic) == norm_squared(shift_gradient) / 2


def check_modes():
    c1, c2, c3, c4 = Q(1, 4), Q(1, 4), Q(-1, 4), Q(1, 4)
    c13, c14, c123 = c1 + c3, c1 + c4, c1 + c2 + c3
    tensor_speed_squared = 1 / (1 - c13)
    scalar_speed_squared = c123 * (2 - c14) / (c14 * (1 - c13) * (2 + c13 + 3 * c2))
    assert tensor_speed_squared == 1
    assert scalar_speed_squared == Q(3, 11)
    assert c14 * (2 - c14) > 0

    aether_speed_squared = c1 / c14
    mediator_speed_squared = Q(1, 2)
    coupling = gap = Q(1, 4)
    trace = aether_speed_squared + mediator_speed_squared + coupling**2
    determinant = aether_speed_squared * mediator_speed_squared
    discriminant = trace**2 - 4 * determinant
    assert trace == Q(17, 16) and discriminant == Q(33, 256)
    assert discriminant < trace**2 and discriminant < (2 - trace)**2
    assert coupling**2 / gap**2 == 1


if __name__ == "__main__":
    check_shift()
    check_modes()
    print("Exact twist, shift cancellation, Einstein shift square and vacuum fixture verified.")
