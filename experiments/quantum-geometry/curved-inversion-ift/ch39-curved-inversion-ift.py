"""Exact Fourier checks for the projected curved normal constraints."""

from fractions import Fraction as Q


ZERO = (Q(0), Q(0), Q(0))
K_BAR = (Q(-1, 2), Q(-1, 2), Q(2))
SIGMA = (Q(-5, 6), Q(-5, 6), Q(5, 3))
TRACE_COEFFICIENT = Q(25, 3)


def dot(a, b):
    return sum(first * second for first, second in zip(a, b))


def scale(c, a):
    return tuple(c * entry for entry in a)


def add(a, b):
    return tuple(first + second for first, second in zip(a, b))


def diagonal_action(diagonal, vector):
    return tuple(first * second for first, second in zip(diagonal, vector))


def r_inverse(momentum, vector):
    return add(vector, scale(-dot(momentum, vector) / (4 * dot(momentum, momentum)),
                             momentum))


def true_symbol(momentum, phi, vector):
    # The scalar has cosine parity and the vector sine parity. L(W) has cosine parity.
    rho2 = dot(momentum, momentum)
    longitudinal = tuple(
        tuple(momentum[i] * vector[j] + vector[i] * momentum[j]
              - (Q(2, 3) * dot(momentum, vector) if i == j else 0)
              for j in range(3))
        for i in range(3))
    assert sum(longitudinal[i][i] for i in range(3)) == 0
    curvature_pair = sum(SIGMA[i] * longitudinal[i][i] for i in range(3))
    scalar = 4 * rho2 * phi - 2 * curvature_pair
    momentum_constraint = tuple(
        -dot(momentum, longitudinal[j]) - 3 * SIGMA[j] * momentum[j] * phi
        for j in range(3))
    return scalar, momentum_constraint


def solve_symbol(momentum, scalar_output, vector_output):
    rho2 = dot(momentum, momentum)
    sigma_k = diagonal_action(SIGMA, momentum)
    reduced_sigma = r_inverse(momentum, sigma_k)
    denominator = 4 * rho2 + 12 * dot(sigma_k, reduced_sigma) / rho2
    assert denominator >= 4 * rho2 > 0
    phi = (scalar_output - 4 * dot(reduced_sigma, vector_output) / rho2) / denominator
    vector = scale(-1 / rho2, r_inverse(momentum,
                                      add(vector_output, scale(3 * phi, sigma_k))))
    return phi, vector, denominator


def outer(first, second):
    return tuple(tuple(a * b for b in second) for a in first)


def polarization(first, second):
    return tuple(add(row_a, row_b) for row_a, row_b
                 in zip(outer(first, second), outer(second, first)))


def matrix_pair(first, second):
    return sum(dot(row_a, row_b) for row_a, row_b in zip(first, second))


def check_symbol():
    outputs = ((Q(2, 7), ZERO), (Q(-3), (Q(1), Q(2), Q(-4))))
    for integers in ((1, 0, 0), (0, 0, 1), (3, 0, 4), (2, 1, 3)):
        momentum = tuple(map(Q, integers))
        for scalar, vector in outputs:
            phi, longitudinal, _ = solve_symbol(momentum, scalar, vector)
            assert true_symbol(momentum, phi, longitudinal) == (scalar, vector)
            opposite = scale(-1, momentum)
            assert true_symbol(opposite, phi, scale(-1, longitudinal)) == (
                scalar, scale(-1, vector))
    assert true_symbol(ZERO, Q(1), (Q(2), Q(3), Q(4))) == (0, ZERO)
    c2 = Q(7, 2)
    assert 2 * (c2 + Q(2, 3)) * sum(K_BAR) == TRACE_COEFFICIENT
    assert TRACE_COEFFICIENT * Q(6, 25) == 2


def check_noncollinear_seed():
    x = (Q(1), Q(0), Q(0))
    y = (Q(0), Q(1), Q(0))
    k1 = (Q(0), Q(0), Q(1))
    k2 = (Q(3), Q(0), Q(4))
    h1 = polarization(x, y)
    h2 = polarization((Q(4, 5), Q(0), Q(-3, 5)), y)
    for momentum, tensor in ((k1, h1), (k2, h2)):
        assert tuple(dot(row, momentum) for row in tensor) == ZERO
        assert sum(tensor[i][i] for i in range(3)) == 0
        assert sum(K_BAR[i] * tensor[i][i] for i in range(3)) == 0

    assert matrix_pair(h1, h1) == matrix_pair(h2, h2) == 2
    # The product of the two cosines splits the cross coefficient evenly.
    harmonic_source = matrix_pair(h1, h2)
    assert harmonic_source == Q(8, 5)
    difference = add(k2, scale(-1, k1))
    sum_mode = add(k2, k1)
    assert (difference, sum_mode) == ((3, 0, 3), (3, 0, 5))

    phi, vector, denominator = solve_symbol(difference, harmonic_source, ZERO)
    assert denominator == Q(1477, 16)
    assert phi == Q(128, 7385)
    assert true_symbol(difference, phi, vector) == (harmonic_source, ZERO)

    phi, vector, denominator = solve_symbol(sum_mode, harmonic_source, ZERO)
    assert denominator > 4 * dot(sum_mode, sum_mode)
    assert true_symbol(sum_mode, phi, vector) == (harmonic_source, ZERO)


if __name__ == "__main__":
    check_symbol()
    check_noncollinear_seed()
    print("Projected Fourier inverse, mean rows, parity and mixed-phase correction verified.")
