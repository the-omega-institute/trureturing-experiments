#!/usr/bin/env python3
"""Replay the axial-vector reduction with exact rational coefficients."""

from fractions import Fraction as Q
from itertools import permutations


def matrix(rows):
    return tuple(tuple(Q(entry) for entry in row) for row in rows)


def transpose(a):
    return tuple(zip(*a))


def add(a, b):
    return tuple(tuple(x + y for x, y in zip(r, s)) for r, s in zip(a, b))


def scale(coefficient, a):
    return tuple(tuple(coefficient * x for x in row) for row in a)


def multiply(a, b):
    columns = transpose(b)
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in columns)
                 for row in a)


def block(a, b, c, d):
    return tuple(r + s for r, s in zip(a, b)) + tuple(r + s for r, s in zip(c, d))


def determinant(a):
    total = Q(0)
    for permutation in permutations(range(len(a))):
        inversions = sum(permutation[i] > permutation[j]
                         for i in range(len(a)) for j in range(i + 1, len(a)))
        term = Q((-1) ** inversions)
        for i, j in enumerate(permutation):
            term *= a[i][j]
        total += term
    return total


def commutator(a, b):
    return add(multiply(a, b), scale(-1, multiply(b, a)))


I = matrix([[1, 0], [0, 1]])
O = scale(0, I)
J = matrix([[0, 1], [-1, 0]])
H = matrix([[0, 1], [1, 0]])
E = matrix([[0, 1], [0, 0]])


def check_background_and_shift():
    exponents = (Q(-1, 2), Q(-1, 2), Q(2))
    c2, alpha, c1, epsilon = Q(7, 2), Q(1), Q(1, 4), Q(1)
    assert sum(exponents) == 1
    assert sum(p * p for p in exponents) == 1 + c2
    assert c1 + (alpha - c1) == alpha

    for s in (Q(1), Q(3, 2), Q(2)):
        a_sq, b, volume = 1 / s, s**2, s
        eta = -1 / (epsilon * s)
        eta_dot, k_dot = 1 / s**2, -epsilon**2 / s**2
        assert a_sq * b == volume
        assert volume / a_sq == b
        assert eta_dot == 1 / b
        assert b**2 * k_dot == -1 / eta**2
        assert tuple(volume * p * epsilon / s for p in exponents) == exponents
        assert c2 / (alpha * eta**2) == -b**2 * c2 * k_dot / alpha

    # Evaluate the exact lapse-one chart at nonzero shift and tilt.
    a_sq, b = Q(1, 4), Q(16)
    volume = a_sq * b
    tilt = Q(3, 8)
    gamma = Q(5, 4)
    assert gamma**2 == 1 + tilt**2 / a_sq
    for shift in (Q(0), Q(2, 3), Q(-7, 5)):
        metric = matrix([
            [-1 + a_sq * shift**2, a_sq * shift, 0, 0],
            [a_sq * shift, a_sq, 0, 0],
            [0, 0, a_sq, 0],
            [0, 0, 0, b**2],
        ])
        u = matrix([[gamma], [tilt / a_sq - gamma * shift], [0], [0]])
        covector = multiply(metric, u)
        assert covector == matrix([[-gamma + shift * tilt], [tilt], [0], [0]])
        assert multiply(transpose(u), covector) == matrix([[-1]])
        assert determinant(metric) == -volume**2

    shift_derivative = Q(7, 3)
    extrinsic_component = -a_sq * shift_derivative / 2
    extrinsic_norm = 2 * extrinsic_component**2 / (a_sq * b**2)
    assert volume * extrinsic_norm / 2 == volume * a_sq * shift_derivative**2 / (4 * b**2)
    assert extrinsic_norm > 0

    # At homogeneous background, the exterior kinetic squares see only w_t and w_z.
    w_t, w_z = Q(5, 7), Q(-2, 3)
    du_contraction = 2 * (-w_t**2 + w_z**2 / b**2) / a_sq
    acceleration_sq = w_t**2 / a_sq
    assert (-c1 / 2) * du_contraction + (alpha - c1) * acceleration_sq == (
        alpha * w_t**2 - c1 * w_z**2 / b**2
    ) / a_sq
    print("Background, normalized tilt, exterior terms and shift coefficient passed")


def coefficients(eta):
    # Fixture epsilon = M = alpha = 1, beta = 1/2.
    mass_a_sq = Q(7, 2) / eta**2
    mass_y_sq = 1 / eta**4
    mass_a_derivative = -7 / eta**3
    mass_y_derivative = -4 / eta**5
    g = Q(1, 2) / eta**2
    g_derivative = -1 / eta**3
    g_second_derivative = 3 / eta**4
    potential = add(matrix([[mass_a_sq, 0], [0, mass_y_sq]]),
                    add(scale(g_derivative / 2, H), scale(g**2 / 4, I)))
    potential_derivative = add(matrix([[mass_a_derivative, 0], [0, mass_y_derivative]]),
                               add(scale(g_second_derivative / 2, H),
                                   scale(g * g_derivative / 2, I)))
    return g, g_derivative, potential, potential_derivative


def check_bundle_and_symplectic():
    for eta in (Q(-2), Q(-1), Q(-2, 3)):
        g, g_derivative, potential, potential_derivative = coefficients(eta)
        connection = scale(g / 2, J)
        assert transpose(connection) == scale(-1, connection)
        assert transpose(potential) == potential
        assert scale(2, connection) == scale(g, J)
        connection_zero_order = add(scale(g_derivative / 2, J),
                                    multiply(connection, connection))
        expected_mass = matrix([[Q(7, 2) / eta**2, 0], [0, 1 / eta**4]])
        assert add(connection_zero_order, potential) == add(expected_mass,
                                                            scale(g_derivative, E))
        assert add(connection, scale(g / 2, H)) == scale(g, E)

        q = matrix([[Q(2, 3)], [Q(-4, 5)]])
        q_prime = matrix([[Q(3, 7)], [Q(1, 3)]])
        covariant_prime = add(q_prime, multiply(connection, q))
        kinetic = multiply(transpose(q_prime), q_prime)[0][0] / 2
        bundled = (multiply(transpose(covariant_prime), covariant_prime)[0][0]
                   - multiply(transpose(q), multiply(potential, q))[0][0]) / 2
        physical = (kinetic - multiply(transpose(q), multiply(expected_mass, q))[0][0] / 2
                    + g * q[1][0] * q_prime[0][0])
        boundary = (g_derivative * q[0][0] * q[1][0]
                    + g * q_prime[0][0] * q[1][0]
                    + g * q[0][0] * q_prime[1][0]) / 2
        assert physical == bundled + boundary

        symplectic = block(O, I, scale(-1, I), O)
        for wave_number in (Q(0), Q(3, 2)):
            stiffness = add(expected_mass, scale(wave_number**2 / 4, I))
            g_matrix = scale(g, E)
            lower = add(stiffness, multiply(transpose(g_matrix), g_matrix))
            generator = block(scale(-1, g_matrix), I, scale(-1, lower), transpose(g_matrix))
            assert add(multiply(transpose(generator), symplectic),
                       multiply(symplectic, generator)) == scale(0, symplectic)
            hamiltonian = scale(-1, multiply(symplectic, generator))
            change = block(I, O, scale(-1, g_matrix), I)
            positive_squares = multiply(transpose(change),
                                       multiply(block(stiffness, O, O, I), change))
            assert hamiltonian == positive_squares
            assert stiffness[0][0] > 0 and stiffness[1][1] > 0

    g, _, potential, potential_derivative = coefficients(Q(-1))
    assert potential == matrix([[Q(57, 16), Q(1, 2)], [Q(1, 2), Q(17, 16)]])
    covariant_derivative = add(potential_derivative, commutator(scale(g / 2, J), potential))
    assert commutator(potential, covariant_derivative) == scale(Q(7, 16), J)
    print("Bundle, boundary derivative and positive Hamiltonian passed at three times")
    print("Potential commutator coefficient at eta=-1 is 7/16")


def check_canonical_jump():
    # A positive-frequency initialization with omega=2 has rational real amplitude.
    root_weight, omega = Q(1, 2), Q(2)
    value = scale(root_weight, I)
    imaginary_derivative = scale(-omega * root_weight, I)
    wronskian_over_i = add(multiply(transpose(value), imaginary_derivative),
                           multiply(transpose(imaginary_derivative), value))
    bilinear_wronskian_over_i = add(multiply(transpose(value), imaginary_derivative),
                                    scale(-1, multiply(transpose(imaginary_derivative), value)))
    covariance_jump_over_i = add(multiply(imaginary_derivative, transpose(value)),
                                 multiply(imaginary_derivative, transpose(value)))
    assert wronskian_over_i == scale(-1, I)
    assert bilinear_wronskian_over_i == O
    assert covariance_jump_over_i == scale(-1, I)
    assert scale(-1, covariance_jump_over_i) == I  # Leading Hessian is -I d_eta^2.
    print("Wronskian over i and first-time causal jump are both -I")


if __name__ == "__main__":
    check_background_and_shift()
    check_bundle_and_symplectic()
    check_canonical_jump()
