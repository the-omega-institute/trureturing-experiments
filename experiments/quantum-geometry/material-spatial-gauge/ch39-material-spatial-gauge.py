#!/usr/bin/env python3
"""Exact gauge constraint inverse and normal fluid velocity checks."""

from fractions import Fraction


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, column)) for column in transpose(right))
                 for row in left)


def vector_product(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector)) for row in matrix)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def scale_matrix(matrix, factor):
    return tuple(tuple(factor * entry for entry in row) for row in matrix)


def block_matrix(first_left, first_right, second_left, second_right):
    return tuple(row + right for row, right in zip(first_left, first_right)) + tuple(
        row + right for row, right in zip(second_left, second_right)
    )


def identity(size):
    return tuple(tuple(int(i == j) for j in range(size)) for i in range(size))


def check_case(shear, second_shear, scale):
    gradient = ((1, shear, 0), (0, 1, second_shear), (0, 0, 1))
    inverse = ((1, -shear, shear * second_shear), (0, 1, -second_shear), (0, 0, 1))
    assert multiply(gradient, inverse) == identity(3)
    inverse_transpose = transpose(inverse)
    zero = scale_matrix(identity(3), 0)
    skew = ((0, 2, 0), (-2, 0, -1), (0, 1, 0))
    for spatial_block in (zero, skew):
        constraints = block_matrix(zero, gradient, scale_matrix(transpose(gradient), -1), spatial_block)
        top_left = multiply(inverse_transpose, multiply(spatial_block, inverse))
        dirac_inverse = block_matrix(top_left, scale_matrix(inverse_transpose, -1), inverse, zero)
        assert multiply(dirac_inverse, constraints) == identity(6)

    velocity = tuple(component / scale for component in (Fraction(3, 4), Fraction(1, 2), Fraction(1, 4)))
    speed_squared = scale**2 * dot(velocity, velocity)
    assert speed_squared == Fraction(7, 8)
    root = Fraction(1, 2)
    energy_at_rest = Fraction(5, 7)
    enthalpy = Fraction(4, 3) * energy_at_rest
    label_velocity = vector_product(gradient, velocity)
    spatial_momentum = tuple(enthalpy * scale**2 * component / root for component in velocity)
    other_constraint = tuple(-value for value in spatial_momentum)
    solved_label_momentum = vector_product(inverse_transpose, spatial_momentum)
    assert tuple(a + b for a, b in zip(vector_product(transpose(gradient), solved_label_momentum),
                                      other_constraint)) == (0, 0, 0)
    assert vector_product(inverse, label_velocity) == velocity
    assert tuple(root * value / (enthalpy * scale**2) for value in spatial_momentum) == velocity

    lapse_n, lapse_m = Fraction(3, 5), Fraction(7, 6)
    grad_n, grad_m = (1, -2, 0), (3, 1, -1)
    scalar_density = Fraction(6, 13)
    # Poisson entries with the ordered variables (Z-x,C) on the spatial constraint surface.
    left = tuple(-lapse_n * entry for entry in label_velocity) + tuple(-scalar_density * entry for entry in grad_n)
    right = tuple(lapse_m * entry for entry in label_velocity) + tuple(scalar_density * entry for entry in grad_m)
    reduced_inverse = block_matrix(zero, scale_matrix(inverse_transpose, -1), inverse, zero)
    expected = scalar_density * dot(velocity, tuple(lapse_m * n - lapse_n * m for n, m in zip(grad_n, grad_m)))
    assert -dot(left, vector_product(reduced_inverse, right)) == expected != 0

    probe_gradient = (1, -1, 2)
    pressure_coefficient = enthalpy * (root**2 + speed_squared / root) * dot(velocity, probe_gradient)
    assert pressure_coefficient == dot(spatial_momentum, probe_gradient) / scale**2


if __name__ == '__main__':
    for parameters in ((Fraction(0), Fraction(0), Fraction(1)),
                       (Fraction(1, 3), Fraction(1, 2), Fraction(4, 5)),
                       (Fraction(-2, 3), Fraction(3, 7), Fraction(7, 2))):
        check_case(*parameters)
    print('exact spatial solve, Dirac inverse and scalar lapse correction verified')
