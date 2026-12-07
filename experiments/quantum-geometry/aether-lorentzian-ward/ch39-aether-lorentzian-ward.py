from fractions import Fraction as Q
from math import prod


COEFFICIENTS = (1, -3, 3, -1)
SHIFT = Q(4)


def matrix_add(left, right):
    return tuple(tuple(a + b for a, b in zip(row_a, row_b)) for row_a, row_b in zip(left, right))


def matrix_scale(scale, matrix):
    return tuple(tuple(scale * entry for entry in row) for row in matrix)


def matrix_multiply(left, right):
    columns = tuple(zip(*right))
    return tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in columns) for row in left)


def inverse(matrix):
    (a, b), (c, d) = matrix
    determinant = a * d - b * c
    assert determinant > 0
    return ((d / determinant, -b / determinant), (-c / determinant, a / determinant))


def propagator_inverse(time_frequency, radius_squared, mass_shift):
    spatial = (Q(1, 4), Q(3, 4))
    offsets = tuple(
        Q(5, 2) + time_frequency**2 + (radius_squared - Q(13, 16)) * speed + mass_shift
        for speed in spatial
    )
    return ((offsets[0], Q(3, 2)), (Q(3, 2), offsets[1]))


def scalar_sum(x):
    return sum(coefficient / (x + j * SHIFT) for j, coefficient in enumerate(COEFFICIENTS))


def check_resolvent_sums():
    x, y = Q(3, 2), Q(7, 3)
    assert scalar_sum(x) == 6 * SHIFT**3 / prod(x + j * SHIFT for j in range(4))
    paired = sum(
        coefficient / ((x + j * SHIFT) * (y + j * SHIFT))
        for j, coefficient in enumerate(COEFFICIENTS)
    )
    assert paired == (scalar_sum(x) - scalar_sum(y)) / (y - x)
    repeated = sum(
        coefficient / (x + j * SHIFT)**2 for j, coefficient in enumerate(COEFFICIENTS)
    )
    assert repeated == scalar_sum(x) * sum(1 / (x + j * SHIFT) for j in range(4))


def check_ward_routing():
    generator_element = Q(7, 11)
    zero = ((0, 0), (0, 0))
    paired_left, paired_right = zero, zero
    for j, coefficient in enumerate(COEFFICIENTS):
        left = propagator_inverse(Q(1, 3), Q(1, 2), j * SHIFT)
        right = propagator_inverse(Q(1, 2), Q(13, 16), j * SHIFT)
        assert matrix_multiply(left, right) != matrix_multiply(right, left)
        inverse_left, inverse_right = inverse(left), inverse(right)
        variation = matrix_scale(
            generator_element, matrix_add(right, matrix_scale(-1, left))
        )
        from_bubble = matrix_multiply(matrix_multiply(inverse_left, variation), inverse_right)
        one_line = matrix_scale(
            generator_element, matrix_add(inverse_left, matrix_scale(-1, inverse_right))
        )
        assert from_bubble == one_line
        paired_left = matrix_add(paired_left, matrix_scale(coefficient, from_bubble))
        paired_right = matrix_add(paired_right, matrix_scale(coefficient, one_line))
    assert paired_left == paired_right and paired_left != zero


def main():
    check_resolvent_sums()
    check_ward_routing()
    # At r²=13/16 the smallest squared energy is 1. Bound the mass matrix
    # below by subtracting r² times the largest eigenvalue of C.
    mass_lower = 1 - Q(13, 16) * Q(3, 4)
    assert mass_lower == Q(25, 64)
    assert 3**2 < 4 * (mass_lower + SHIFT)
    print("Paired resolvents and two-momentum Ward routing verified exactly.")
    print("The Omega=3 fixture lies below every regulator cut.")


if __name__ == "__main__":
    main()
