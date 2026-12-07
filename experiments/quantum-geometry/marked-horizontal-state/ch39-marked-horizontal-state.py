"""Exact finite-mode checks for the conserved-charge symplectic separation."""

from fractions import Fraction as F
from itertools import combinations


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    columns = transpose(right)
    return tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in columns) for row in left)


def add(left, right):
    return tuple(tuple(a + b for a, b in zip(left_row, right_row)) for left_row, right_row in zip(left, right))


def scale(factor, matrix):
    return tuple(tuple(factor * value for value in row) for row in matrix)


def check_transform(frequency, time):
    # The wave generator is frequency times the canonical skew form.
    k = ((0, 1), (-1, 0))
    a = scale(frequency, k)
    inverse_a = scale(-1 / frequency, k)
    b0 = ((1, -2), (3, 1))
    derivative_b = ((2, 1), (-1, 3))
    b = add(b0, scale(time, derivative_b))

    # For affine B the first two inverse-symbol terms already solve the exact equation.
    derivative_r = scale(-1, multiply(inverse_a, derivative_b))
    r = add(scale(-1, multiply(inverse_a, b)), multiply(inverse_a, derivative_r))
    assert derivative_r == add(multiply(a, r), b)

    # Assemble the transformation in the order (wave, transverse position, momentum).
    identity = ((1, 0), (0, 1))
    zero = ((0, 0), (0, 0))
    wave_to_position = multiply(transpose(r), k)
    momentum_to_position = scale(F(1, 2), multiply(wave_to_position, r))
    assert momentum_to_position[0][1] != 0

    transformation = tuple(
        left + middle + right
        for block in ((identity, zero, r), (wave_to_position, identity, momentum_to_position), (zero, zero, identity))
        for left, middle, right in zip(*block)
    )
    omega = tuple(
        left + middle + right
        for block in ((k, zero, zero), (zero, zero, identity), (zero, scale(-1, identity), zero))
        for left, middle, right in zip(*block)
    )
    assert multiply(transpose(transformation), multiply(omega, transformation)) == omega

    # Symplecticity fixes the original wave contribution to the position row.
    c = multiply(transpose(b), k)
    assert c == add(multiply(transpose(derivative_r), k), multiply(wave_to_position, a))
    derivative_m = scale(F(1, 2), add(
        multiply(multiply(transpose(derivative_r), k), r),
        multiply(wave_to_position, derivative_r),
    ))
    shear = add(((3, 1), (1, 4)), add(multiply(c, r), scale(-1, derivative_m)))
    assert shear == transpose(shear)


def check_vorticity():
    wavevector = (3, 4, 0)
    transverse = ((F(-4, 5), F(3, 5), F(0)), (F(0), F(0), F(1)))
    curls = [
        tuple(wavevector[i] * vector[j] - wavevector[j] * vector[i] for i, j in combinations(range(3), 2))
        for vector in transverse
    ]
    assert multiply(curls, transpose(curls)) == ((25, 0), (0, 25))
    # In the unit canonical Gaussian, each transverse momentum has variance 1/2.
    number_density = F(5, 4)
    p_variance = F(1, 2)
    assert p_variance * 25 / number_density**2 == 8


if __name__ == "__main__":
    for frequency, time in ((F(2), F(1, 3)), (F(5), F(-1, 7)), (F(13), F(3, 8))):
        check_transform(frequency, time)
    check_vorticity()
    print("Three rational modes preserve the full symplectic form and give a symmetric shear.")
    print("The two transverse momentum directions are detected by the vorticity symbol.")
