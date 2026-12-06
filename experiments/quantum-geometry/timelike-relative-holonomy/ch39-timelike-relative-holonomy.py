"""Compute the leading variation of common-endpoint timelike transport."""

from fractions import Fraction as Q
from itertools import combinations
from math import prod


PLANES = tuple(combinations(range(4), 2))


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in range(4)) for i in range(4))


def generator(i, j):
    reverse_sign = 1 if i == 0 else -1
    return matrix(lambda row, col: int((row, col) == (j, i))
                  + reverse_sign * int((row, col) == (i, j)))


def add(left, right):
    return matrix(lambda i, j: left[i][j] + right[i][j])


def scale(factor, value):
    return matrix(lambda i, j: factor * value[i][j])


def bracket(left, right):
    return matrix(lambda i, j: sum(
        left[i][k] * right[k][j] - right[i][k] * left[k][j] for k in range(4)
    ))


def equatorial_curvature(mass, radius, redshift):
    """Cartan curvature dω + ω∧ω on orthonormal pairs at the equator."""
    assert redshift > 0 and redshift**2 == 1 - 2 * mass / radius
    k01, _, _, j12, j13, j23 = (generator(*plane) for plane in PLANES)
    t_connection = scale(mass / radius**2, k01)
    theta_connection = scale(redshift, j12)
    phi_connection = scale(redshift, j13)
    redshift_derivative = mass / (redshift * radius**2)
    coordinate_curvatures = (
        scale(2 * mass / radius**3, k01),
        bracket(t_connection, theta_connection),
        bracket(t_connection, phi_connection),
        scale(redshift_derivative, j12),
        scale(redshift_derivative, j13),
        add(scale(-1, j23), bracket(theta_connection, phi_connection)),
    )
    frame_conversion = (1 / redshift, redshift, 1 / radius, 1 / radius)
    return tuple(scale(frame_conversion[i] * frame_conversion[j], value)
                 for (i, j), value in zip(PLANES, coordinate_curvatures))


def variation_columns(curvature, speed):
    r01, r02, r03, r12, r13, r23 = curvature
    return (
        r01, r02, r03,
        add(r02, scale(speed, r12)),
        add(r03, scale(speed, r13)),
        add(r03, scale(speed, r23)),
    )


def determinant(columns):
    rows = [list(row) for row in zip(*columns)]
    value = Q(1)
    for i in range(len(rows)):
        pivot = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if pivot is None:
            return Q(0)
        if pivot != i:
            rows[i], rows[pivot] = rows[pivot], rows[i]
            value = -value
        diagonal = rows[i][i]
        value *= diagonal
        for j in range(i + 1, len(rows)):
            factor = rows[j][i] / diagonal
            rows[j] = [x - factor * y for x, y in zip(rows[j], rows[i])]
    return value


def main():
    mass, radius, redshift, speed = Q(1), Q(8, 3), Q(1, 2), Q(3, 5)
    assert -1 + speed**2 < 0
    curvature = equatorial_curvature(mass, radius, redshift)
    curvature_scale = mass / radius**3
    coefficients = (2, -1, -1, 1, 1, -2)
    assert curvature == tuple(scale(coefficient * curvature_scale, generator(*plane))
                              for plane, coefficient in zip(PLANES, coefficients))
    columns = variation_columns(curvature, speed)
    coordinates = tuple(tuple(column[j][i] for i, j in PLANES) for column in columns)
    differential = determinant(coordinates)
    assert differential == prod(coefficients) * curvature_scale**6 * speed**3 < 0
    flat = equatorial_curvature(Q(0), radius, Q(1))
    assert flat == (matrix(lambda i, j: 0),) * 6
    assert determinant(tuple(tuple(column[j][i] for i, j in PLANES)
                             for column in variation_columns(flat, speed))) == 0
    print(f"Schwarzschild leading six-control determinant: {differential}")
    print("Flat leading six-control determinant: 0")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
