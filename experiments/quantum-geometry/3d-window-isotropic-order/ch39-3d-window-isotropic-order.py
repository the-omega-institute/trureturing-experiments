#!/usr/bin/env python3
"""Check the three first-mismatch orders with exact positive time-moment controls."""

from fractions import Fraction as F
from math import comb


def weighted_mean(values, weights):
    return sum(x * weight for x, weight in zip(values, weights)) / sum(weights)


def material_coefficients(points, weights):
    theta = tuple(u - 1 for u in points)
    chi = tuple(1 - 1 / u for u in points)
    return (
        (F(1), weighted_mean(theta, weights), weighted_mean(tuple(t**2 for t in theta), weights)),
        (F(0), weighted_mean(chi, weights), weighted_mean(tuple(2 * t * c for t, c in zip(theta, chi)), weights)),
        (F(0), F(0), weighted_mean(tuple(c**2 for c in chi), weights)),
    )


def evaluate(coefficients, scale):
    eps = F(1, scale**2)
    return tuple(sum(eps**j * coefficients[j][i] for j in range(3)) for i in range(3))


def det(matrix):
    x, z, y = matrix
    return x * y - z**2


def ground_covariance_ratios(matrix):
    # The common positive scalar (2 sqrt(det P))^-1 cancels in the ratios.
    adjugate = (matrix[2], -matrix[1], matrix[0])
    return -adjugate[1] / adjugate[2], adjugate[0] / adjugate[2]


def check_orders():
    for first_difference, order, multiplier_power in ((0, 1, 0), (1, 3, 0), (2, 4, 1)):
        points = tuple(F(1 + j) for j in range(order + 1))
        change = tuple((-1)**(order - j) * comb(order, j) * u**multiplier_power
                       for j, u in enumerate(points))
        first = tuple(1 + increment / 100 for increment in change)
        second = tuple(1 - increment / 100 for increment in change)
        assert min(first + second) > 0 and sum(first) == sum(second)
        coefficients = material_coefficients(points, first), material_coefficients(points, second)
        assert all(coefficients[0][j] == coefficients[1][j] for j in range(first_difference))
        assert coefficients[0][first_difference] != coefficients[1][first_difference]
        for scale in (8, 16, 32, 64):
            p0, p1 = (evaluate(p, scale) for p in coefficients)
            assert det(p0) > 0 and det(p1) > 0
            a = ground_covariance_ratios(p0)
            b = ground_covariance_ratios(p1)
            norm = max(abs(x - y) for x, y in zip(a, b))
            assert norm > 0
            # Normalize by the first unmatched power and bound the tail.
            lead = max(abs(x - y) for x, y in zip(
                coefficients[0][first_difference], coefficients[1][first_difference]
            ))
            assert lead / 2 <= norm * scale**(2 * first_difference) <= 2 * lead
    print("Verified positive controls with each of the three first mismatch orders.")


def check_cutoff():
    for d in range(3):
        per_mode_power = 12 - 4 * d
        for level in range(8):
            radius = 2**level
            cone = sum((3 * (n - radius)**2 + 3 * (n - radius) + 1) * n**per_mode_power
                       for n in range(radius, 2 * radius))
            total = sum((24 * n**2 + 2) * n**per_mode_power for n in range(1, 2 * radius))
            assert radius**(15 - 4 * d) <= cone <= total <= 26 * (2 * radius)**(15 - 4 * d)
    print("Verified matching shell powers 15, 11 and 7.")


if __name__ == "__main__":
    check_orders()
    check_cutoff()
