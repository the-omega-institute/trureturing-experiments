#!/usr/bin/env python3
"""Exact finite covariance tradeoff for an indefinite localized quadratic."""

from fractions import Fraction


J = ((0, 0, 1, 0), (0, 0, 0, 1), (-1, 0, 0, 0), (0, -1, 0, 0))
WEIGHTS = (2, 5, 2, 5)
GROUND = tuple(tuple(Fraction(int(i == j), 2) for j in range(4)) for i in range(4))
W = tuple(tuple(WEIGHTS[i] if i == j else 0 for j in range(4)) for i in range(4))
G = ((1, 1, 0, 0), (1, -2, 0, 0), (0, 0, 1, -1), (0, 0, -1, -2))


def add(left, right, scale=1):
    return tuple(tuple(a + scale * b for a, b in zip(row, other_row))
                 for row, other_row in zip(left, right))


def multiply(left, right):
    columns = tuple(zip(*right))
    return tuple(tuple(sum(a * b for a, b in zip(row, column)) for column in columns)
                 for row in left)


def trace_pair(left, right):
    return sum(left[i][j] * right[j][i] for i in range(4) for j in range(4))


def split(matrix):
    conjugate = multiply(J, multiply(matrix, J))
    return tuple(tuple(tuple(Fraction(a + sign * b, 2) for a, b in zip(row, other_row))
                       for row, other_row in zip(matrix, conjugate))
                 for sign in (-1, 1))


def variance(matrix, covariance):
    product = multiply(matrix, covariance)
    commutator_form = multiply(matrix, J)
    return 2 * trace_pair(product, product) + Fraction(trace_pair(commutator_form, commutator_form), 2)


def check_covariance(covariance):
    deviation = add(covariance, GROUND, -1)
    normal, anomalous = split(deviation)
    number, pair = split(G)
    localized_ground_variance = variance(G, GROUND)
    uniform_variance = variance(W, covariance)
    ground_pair_norm_sq = trace_pair(pair, pair)
    deviation_weighted_norm_sq = sum(
        WEIGHTS[i] * WEIGHTS[j] * deviation[i][j] ** 2 for i in range(4) for j in range(4)
    )
    uniform_linear = 2 * sum(WEIGHTS[i] ** 2 * normal[i][i] for i in range(4))
    assert localized_ground_variance == ground_pair_norm_sq == 4
    assert uniform_linear >= 0
    assert uniform_variance == 2 * deviation_weighted_norm_sq + uniform_linear
    assert multiply(normal, J) == multiply(J, normal)
    assert multiply(anomalous, J) == add(((0, 0, 0, 0),) * 4, multiply(J, anomalous), -1)

    even_linear = 2 * trace_pair(multiply(G, G), normal)
    mixing = add(multiply(number, pair), multiply(pair, number))
    odd_linear = 2 * trace_pair(mixing, anomalous)
    product = multiply(G, deviation)
    quadratic = 2 * trace_pair(product, product)
    assert even_linear >= 0
    assert variance(G, covariance) == localized_ground_variance + even_linear + odd_linear + quadratic

    normalized_matrix_norm_sq = sum(
        Fraction(G[i][j] ** 2, WEIGHTS[i] * WEIGHTS[j]) for i in range(4) for j in range(4)
    )
    normalized_mixing_norm_sq = sum(
        mixing[i][j] ** 2 / (WEIGHTS[i] * WEIGHTS[j]) for i in range(4) for j in range(4)
    )
    assert odd_linear**2 <= 4 * normalized_mixing_norm_sq * deviation_weighted_norm_sq
    assert abs(quadratic) <= 2 * normalized_matrix_norm_sq * deviation_weighted_norm_sq
    return uniform_variance, even_linear, odd_linear, quadratic


def pure_covariance(shear):
    # The map is diag(L, L^-T) with L=[[1,shear],[0,1]].
    blocks = ((1 + shear**2, shear, 0, 0), (shear, 1, 0, 0),
              (0, 0, 1, -shear), (0, 0, -shear, 1 + shear**2))
    covariance = tuple(tuple(Fraction(entry, 2) for entry in row) for row in blocks)
    assert multiply(covariance, multiply(J, covariance)) == tuple(
        tuple(Fraction(entry, 4) for entry in row) for row in J
    )
    return covariance


if __name__ == '__main__':
    assert check_covariance(pure_covariance(1)) == (Fraction(127, 2), 7, -4, Fraction(-3, 2))
    noise = (1, -2, 1, 3)
    for shear in (-2, -1, 0, 1, 2):
        for amount in (Fraction(0), Fraction(1, 8), Fraction(1, 3)):
            classical_covariance = tuple(tuple(amount * a * b for b in noise) for a in noise)
            check_covariance(add(pure_covariance(shear), classical_covariance))
    print('15 correlated Gaussian variance controls and both exact error bounds verified')
