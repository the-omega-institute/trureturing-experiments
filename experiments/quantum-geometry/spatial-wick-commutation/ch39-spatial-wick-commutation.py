#!/usr/bin/env python3
"""Exact fixed-harmonic controls for the material generator commutator."""

from fractions import Fraction


X, Y, XZ = (1, 0, 0), (0, 1, 0), (1, 0, 1)
ROOTS = (Fraction(1), Fraction(3, 2), Fraction(2))
FREQUENCIES = ((0, 0, 0), X, (-1, 0, 0), Y, (0, -1, 0))
G = {(0, 0, 0): 2, X: Fraction(1, 2), (-1, 0, 0): Fraction(1, 2)}
H = {(0, 0, 0): 3, Y: Fraction(1, 2), (0, -1, 0): Fraction(1, 2)}
HARMONIC = (1, 1, 0)


def subtract(left, right):
    return tuple(a - b for a, b in zip(left, right))


def squared_length(vector):
    return sum(value**2 for value in vector)


def symbol(vector):
    x, y, _ = vector
    return (x**2 + y**2) * squared_length(vector)**2


def symbol_gradient(vector):
    x, y, z = vector
    full_square = squared_length(vector)
    horizontal_square = x**2 + y**2
    return (2 * x * full_square**2 + 4 * x * horizontal_square * full_square,
            2 * y * full_square**2 + 4 * y * horizontal_square * full_square,
            4 * z * horizontal_square * full_square)


def gram(left_epsilon, right_epsilon):
    left = tuple((1, root - left_epsilon / root) for root in ROOTS)
    right = tuple((1, root - right_epsilon / root) for root in ROOTS)
    return tuple(tuple(Fraction(sum(a[i] * b[j] for a, b in zip(left, right)), 3) for j in range(2))
                 for i in range(2))


def multiply(left, right):
    return tuple(tuple(sum(left[i][k] * right[k][j] for k in range(2)) for j in range(2))
                 for i in range(2))


def j_times(matrix):
    return matrix[1], tuple(-entry for entry in matrix[0])


def check_direction(direction):
    gram_zero = gram(Fraction(0), Fraction(0))
    determinant = gram_zero[0][0] * gram_zero[1][1] - gram_zero[0][1] * gram_zero[1][0]
    assert determinant == Fraction(1, 6)
    weights = {
        p: (G.get(p, 0) * H.get(subtract(HARMONIC, p), 0)
            - H.get(p, 0) * G.get(subtract(HARMONIC, p), 0))
        for p in FREQUENCIES
    }
    assert sum(weights.values()) == 0
    moment = tuple(sum(p[i] * weight for p, weight in weights.items()) for i in range(3))
    assert moment == (Fraction(1, 4), Fraction(-1, 4), 0)
    leading = determinant * sum(a * b for a, b in zip(symbol_gradient(direction), moment))
    assert leading != 0
    for scale in (8, 16, 32, 64, 128):
        k = tuple(scale * value for value in direction)
        last = subtract(k, HARMONIC)
        eps_k = Fraction(1, squared_length(k))
        eps_last = Fraction(1, squared_length(last))
        result = [[0, 0], [0, 0]]
        for harmonic, weight in weights.items():
            middle = subtract(k, harmonic)
            eps_middle = Fraction(1, squared_length(middle))
            product = multiply(j_times(gram(eps_k, eps_middle)), j_times(gram(eps_middle, eps_last)))
            for i in range(2):
                for j in range(2):
                    result[i][j] += weight * symbol(middle) * product[i][j]
        for i in range(2):
            for j in range(2):
                expected = leading if i == j else 0
                assert abs(result[i][j] / scale**5 - expected) < Fraction(150, scale)
        assert result[0][0] * leading > 0


if __name__ == '__main__':
    assert tuple(symbol_gradient(direction) for direction in (X, Y, XZ)) == (
        (6, 0, 0), (0, 6, 0), (16, 0, 8)
    )
    for retained_direction in (X, Y, XZ):
        check_direction(retained_direction)
    print('three independent gradients and exact fixed-harmonic leading terms verified')
