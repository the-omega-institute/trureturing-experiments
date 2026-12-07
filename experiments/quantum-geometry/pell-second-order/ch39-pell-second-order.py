"""Exact charge-block and occupation checks for the finite volume constraint."""

from collections import Counter
from fractions import Fraction as F
from itertools import product


def transpose(matrix):
    return tuple(zip(*matrix))


def matmul(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, column)) for column in transpose(right))
        for row in left
    )


def add(left, right):
    return tuple(tuple(a + b for a, b in zip(x, y)) for x, y in zip(left, right))


def scale(factor, matrix):
    return tuple(tuple(factor * entry for entry in row) for row in matrix)


def blocks(upper_left, upper_right, lower_left, lower_right):
    return tuple(a + b for a, b in zip(upper_left, upper_right)) + tuple(
        a + b for a, b in zip(lower_left, lower_right)
    )


def check_charge_blocks():
    zero = ((0, 0), (0, 0))
    identity = ((1, 0), (0, 1))
    root = ((1, 0), (0, 2))
    root_inverse = ((1, 0), (0, F(1, 2)))
    root_derivative = scale(F(1, 2), root)
    inverse_derivative = scale(-1, matmul(matmul(root_inverse, root_derivative), root_inverse))
    frequency = matmul(root, root)
    connection = ((0, 2), (-2, 0))

    # The common factors of sqrt(2) cancel in the generator transformation.
    transform = blocks(root, root_inverse, root, scale(-1, root_inverse))
    inverse = scale(F(1, 2), blocks(root_inverse, root_inverse, root, scale(-1, root)))
    transform_derivative = blocks(
        root_derivative, inverse_derivative, root_derivative, scale(-1, inverse_derivative)
    )
    original_real = blocks(scale(-1, connection), zero, zero, scale(-1, connection))
    original_imag = blocks(zero, scale(-1, identity), scale(-1, matmul(frequency, frequency)), zero)
    transformed_real = matmul(add(transform_derivative, matmul(transform, original_real)), inverse)
    transformed_imag = matmul(matmul(transform, original_imag), inverse)

    covariant_derivative = add(
        root_derivative, add(matmul(connection, root), scale(-1, matmul(root, connection)))
    )
    assert covariant_derivative == transpose(covariant_derivative)
    rate = matmul(covariant_derivative, root_inverse)
    diagonal = scale(F(1, 2), add(rate, scale(-1, transpose(rate))))
    cross = scale(F(1, 2), add(rate, transpose(rate)))
    ordinary_diagonal = add(diagonal, scale(-1, connection))
    assert diagonal == ((0, F(-1, 2)), (F(1, 2), 0))
    assert cross == ((F(1, 2), F(3, 2)), (F(3, 2), F(1, 2)))
    assert transformed_real == blocks(ordinary_diagonal, cross, cross, ordinary_diagonal)
    assert transformed_imag == blocks(scale(-1, frequency), zero, zero, frequency)

    signature = blocks(identity, zero, zero, scale(-1, identity))
    zero4 = blocks(zero, zero, zero, zero)
    assert scale(F(1, 2), matmul(matmul(transpose(transform), signature), transform)) == blocks(
        zero, identity, identity, zero
    )
    assert add(matmul(transpose(transformed_real), signature), matmul(signature, transformed_real)) == zero4
    assert matmul(transpose(transformed_imag), signature) == matmul(signature, transformed_imag)


def weight(state):
    return 2 * sum(state[:2]) + sum(state[2:])


def zero_momentum(state):
    parent = state[0] - state[1]
    return parent + state[2] - state[3] == parent + state[4] - state[5] == 0


def move(state, changes):
    target = list(state)
    for index, change in changes:
        target[index] += change
    return tuple(target)


def check_occupation_graph():
    states = {
        state for state in product(range(6), repeat=6)
        if 1 <= sum(state) <= 5 and zero_momentum(state)
    }
    assert Counter(map(weight, states)) == {2: 2, 4: 6, 6: 6, 8: 3}
    # Signed square-root weights are equal precisely at equal sign and weight.
    signed_weights = {(sign, value) for sign in (-1, 1) for value in map(weight, states)}
    assert 0 not in {value for _, value in signed_weights}
    assert len({sign * value for sign, value in signed_weights}) == 8
    for state, indices, direction in product(states, ((0, 1), (2, 3), (4, 5)), (-1, 1)):
        target = move(state, [(i, direction) for i in indices])
        if target in states:
            assert weight(target) - weight(state) == direction * (4 if indices == (0, 1) else 2)

    pair = (1, 1, 0, 0, 0, 0)
    plus_conversion = ((0, -1), (2, 1), (4, 1))
    minus_conversion = ((1, -1), (3, 1), (5, 1))
    plus = move(pair, plus_conversion)
    minus = move(pair, minus_conversion)
    both = move(plus, minus_conversion)
    expected = {frozenset(edge) for edge in ((pair, plus), (pair, minus), (plus, both), (minus, both))}
    edges = set()
    for state, changes in product(
        (n for n in states if weight(n) == 4), (plus_conversion, minus_conversion)
    ):
        target = move(state, changes)
        if target in states:
            assert weight(target) == 4
            ladder_squared = 1
            for index, change in changes:
                ladder_squared *= state[index] + (change == 1)
            assert ladder_squared == 1
            edges.add(frozenset((state, target)))
    assert edges == expected
    # M_P² V_0 = 1 and c_2 = 13/12 in this fixture.
    b = 1 / (18 * (F(2, 3) + F(13, 12)))
    assert F(9, 16**2 * 2 * 4) / b == F(567, 4096)


if __name__ == "__main__":
    check_charge_blocks()
    check_occupation_graph()
    print("Exact charge, sign mixing, 17 occupations and the resonant conversion square verified.")
