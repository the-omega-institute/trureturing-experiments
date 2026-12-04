"""Check the registered bilateral actions for generic right continuation."""

from collections import deque
from fractions import Fraction
from itertools import product


UNIT = (1, 0, 0, 0)
BASIS = [tuple(int(i == j) for i in range(4)) for j in range(4)]


def multiply(first, second):
    a, b, c, d = first
    e, f, g, h = second
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conjugate(vector):
    return vector[0], *(-entry for entry in vector[1:])


def action_closure(generators):
    actions = {(UNIT, UNIT)}
    frontier = deque(actions)
    while frontier:
        present = frontier.popleft()
        for step in generators:
            left, right = (multiply(factor, old) for factor, old in zip(step, present, strict=True))
            if next(entry for entry in left if entry) < 0:
                left = tuple(-entry for entry in left)
                right = tuple(-entry for entry in right)
            action = left, right
            if action not in actions:
                actions.add(action)
                frontier.append(action)
    return actions


def transpose(matrix):
    return tuple(zip(*matrix, strict=True))


def matrix_product(first, second):
    columns = transpose(second)
    return tuple(tuple(sum(a*b for a, b in zip(row, column, strict=True)) for column in columns)
                 for row in first)


def doubled_matrix(action):
    left, right = action
    columns = [multiply(multiply(left, axis), conjugate(right)) for axis in BASIS]
    rows = tuple(tuple(2*entry for entry in row) for row in zip(*columns, strict=True))
    assert all(entry.denominator == 1 for row in rows for entry in row)
    return tuple(tuple(int(entry) for entry in row) for row in rows)


def has_scalar_symmetric_part(matrix):
    return all(matrix[i][j] + matrix[j][i] == (2*matrix[0][0] if i == j else 0)
               for i, j in product(range(4), repeat=2))


def verify():
    trigrams = [tuple(Fraction(entry, 2) for entry in (1, *signs))
                for signs in product((-1, 1), repeat=3)]
    gates = list(product(trigrams, repeat=2))
    actions = action_closure(gates)
    last_leg_inverses = [transpose(doubled_matrix(gate)) for gate in gates]
    assert len(last_leg_inverses) == 64
    assert not any(map(has_scalar_symmetric_part, last_leg_inverses))

    non_scalar = 0
    nonzero_skew_parts = []
    for action in actions:
        matrix = doubled_matrix(action)
        if not has_scalar_symmetric_part(matrix):
            non_scalar += 1
            continue
        skew = tuple(tuple(matrix[i][j] - (matrix[0][0] if i == j else 0) for j in range(4))
                     for i in range(4))
        if any(map(any, skew)):
            nonzero_skew_parts.append(skew)

    assert (len(actions), non_scalar, len(nonzero_skew_parts)) == (288, 242, 44)
    for inverse, skew in product(last_leg_inverses, nonzero_skew_parts):
        assert matrix_product(transpose(inverse), skew) != matrix_product(skew, inverse)
    print("Verified 288 signed actions and 2,816 noncentral scalar-symmetric pair checks.")


if __name__ == "__main__":
    verify()
