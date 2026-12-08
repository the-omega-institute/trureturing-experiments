"""Replay two- and three-rebit obstructions to local tomography of a Klein64 beat."""

from fractions import Fraction
from functools import reduce
from itertools import product


IDENTITY = ((1, 0), (0, 1))
X = ((0, 1), (1, 0))
Z = ((1, 0), (0, -1))
J = ((0, -1), (1, 0))


def scale(factor, matrix):
    return tuple(tuple(factor * entry for entry in row) for row in matrix)


def add(left, right):
    return tuple(
        tuple(a + b for a, b in zip(left_row, right_row, strict=True))
        for left_row, right_row in zip(left, right, strict=True)
    )


def tensor(left, right):
    return tuple(
        tuple(a * b for a in left_row for b in right_row)
        for left_row in left
        for right_row in right
    )


def multiply(left, right):
    columns = tuple(zip(*right, strict=True))
    return tuple(
        tuple(
            sum(a * b for a, b in zip(row, column, strict=True))
            for column in columns
        )
        for row in left
    )


def diagonal(matrix):
    return tuple(row[i] for i, row in enumerate(matrix))


def trace(matrix):
    return sum(diagonal(matrix))


def projection(identity, involution, sign=1):
    return scale(Fraction(1, 2), add(identity, scale(sign, involution)))


def verify_projector(matrix):
    # A symmetric idempotent is its own Gram factor.
    assert matrix == tuple(zip(*matrix, strict=True))
    assert multiply(matrix, matrix) == matrix


def next_frame(state, retention):
    retained = tuple(
        tuple(value if i == j else retention * value for j, value in enumerate(row))
        for i, row in enumerate(state)
    )
    assert retained == tuple(zip(*retained, strict=True))
    squared = multiply(retained, retained)
    normalization = trace(squared)
    assert normalization > 0
    normalized = scale(1 / normalization, squared)
    assert trace(normalized) == 1
    assert normalized == tuple(zip(*normalized, strict=True))
    return normalized


def verify_witnesses(states, observable, sites):
    minus, plus = states
    assert trace(minus) == trace(plus) == 1
    assert diagonal(minus) == diagonal(plus) == (Fraction(1, 2**sites),) * 2**sites

    readouts = 0
    for factors in product((IDENTITY, X, Z), repeat=sites):
        word = reduce(tensor, factors)
        assert trace(multiply(minus, word)) == trace(multiply(plus, word))
        readouts += 1
    assert readouts == 3**sites

    zero_outputs = tuple(next_frame(state, Fraction(0)) for state in states)
    mixed = scale(Fraction(1, 2**sites), reduce(tensor, (IDENTITY,) * sites))
    assert zero_outputs == (mixed, mixed)

    retentions = sorted({Fraction(i, d) for d in range(1, 13) for i in range(d + 1)})
    for c in retentions:
        expected = c**2 / (2 + c**2)
        actual = tuple(trace(multiply(next_frame(state, c), observable)) for state in states)
        assert actual == (-expected, expected)
    half = tuple(
        trace(multiply(next_frame(state, Fraction(1, 2)), observable))
        for state in states
    )
    assert half == (Fraction(-1, 9), Fraction(1, 9))
    print(f"{sites} rebits | {readouts} matching input moments | {len(retentions)} rational retentions")
    print(f"  c = 0 gives identical states. c = 1/2 gives {half[0]}, {half[1]} and gap {half[1] - half[0]}.")


def main():
    identity_two = tensor(IDENTITY, IDENTITY)
    # The one-site Y is iJ, so the real two-site word YY is -J tensor J.
    yy = scale(-1, tensor(J, J))
    xx_projection = projection(identity_two, tensor(X, X))
    yy_projections = tuple(projection(identity_two, yy, sign) for sign in (1, -1))
    for projector in (xx_projection, *yy_projections):
        verify_projector(projector)
    two = tuple(
        scale(Fraction(1, 4), add(xx_projection, projector))
        for projector in yy_projections
    )
    verify_witnesses(two, tensor(Z, Z), 2)

    three = []
    for sign in (-1, 1):
        selected = projection(IDENTITY, Z, sign)
        other = projection(IDENTITY, Z, -sign)
        selected_yy = tensor(yy_projections[0], selected)
        other_block = tensor(identity_two, other)
        verify_projector(selected_yy)
        verify_projector(other_block)
        density = scale(Fraction(1, 8), add(scale(2, selected_yy), other_block))
        literal = scale(
            Fraction(1, 8), add(tensor(identity_two, IDENTITY), tensor(yy, selected))
        )
        assert density == literal
        three.append(density)
    verify_witnesses(three, tensor(identity_two, Z), 3)
    print("All exact projector, tomography and normalized-frame checks passed.")


if __name__ == "__main__":
    main()
