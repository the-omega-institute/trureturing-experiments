"""Replay controlled SU(2) pinching by exact conjugation and partial trace."""

from fractions import Fraction
from itertools import product
import json


ZERO = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))


def add(left, right):
    return (left[0] + right[0], left[1] + right[1])


def multiply(left, right):
    a, b = left
    c, d = right
    return (a*c - b*d, a*d + b*c)


def gaussian_sum(values):
    total = ZERO
    for value in values:
        total = add(total, value)
    return total


def matrix(size, entry):
    return tuple(tuple(entry(i, j) for j in range(size)) for i in range(size))


def unit(size, row, col, value=ONE):
    return matrix(size, lambda i, j: value if (i, j) == (row, col) else ZERO)


def identity(size):
    return matrix(size, lambda i, j: ONE if i == j else ZERO)


def adjoint(mat):
    return matrix(len(mat), lambda i, j: (mat[j][i][0], -mat[j][i][1]))


def matmul(left, right):
    size = len(left)
    return matrix(size, lambda i, j: gaussian_sum(
        multiply(left[i][k], right[k][j]) for k in range(size)
    ))


def tensor_with_qubit(retained, spectator):
    return matrix(8, lambda i, j: multiply(
        retained[i // 2][j // 2], spectator[i % 2][j % 2]
    ))


def trace_spectator(joint):
    return matrix(4, lambda i, j: add(joint[2*i][2*j], joint[2*i + 1][2*j + 1]))


def trace_retained(joint):
    return matrix(2, lambda a, b: gaussian_sum(joint[2*i + a][2*i + b] for i in range(4)))


def su2(row):
    a, b, c, d = row
    return (((a, d), (c, b)), ((-c, b), (a, -d)))


def verify(u, v, expected_eta, expected_born):
    assert 3*u*u + v*v == 4
    assert u*u == expected_eta
    eta = expected_eta
    offset = (v - u) / 4
    rows = tuple(tuple(offset + (u if i == j else 0) for j in range(4)) for i in range(4))
    blocks = tuple(su2(row) for row in rows)
    for block in blocks:
        assert matmul(adjoint(block), block) == identity(2)
        diagonal = multiply(block[0][0], block[1][1])
        off_diagonal = multiply(block[0][1], block[1][0])
        assert diagonal == add(ONE, off_diagonal)  # det(block) = 1

    controlled = matrix(8, lambda i, j: (
        blocks[i // 2][i % 2][j % 2] if i // 2 == j // 2 else ZERO
    ))
    inverse = adjoint(controlled)
    assert matmul(inverse, controlled) == matmul(controlled, inverse) == identity(8)

    half = (Fraction(1, 2), Fraction(0))
    mixed = matrix(2, lambda a, b: half if a == b else ZERO)
    retained_outputs = {}
    for i, j in product(range(4), repeat=2):
        joint_in = tensor_with_qubit(unit(4, i, j), mixed)
        joint_out = matmul(matmul(controlled, joint_in), inverse)
        retained_out = trace_spectator(joint_out)
        assert retained_out == unit(4, i, j, ONE if i == j else (1 - eta, Fraction(0)))
        assert trace_retained(joint_out) == (mixed if i == j else matrix(2, lambda a, b: ZERO))
        assert matmul(matmul(inverse, joint_out), controlled) == joint_in
        retained_outputs[i, j] = retained_out

    pure_joint_in = tensor_with_qubit(unit(4, 0, 2), unit(2, 0, 0))
    pure_out = trace_spectator(matmul(matmul(controlled, pure_joint_in), inverse))
    pure_coefficient = (1 - eta, Fraction(-15, 49))
    assert pure_out == unit(4, 0, 2, pure_coefficient)
    assert pure_out != retained_outputs[0, 2]

    # Prepare and test (|00> + |01>)/sqrt(2) using exact density matrices.
    born = gaussian_sum(
        multiply((Fraction(1, 4), Fraction(0)), retained_outputs[i, j][a][b])
        for i, j, a, b in product(range(2), repeat=4)
    )
    assert born == (expected_born, Fraction(0))
    return {
        "eta": str(eta),
        "u": str(u),
        "v": str(v),
        "quaternion_diagonal": str(u + offset),
        "quaternion_off_diagonal": str(offset),
        "su2_blocks_checked": len(blocks),
        "matrix_units_checked": len(retained_outputs),
        "off_diagonal_multiplier": str(1 - eta),
        "balanced_projection_probability": str(born[0]),
        "pure_0_E02_multiplier_real_imag": [str(part) for part in pure_coefficient],
    }


if __name__ == "__main__":
    cases = (
        (Fraction(3, 7), Fraction(13, 7), Fraction(9, 49), Fraction(89, 98)),
        (Fraction(5, 7), Fraction(11, 7), Fraction(25, 49), Fraction(73, 98)),
    )
    print(json.dumps([verify(*case) for case in cases], indent=2))
