"""Exact checks of the shared-clock minimum with a four-dimensional spectator."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

previous_path = (
    Path(__file__).resolve().parent.parent
    / "shared-null-holonomy-clock"
    / "ch39-shared-null-holonomy-clock.py"
)
previous = run_path(str(previous_path))
Gaussian = previous["Gaussian"]
adjoint = previous["adjoint"]
hermitian = previous["hermitian"]
inverse_det_one = previous["inverse_det_one"]
norm_parameter = previous["norm_parameter"]
small_congruence = previous["congruence"]
shear = previous["shear"]

ZERO = Gaussian()
ONE = Gaussian(Q(1))
DIM = 4


def identity(size):
    return tuple(tuple(ONE if i == j else ZERO for j in range(size)) for i in range(size))


def multiply(left, right):
    return tuple(
        tuple(sum((a * b for a, b in zip(row, column)), ZERO) for column in zip(*right))
        for row in left
    )


def subtract(left, right):
    return tuple(
        tuple(a - b for a, b in zip(row, other))
        for row, other in zip(left, right)
    )


def scale(matrix, factor):
    return tuple(tuple(entry.scale(factor) for entry in row) for row in matrix)


def tensor(left, right):
    return tuple(
        tuple(a * b for a in left_row for b in right_row)
        for left_row in left
        for right_row in right
    )


def block_matrix(top, off_diagonal, bottom):
    return tuple(
        lrow + rrow for lrow, rrow in zip(top, off_diagonal)
    ) + tuple(
        lrow + rrow for lrow, rrow in zip(adjoint(off_diagonal), bottom)
    )


def returned_form(spin, form):
    inverse = tensor(inverse_det_one(spin), identity(DIM))
    return multiply(adjoint(inverse), multiply(form, inverse))


def compress(form, vector):
    # The spectator vector need not be unit length because the quotient is scale-free.
    column = tuple((entry,) for entry in vector)
    inclusion = tensor(identity(2), column)
    return multiply(adjoint(inclusion), multiply(form, inclusion))


def check_positive_blocks(spectator, off_diagonal, form):
    # G acts as I on C's support, so the Schur complement is 2G - 2C†C.
    assert multiply(spectator, off_diagonal) == off_diagonal
    upper = scale(spectator, Q(1, 2))
    bottom = scale(spectator, Q(2))
    schur = subtract(bottom, scale(multiply(adjoint(off_diagonal), off_diagonal), Q(2)))
    expected_schur = tuple(
        tuple(Gaussian(Q(32, 25)) if i == j and i < 2
              else bottom[i][j] for j in range(DIM))
        for i in range(DIM)
    )
    assert schur == expected_schur
    for block in (upper, schur):
        assert block == adjoint(block)
        # In this fixture every nonzero off-diagonal entry is purely real.
        for i, row in enumerate(block):
            assert row[i].real > sum(abs(entry.real) for j, entry in enumerate(row) if j != i)
            assert all(entry.imag == 0 for entry in row)
    lower = tuple(
        row_left + row_right
        for row_left, row_right in zip(scale(adjoint(off_diagonal), Q(2)), identity(DIM))
    )
    upper_identity = tuple(row + (ZERO,) * DIM for row in identity(DIM))
    factor = upper_identity + lower
    blocks = block_matrix(upper, scale(off_diagonal, Q(0)), schur)
    assert multiply(factor, multiply(blocks, adjoint(factor))) == form


def check_product_optimum(spins, spin_form, spectator, bound):
    form = tensor(spin_form, spectator)
    spin_inverse = hermitian(Q(2), ZERO, Q(1, 2))
    full_identity = identity(2 * DIM)
    for spin in spins:
        returned = returned_form(spin, form)
        spin_return = small_congruence(adjoint(inverse_det_one(spin)), spin_form)
        relative = tensor(multiply(spin_inverse, spin_return), identity(DIM))
        assert multiply(form, relative) == returned
        above = subtract(relative, scale(full_identity, Q(4)))
        below = subtract(relative, scale(full_identity, Q(1, 4)))
        assert relative != scale(full_identity, Q(1, 4))
        assert multiply(above, below) == scale(full_identity, Q(0))
        assert norm_parameter(spin, spin_form) == bound

    print("The product clock attains full eight-dimensional defect 3 for both loops.")


def check_hidden_block(spins, spectator, bound):
    strength = Gaussian(Q(0), Q(3, 5))
    off_diagonal = (
        (ZERO, strength, ZERO, ZERO),
        (strength.conjugate(), ZERO, ZERO, ZERO),
        (ZERO,) * DIM,
        (ZERO,) * DIM,
    )
    form = block_matrix(scale(spectator, Q(1, 2)), off_diagonal, scale(spectator, Q(2)))
    check_positive_blocks(spectator, off_diagonal, form)
    assert off_diagonal != scale(off_diagonal, Q(0))
    for ray in (*identity(DIM), (ONE, ONE, ZERO, ZERO), (ONE, ONE, ONE, ONE)):
        compression = compress(form, ray)
        assert compression[0][1] == ZERO
        assert all(norm_parameter(spin, compression) == bound for spin in spins)

    ray = (ONE, Gaussian(Q(0), Q(1)), ZERO, ZERO)
    compression = scale(compress(form, ray), Q(1, 2))
    assert compression[0][1] == Gaussian(Q(-3, 5))
    assert all(norm_parameter(spin, compression) == Q(225, 64) > bound for spin in spins)
    for spin in spins:
        assert scale(compress(returned_form(spin, form), ray), Q(1, 2)) == (
            small_congruence(adjoint(inverse_det_one(spin)), compression)
        )
    print("A complex spectator ray detects q = 225/64 in a clock that passes the real-ray checks.")


def main():
    a = Gaussian(Q(9, 5), Q(12, 5))
    b = Gaussian(Q(9, 20), Q(12, 20))
    spins = (shear(a), adjoint(shear(b.conjugate())))
    spin_form = hermitian(Q(1, 2), ZERO, Q(2))
    bound = Q(9, 4)
    correlation = Gaussian(Q(1, 4))
    spectator = (
        (ONE, ZERO, ZERO, ZERO),
        (ZERO, ONE, ZERO, ZERO),
        (ZERO, ZERO, Gaussian(Q(2)), correlation),
        (ZERO, ZERO, correlation, Gaussian(Q(3))),
    )
    check_product_optimum(spins, spin_form, spectator, bound)
    check_hidden_block(spins, spectator, bound)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
