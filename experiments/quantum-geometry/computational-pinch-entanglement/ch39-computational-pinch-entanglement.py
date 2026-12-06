"""Exact spin–side comparison for two specimen pinching bases."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


prior = run_path(str(
    Path(__file__).resolve().parent.parent / "whitening-entanglement" / "ch39-whitening-entanglement.py"
))
A, U, I2, ZERO = (prior[name] for name in ("A", "U", "I2", "ZERO"))
blocks, conjugate, multiply, scale, plus, subtract, path_partial_transpose = (
    prior[name] for name in (
        "blocks", "conjugate", "multiply", "scale", "plus", "subtract", "path_partial_transpose"
    )
)
psd2, det2 = (prior[name] for name in ("psd2", "det2"))
B = conjugate(U, A)
PATH_SWAP = blocks(ZERO, I2, I2, ZERO)
CONTROLLED_U = blocks(I2, ZERO, ZERO, U)
PATH_HADAMARD = blocks(I2, I2, I2, scale(-1, I2))
WALSH_8 = tuple(tuple((-1) ** ((row & column).bit_count() % 2) for column in range(8))
                for row in range(8))
SPECIMEN_SIDE = tuple(product(range(2), range(4), range(2)))


def controlled_state(side_state, visibility=1):
    off_diagonal = scale(visibility, multiply(side_state, U))
    return scale(Q(1, 2), blocks(
        side_state, off_diagonal, multiply(U, scale(visibility, side_state)),
        conjugate(U, side_state),
    ))


def full_specimen_pinching(matrix, eta):
    """Transform from product Walsh to computational coordinates and back."""
    walsh_on_specimen = tuple(
        tuple(WALSH_8[4 * spin + spectator][4 * other_spin + other_spectator] if side == other_side else 0
              for other_spin, other_spectator, other_side in SPECIMEN_SIDE)
        for spin, spectator, side in SPECIMEN_SIDE
    )
    computational = scale(Q(1, 8), conjugate(walsh_on_specimen, matrix))
    pinched = tuple(
        tuple(entry if i // 2 == j // 2 else (1 - eta) * entry
              for j, entry in enumerate(row))
        for i, row in enumerate(computational)
    )
    return scale(Q(1, 8), conjugate(walsh_on_specimen, pinched))


def attach_spectator(spin_side, spectator):
    return tuple(
        tuple(spin_side[2 * spin + side][2 * other_spin + other_side]
              * spectator[spectator_index][other_spectator]
              for other_spin, other_spectator, other_side in SPECIMEN_SIDE)
        for spin, spectator_index, side in SPECIMEN_SIDE
    )


def trace_spectator(matrix):
    return tuple(
        tuple(sum(matrix[8 * (i // 2) + 2 * j + i % 2][8 * (k // 2) + 2 * j + k % 2]
                  for j in range(4)) for k in range(4))
        for i in range(4)
    )


def verify_coherent():
    spectator_vector = (1, 2, 0, 0)
    spectator = tuple(tuple(Q(i * j, 5) for j in spectator_vector) for i in spectator_vector)
    prepared = controlled_state(A)
    for eta in (Q(0), Q(1, 2), Q(2, 3), Q(9, 10), Q(1)):
        visibility = 1 - eta
        swap_weight = eta / 2
        averaged_side = plus(scale(1 - swap_weight, A), scale(swap_weight, B))
        swap_mixture = plus(scale(1 - swap_weight, prepared),
                            scale(swap_weight, conjugate(PATH_SWAP, prepared)))
        full_output = full_specimen_pinching(attach_spectator(prepared, spectator), eta)
        assert trace_spectator(full_output) == swap_mixture == controlled_state(averaged_side)

        diagonalized = conjugate(
            PATH_HADAMARD, conjugate(CONTROLLED_U, path_partial_transpose(swap_mixture))
        )
        difference = subtract(averaged_side, conjugate(U, averaged_side))
        assert difference == scale(visibility, subtract(A, B))
        assert diagonalized == blocks(plus(A, B), ZERO, ZERO, difference)
        negative_eigenvalue = -visibility / 5
        minus_vector = ((1,), (-1,))
        assert multiply(scale(Q(1, 2), difference), minus_vector) == scale(negative_eigenvalue, minus_vector)
        assert (negative_eigenvalue < 0) == (eta < 1)

    eta = Q(2, 3)
    control_pinched = controlled_state(A, 1 - eta)
    plus_block = plus(A, scale(1 - eta, B))
    minus_block = subtract(A, scale(1 - eta, B))
    assert conjugate(
        PATH_HADAMARD, conjugate(CONTROLLED_U, path_partial_transpose(control_pinched))
    ) == blocks(plus_block, ZERO, ZERO, minus_block)
    assert psd2(plus_block) and psd2(minus_block) and det2(minus_block) == 0
    print("At eta=2/3 the computational-pinched probe has PT eigenvalue -1/15.")
    print("At the same strength the Walsh-control-pinched probe is PPT with a zero eigenvalue.")


def verify_classical():
    eta = Q(2, 3)
    for label in range(8):
        side_state = A if label < 4 else B
        input_matrix = tuple(
            tuple(side_state[i % 2][j % 2] if i // 2 == j // 2 == label else 0 for j in range(16))
            for i in range(16)
        )
        expected = tuple(
            tuple(((1 - eta) * (i // 2 == label) + eta / 8) * side_state[i % 2][j % 2]
                  if i // 2 == j // 2 else 0 for j in range(16))
            for i in range(16)
        )
        assert full_specimen_pinching(input_matrix, eta) == expected
    assert prior["verify_whitener"](eta, B) == Q(8, 45)
    print("Full computational pinching gives all 8 classical inputs and whitening success 8/45.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the exact replay with Python assertions enabled.")
    verify_coherent()
    verify_classical()
