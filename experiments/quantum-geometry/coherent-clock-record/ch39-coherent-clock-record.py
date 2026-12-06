"""Exact controlled-unitary channels and the Walsh whitening threshold."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

SIDE_0 = ((Q(4, 5), Q(1, 5)), (Q(1, 5), Q(1, 5)))
SIDE_1 = ((Q(4, 5), Q(-1, 5)), (Q(-1, 5), Q(1, 5)))
IDENTITY = ((1, 0), (0, 1))
Z = ((1, 0), (0, -1))
ROTATION_NUMERATOR = ((3, 2), (-2, 3))


def multiply(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, column)) for column in zip(*right))
        for row in left
    )


def transpose(matrix):
    return tuple(zip(*matrix))


def tensor(left, right):
    return tuple(
        tuple(a * b for a in left_row for b in right_row)
        for left_row in left for right_row in right
    )


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def scalar_multiply(value, matrix):
    return tuple(tuple(value * x for x in row) for row in matrix)


def determinant(matrix):
    return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]


def relative_trace_excess(left, right):
    (a, b), (c, d) = left
    inverse = scalar_multiply(1 / determinant(left), ((d, -b), (-c, a)))
    assert determinant(left) == determinant(right)
    return trace(multiply(inverse, right)) - 2


def control_numerator(relative):
    zeros = ((0, 0), (0, 0))
    return tuple(row + zero for row, zero in zip(IDENTITY, zeros)) + tuple(
        zero + row for row, zero in zip(relative, zeros)
    )


def controlled_channel(relative, normalizer_squared, specimen):
    # Clear the square roots for the full joint matrix, then retain each
    # spin block with the square of its positive denominator.
    numerator = control_numerator(relative)
    gram = multiply(transpose(numerator), numerator)
    expected = ((1, 0, 0, 0), (0, 1, 0, 0),
                (0, 0, normalizer_squared, 0), (0, 0, 0, normalizer_squared))
    assert gram == expected
    joint = multiply(numerator, multiply(tensor(specimen, SIDE_0), transpose(numerator)))
    blocks = tuple(
        tuple(tuple(tuple(joint[2 * i + row][2 * j + column] for column in range(2))
                    for row in range(2)) for j in range(2))
        for i in range(2)
    )
    denominators_squared = ((1, normalizer_squared), (normalizer_squared, normalizer_squared**2))
    return blocks, denominators_squared


def verify_channel(relative, denominator_squared, expected_visibility_squared):
    spin_matrices = (IDENTITY, relative)
    for specimen in (((1, 0), (0, 0)), ((0, 0), (0, 1))):
        # Kept separate from the coherent input below so the two basis cases
        # also check all entries of each product joint matrix.
        blocks, _ = controlled_channel(relative, denominator_squared, specimen)
        for i in range(2):
            for j in range(2):
                expected = multiply(spin_matrices[i], multiply(SIDE_0, transpose(spin_matrices[j])))
                assert blocks[i][j] == scalar_multiply(specimen[i][j], expected)

    one_half = ((Q(1, 2), Q(1, 2)), (Q(1, 2), Q(1, 2)))
    blocks, normalizers = controlled_channel(relative, denominator_squared, one_half)
    assert scalar_multiply(2, blocks[0][0]) == SIDE_0
    assert scalar_multiply(Q(2, denominator_squared), blocks[1][1]) == SIDE_1
    cross = multiply(SIDE_0, transpose(relative))
    assert scalar_multiply(2, blocks[0][1]) == cross
    assert blocks[1][0] == transpose(blocks[0][1])
    visibility_squared = (2 * trace(blocks[0][1])) ** 2 / normalizers[0][1]
    assert visibility_squared == expected_visibility_squared
    return trace(cross)


def check_whitening_fixture():
    fixture_file = Path(__file__).resolve().parent.parent / "walsh-quantum-side-clock"
    fixture = run_path(str(fixture_file / "walsh_quantum_side_clock.py"))
    fixture["verify"]()

    assert trace(SIDE_0) == trace(SIDE_1) == 1
    assert determinant(SIDE_0) == determinant(SIDE_1) == Q(3, 25)
    c = relative_trace_excess(SIDE_0, SIDE_1)
    threshold = Q(3) + Q(1, 3) - 2
    assert c == threshold == Q(4, 3)
    spectral_gap_squared = 1 - 4 * determinant(SIDE_0)
    max_visibility_squared = 1 - determinant(SIDE_0) * threshold / spectral_gap_squared
    assert max_visibility_squared == Q(9, 13)
    assert verify_channel(ROTATION_NUMERATOR, 13, max_visibility_squared) == 3
    assert verify_channel(Z, 1, Q(9, 25)) == Q(3, 5)
    assert spectral_gap_squared * max_visibility_squared == Q(9, 25)
    print("The same whitening states have squared visibility 9/13 or 9/25.")


def check_spectral_endpoint():
    q, p = Q(1, 4), Q(3, 4)
    diagonal = ((p, 0), (0, q))
    swapped = ((q, 0), (0, p))
    threshold = Q(3) + Q(1, 3) - 2
    assert relative_trace_excess(diagonal, swapped) == threshold
    below = ((Q(2, 3), 0), (0, Q(1, 3)))
    below_swapped = ((Q(1, 3), 0), (0, Q(2, 3)))
    assert relative_trace_excess(below, below_swapped) < threshold
    assert 1 - p * q * threshold / (p - q) ** 2 == 0
    print("At half pinching the spectral endpoint p=3/4 is feasible with zero visibility.")


def check_basis_of_final_pinching():
    # A relative phase reference is optional. This probe uses Walsh coherence 3/5.
    visibility, eta = Q(3, 5), Q(1, 2)
    walsh_state = ((Q(1, 2), visibility / 2), (visibility / 2, Q(1, 2)))
    hadamard_numerator = ((1, 1), (1, -1))
    computational_state = scalar_multiply(
        Q(1, 2), multiply(hadamard_numerator, multiply(walsh_state, hadamard_numerator))
    )
    assert computational_state == ((Q(4, 5), 0), (0, Q(1, 5)))
    for i in range(2):
        for j in range(2):
            strength = 1 if i == j else 1 - eta
            assert computational_state[i][j] * strength == computational_state[i][j]
    assert (1 - eta) * walsh_state[0][1] == Q(3, 20) != walsh_state[0][1]
    # The same probe with a computational-basis spectator remains diagonal
    # after the tensor product, and hence also survives full 8×8 pinching.
    spectator = tuple(tuple(int(i == j == 0) for j in range(4)) for i in range(4))
    full_specimen = tensor(computational_state, spectator)
    assert all(full_specimen[i][j] == 0 for i in range(8) for j in range(8) if i != j)
    print("The phase-aligned probe retains Walsh coherence 3/10 under computational pinching and 3/20 under Walsh pinching.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_whitening_fixture()
    check_spectral_endpoint()
    check_basis_of_final_pinching()
