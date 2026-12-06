"""Certify the actual-zero readouts for the squared round join cosine."""

from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx
from sympy import Matrix, symbols

MONOMIALS = tuple(combinations_with_replacement(range(4), 2))
NONCONSTANT_ON_RIGHT = (1, 2, 3, 5, 6, 8)
SCALAR_SQUARE_INDICES = {5, 12, 18, 19, 20, 26, 47}


def actual_zero_rows():
    hamilton = run_path(str(Path(__file__).with_name("matched-return-odd-zero.py")))["hamilton"]
    ctx.prec = 160
    prime_logs = [arb(prime).log() for prime in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)]
    for index, zero in enumerate(acb.zeta_zeros(1, 54), 1):
        phase_cosines = [(zero.imag * log_prime).cos() for log_prime in prime_logs]
        assert all(not value.contains(0) for value in phase_cosines), index
        signs = [1 if value > 0 else -1 for value in phase_cosines]
        a, b, c, d = [(1, *signs[offset:offset + 3]) for offset in (0, 3, 6, 9)]
        first, second = hamilton(c, a), hamilton(d, b)
        left = (first[0], *(-value for value in first[1:]))
        right = (second[0], *(-value for value in second[1:]))
        # The coefficients of four raw traces, in the ten quadratic monomials.
        forward = [left[i] * right[j] + (left[j] * right[i] if i != j else 0) for i, j in MONOMIALS]
        inverse = [-value if i == 0 < j else value for (i, j), value in zip(MONOMIALS, forward)]
        if index == 54:
            assert first == second == (0, 0, 0, -4)
        yield Matrix([forward]), Matrix([inverse])


def right_restriction(rows):
    return rows[:, list(NONCONSTANT_ON_RIGHT)].row_join(rows[:, 4] - rows[:, 7])


def check_gate_identities(rows):
    norm = Matrix([[int(i == j) for i, j in MONOMIALS]])
    axial_square = Matrix([[int(i == j == 3) for i, j in MONOMIALS]])
    forward = {index: row_pair[0] for index, row_pair in enumerate(rows, 1)}
    assert 8 * norm - forward[2] + forward[3] - forward[4] - forward[6] - forward[8] == 16 * axial_square
    assert 8 * norm + forward[3] - forward[4] - rows[3][1] == 16 * axial_square
    assert forward[54] == rows[53][1] == 16 * axial_square

    seven_forward = Matrix.vstack(*(forward[index] for index in range(1, 8)))
    assert right_restriction(seven_forward).det() == 2**24
    three_pairs = Matrix.vstack(*(row for pair in rows[:3] for row in pair))
    assert three_pairs.rank() == right_restriction(three_pairs).rank() == 5

    scalar_square_indices = set()
    for index, (forward_row, inverse_row) in enumerate(rows[:53], 1):
        paired = forward_row.col_join(inverse_row)
        assert any(right_restriction(forward_row)), index
        if paired.rank() != right_restriction(paired).rank():
            even_row = forward_row + inverse_row
            assert even_row[0] and all(value == 0 for value in list(even_row)[1:]), index
            assert paired.rank() == 2 and right_restriction(paired).rank() == 1, index
            scalar_square_indices.add(index)
    assert scalar_square_indices == SCALAR_SQUARE_INDICES


def check_symmetric_mixture():
    k, sine = symbols("k sine")
    weight = (2 - k * sine) / 4
    mean_square = weight * (1 + k * sine)**2 + (1 - weight) * (1 - k * sine)**2
    assert mean_square.expand() == 1


if __name__ == "__main__":
    check_gate_identities(list(actual_zero_rows()))
    check_symmetric_mixture()
    print("Verified the sharp forward and paired prefixes and the first successful single zero index, 54.")
