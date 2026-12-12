"""Reproduce the finite Bell readouts with exact standard-library arithmetic."""

import json
from fractions import Fraction as F
from itertools import product
from math import prod


def kron(left, right):
    return tuple(
        tuple(x * y for x in left_row for y in right_row)
        for left_row in left
        for right_row in right
    )


def tensor(*matrices):
    result = ((1,),)
    for matrix in matrices:
        result = kron(result, matrix)
    return result


def multiply(left, right):
    columns = tuple(zip(*right))
    return tuple(
        tuple(sum(x * y for x, y in zip(row, col)) for col in columns)
        for row in left
    )


def expectation(density, effect):
    return sum(
        row[col] * effect[col][i]
        for i, row in enumerate(density)
        for col in range(len(row))
        if effect[col][i]
    )


def identity(dimension):
    return tuple(tuple(int(i == j) for j in range(dimension)) for i in range(dimension))


def density(bloch):
    x, y, z = bloch
    real = ((F(1 + z, 2), F(x, 2)), (F(x, 2), F(1 - z, 2)))
    imag = ((0, -F(y, 2)), (F(y, 2), 0))
    return real, imag


def pair_pass(left, right):
    """Trace Q against both density matrices, retaining complex phases exactly."""
    real_left, imag_left = density(left)
    real_right, imag_right = density(right)
    return F(1, 2) * sum(
        real_left[a][b] * real_right[a][b] - imag_left[a][b] * imag_right[a][b]
        for a, b in product(range(2), repeat=2)
    )


def real_pair_density(left, right):
    assert left[1] == right[1] == 0
    return kron(density(left)[0], density(right)[0])


def check_projector():
    bell = tuple(tuple(F(int(i in (0, 3) and j in (0, 3)), 2)
                       for j in range(4)) for i in range(4))
    id2 = identity(2)
    pauli_x = ((0, 1), (1, 0))
    pauli_z = ((1, 0), (0, -1))
    pauli_y_imag = ((0, -1), (1, 0))
    # Y is i times pauli_y_imag, so -Y tensor Y is real with a plus sign.
    terms = [kron(op, op) for op in (id2, pauli_x, pauli_y_imag, pauli_z)]
    assert bell == tuple(
        tuple(F(sum(term[i][j] for term in terms), 4) for j in range(4))
        for i in range(4)
    )
    assert multiply(bell, bell) == bell
    assert expectation(bell, bell) == 1
    assert tuple(zip(*bell)) == bell
    assert tuple(tuple(sum(bell[2*i + b][2*j + b] for b in range(2))
                       for j in range(2)) for i in range(2)) == density((0, 0, 0))[0]

    cnot = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 0, 1), (0, 0, 1, 0))
    hadamard_numerator = ((1, 1), (1, -1))
    inverse_numerator = multiply(kron(hadamard_numerator, id2), cnot)
    assert bell == tuple(
        tuple(F(inverse_numerator[0][i] * inverse_numerator[0][j], 2) for j in range(4))
        for i in range(4)
    )
    return bell


def check_minimax_witness(bell, max_pairs):
    """Check the matched-string densities and the spectral decomposition on D."""
    for pair_count in range(1, max_pairs + 1):
        bell_window = tensor(*([bell] * pair_count))
        matched_indices = tuple(
            sum(digit * 4**k for k, digit in enumerate(digits))
            for digits in product((0, 3), repeat=pair_count)
        )
        dimension = 2**pair_count
        window_support = {
            (i, j) for i, row in enumerate(bell_window) for j, val in enumerate(row) if val
        }
        assert window_support == set(product(matched_indices, repeat=2))
        restricted = tuple(tuple(bell_window[i][j] for j in matched_indices)
                           for i in matched_indices)
        assert all(entry == F(1, dimension) for row in restricted for entry in row)
        diagonal_mixture = tuple(tuple(F(entry, dimension) for entry in row)
                                 for row in identity(dimension))
        assert expectation(diagonal_mixture, restricted) == F(1, dimension)
        complement = tuple(
            tuple(int(i == j) - restricted[i][j] for j in range(dimension))
            for i in range(dimension)
        )
        zero = tuple((0,) * dimension for _ in range(dimension))
        assert multiply(restricted, restricted) == restricted
        assert multiply(complement, complement) == complement
        assert multiply(restricted, complement) == zero
        assert all(
            restricted[i][j] - diagonal_mixture[i][j]
            == F(dimension - 1, dimension) * restricted[i][j] - complement[i][j] / dimension
            for i, j in product(range(dimension), repeat=2)
        )


def main():
    bell = check_projector()
    zero, one = (0, 0, 1), (0, 0, -1)
    mixed, maximally_mixed = (F(2, 5), 0, F(1, 5)), (0, 0, 0)
    plus_i, minus_i = (0, 1, 0), (0, -1, 0)
    controls = {
        "matched_00": (zero, zero, F(1, 2)),
        "opposite_01": (zero, one, F(0)),
        "maximally_mixed": (maximally_mixed, maximally_mixed, F(1, 4)),
        "tilted_mixed": (mixed, mixed, F(3, 10)),
        "opposite_y": (plus_i, minus_i, F(1, 2)),
        "same_positive_y": (plus_i, plus_i, F(0)),
    }
    for left, right, expected in controls.values():
        assert pair_pass(left, right) == expected
    tested_vectors = (zero, one, mixed, maximally_mixed, plus_i, minus_i, (F(1, 3), F(2, 3), F(2, 3)))
    for left, right in product(tested_vectors, repeat=2):
        assert sum(component**2 for component in left) <= 1
        x, y, z = left
        u, v, w = right
        assert 0 <= pair_pass(left, right) == F(1 + x*u - y*v + z*w, 4) <= F(1, 2)

    matched = real_pair_density(zero, zero)
    tilted = real_pair_density(mixed, mixed)
    uniform = real_pair_density(maximally_mixed, maximally_mixed)
    mixed_cycle = (matched, tilted, uniform)
    pair_cycle = tuple(expectation(pair, bell) for pair in mixed_cycle)
    assert pair_cycle == (F(1, 2), F(3, 10), F(1, 4))

    for pair_count in range(1, 4):
        bell_window = tensor(*([bell] * pair_count))
        assert expectation(bell_window, bell_window) == 1
        assert expectation(tensor(*([matched] * pair_count)), bell_window) == F(1, 2)**pair_count
        assert expectation(tensor(*mixed_cycle[:pair_count]), bell_window) == prod(pair_cycle[:pair_count])
    check_minimax_witness(bell, max_pairs=3)

    # A first-pair operator takes 00 to the unnormalized vector 00 + 11.
    local_op = ((1, 0, 0, 0), (0, 0, 0, 0), (0, 0, 0, 0), (1, 0, 0, 0))
    after_local_op = multiply(multiply(local_op, matched), tuple(zip(*local_op)))
    local_weight = expectation(after_local_op, identity(4))
    assert local_weight == 2
    assert after_local_op == tuple(tuple(2 * entry for entry in row) for row in bell)
    tail_alone = kron(bell, bell)
    after_op_with_tail = tensor(after_local_op, tilted, uniform)
    joint_weight = expectation(after_op_with_tail, kron(identity(4), tail_alone))
    conditional_pass = joint_weight / local_weight
    assert joint_weight == F(3, 20)
    assert conditional_pass == F(3, 40) == prod(pair_cycle[1:])

    defect_state = tensor(bell, bell, matched)
    defect_head = expectation(defect_state, tensor(bell, bell, bell))
    defect_tail = expectation(defect_state, tensor(identity(16), bell))
    assert defect_head == defect_tail == F(1, 2)

    rows = []
    for length in (1, 2, 3, 4, 8, 16, 20):
        rows.append({
            "pairs": length,
            "qubits_measured": 2 * length,
            "bell_pass": "1",
            "sharp_site_product_cap": str(F(1, 2)**length),
            "heterogeneous_product_pass": str(prod(pair_cycle[j % 3] for j in range(length))),
            "worst_case_equal_prior_error": str(F(1, 2)**(length + 1)),
            "norm_one_test_gap_at_least": str(2 * (1 - F(1, 2)**length)),
        })
    print(json.dumps({
        "checks": {
            "bloch_pair_comparisons": len(tested_vectors)**2,
            "window_matrix_sizes_in_pairs": [1, 2, 3],
            "minimax_witness_sizes_in_pairs": [1, 2, 3],
        },
        "single_pair_controls": {name: str(expected) for name, (_, _, expected) in controls.items()},
        "shifted_readout_after_local_operator": {
            "first_pair_local_weight": str(local_weight),
            "two_pair_tail_joint_weight": str(joint_weight),
            "two_pair_tail_conditional_pass": str(conditional_pass),
        },
        "two_pair_finite_defect": {
            "first_three_pairs_pass": str(defect_head),
            "first_pair_past_defect_pass": str(defect_tail),
        },
        "prefix_predictions": rows,
    }, indent=2))


if __name__ == "__main__":
    main()
