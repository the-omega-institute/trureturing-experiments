"""Replay the three-layer reading character and the aggregate-trace witness."""

import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product


# Irreducible representations are indexed by twice their spin.
def tensor_pair(left, right):
    return range(abs(left - right), left + right + 1, 2)


def tensor(left, right):
    result = Counter()
    for a, left_count in left.items():
        for b, right_count in right.items():
            for spin in tensor_pair(a, b):
                result[spin] += left_count * right_count
    return result


def reading_character(field, lift):
    copies = [spin for spin, count in enumerate(lift) for _ in range(count)]
    result = Counter()
    for left, right in combinations(copies, 2):
        result.update(tensor_pair(left, right))
        if field == "C":
            result.update(tensor_pair(left, right))
    for spin in copies:
        for coupled in tensor_pair(spin, spin):
            symmetric = (spin - coupled // 2) % 2 == 0
            if field == "C" or symmetric == (field == "R"):
                result[coupled] += 1
    return result


def eligible_blocks(target):
    for field, max_size, lift_factor, even_at in (
        ("R", 10, 1, (1, 3)),
        ("C", 8, 1, ()),
        ("H", 5, 2, (0, 2)),
    ):
        max_dim = max_size * lift_factor
        counts = [range(max_dim // (spin + 1) + 1) for spin in range(4)]
        for lift in product(*counts):
            dimension = sum((spin + 1) * count for spin, count in enumerate(lift))
            if not 0 < dimension <= max_dim or any(lift[j] % 2 for j in even_at):
                continue
            size, remainder = divmod(dimension, lift_factor)
            assert remainder == 0
            character = reading_character(field, lift)
            if all(count <= target[spin] for spin, count in character.items()):
                yield (field, size, lift), character


def matching_sums(target, candidates):
    # Process each block type once, keeping every multiplicity that fits.
    spins = tuple(sorted(target))
    limit = tuple(target[spin] for spin in spins)
    partial = {tuple(0 for _ in spins): [()]}
    for block, character in sorted(candidates):
        assert character[0] > 0
        previous = {used: tuple(sums) for used, sums in partial.items()}
        for used, sums in previous.items():
            for count in range(1, 1 + limit[0] - used[0]):
                total = tuple(n + count * character[spin] for n, spin in zip(used, spins))
                if any(n > bound for n, bound in zip(total, limit)):
                    break
                partial.setdefault(total, []).extend(blocks + (block,) * count for blocks in sums)
    return sorted(partial[limit])


# Signed, one-based indices of the products of (1, i, j, k).
HAMILTON_PRODUCT = (
    (1, 2, 3, 4),
    (2, -1, 4, -3),
    (3, -4, -1, 2),
    (4, 3, -2, -1),
)


def trace_witness(matches):
    blocks = (
        ("C", 6, (0, 1, 0, 1)),
        ("H", 3, (0, 0, 2, 0)),
        ("C", 3, (0, 0, 1, 0)),
        ("C", 2, (0, 1, 0, 0)),
    )
    assert tuple(sorted(blocks)) in matches
    characters = [reading_character(field, lift) for field, _, lift in blocks]
    multiplicities = [tuple(character[spin] for spin in (0, 2, 4, 6)) for character in characters]
    assert multiplicities == [(2, 4, 3, 1), (1, 3, 1, 0), (1, 1, 1, 0), (1, 1, 0, 0)]

    # Re(conj(x)y) is bilinear. Its sixteen coefficients suffice for all x and y.
    coefficients = [
        [entry * sign if abs(entry) == 1 else 0 for entry in row]
        for sign, row in zip((1, -1, -1, -1), HAMILTON_PRODUCT)
    ]
    assert coefficients == [[int(i == j) for j in range(4)] for i in range(4)]
    weights = (Fraction(1, 6), Fraction(1, 2), Fraction(1, 6), Fraction(1, 6))
    assert all(weight > 0 for weight in weights) and sum(weights) == 1
    identity_weight = weights[0] + weights[2] + weights[3]
    aggregate_coefficients = [[weights[1] * entry for entry in row] for row in coefficients]
    half = Fraction(1, 2)
    assert identity_weight == half
    assert aggregate_coefficients == [[half * int(i == j) for j in range(4)] for i in range(4)]
    antipodal = (1, -coefficients[0][0], 1, 1)
    aggregate_antipodal = sum(weight * value for weight, value in zip(weights, antipodal))
    assert antipodal == (1, -1, 1, 1) and aggregate_antipodal == 0
    return {
        "blocks_in_trace_order": blocks,
        "reading_multiplicities_at_spins_0_to_3": multiplicities,
        "normalized_real_trace_weights": list(map(str, weights)),
        "quaternionic_pairing_coefficients": coefficients,
        "aggregate_constant": str(identity_weight),
        "aggregate_bilinear_coefficients": [list(map(str, row)) for row in aggregate_coefficients],
        "blockwise_antipodal_pairing": antipodal,
        "aggregate_antipodal_pairing": int(aggregate_antipodal),
    }


def apply_signed(mapping, index):
    value = mapping[abs(index) - 1]
    return value if index > 0 else -value


def compose(left, right):
    return tuple(apply_signed(left, image) for image in right)


def same_carrier_witness(matches):
    blocks = (
        ("C", 6, (0, 1, 0, 1)),
        ("R", 4, (0, 2, 0, 0)),
        ("C", 3, (0, 0, 1, 0)),
        ("C", 3, (0, 0, 1, 0)),
    )
    assert tuple(sorted(blocks)) in matches
    characters = [reading_character(field, lift) for field, _, lift in blocks]
    multiplicities = [tuple(character[spin] for spin in (0, 2, 4, 6)) for character in characters]
    assert multiplicities == [(2, 4, 3, 1), (1, 3, 0, 0), (1, 1, 1, 0), (1, 1, 1, 0)]

    left = HAMILTON_PRODUCT
    conjugation = (1, -1, -1, -1)
    points = tuple(
        tuple(conjugation[index] * basis_row[index] for basis_row in HAMILTON_PRODUCT)
        for index in range(4)
    )
    identity = (1, 2, 3, 4)
    for basis_action in (*left, *points):
        assert sorted(map(abs, basis_action)) == list(identity)
    for i, left_action in enumerate(left):
        for j, right_action in enumerate(points):
            assert compose(left_action, right_action) == compose(right_action, left_action)
            product_index = HAMILTON_PRODUCT[i][j]
            product_sign = 1 if product_index > 0 else -1
            product_slot = abs(product_index) - 1
            assert compose(left_action, left[j]) == tuple(
                product_sign * entry for entry in left[product_slot]
            )
            assert compose(points[i], right_action) == tuple(
                product_sign * entry for entry in points[product_slot]
            )

    # The normalized trace of the transpose-product is one quarter of the
    # signed Frobenius pairing of these permutation matrices.
    gram = []
    for left_point in points:
        row = []
        for right_point in points:
            pairs = zip(left_point, right_point)
            signed_matches = sum(
                (1 if a == b else -1) for a, b in pairs if abs(a) == abs(b)
            )
            row.append(Fraction(signed_matches, 4))
        gram.append(row)
    assert gram == [[int(i == j) for j in range(4)] for i in range(4)]

    weights = (Fraction(1, 6), Fraction(1, 2), Fraction(1, 6), Fraction(1, 6))
    constant = weights[0] + weights[2] + weights[3]
    assert constant == weights[1] == Fraction(1, 2)
    antipodal = (1, -1, 1, 1)
    assert sum(weight * value for weight, value in zip(weights, antipodal)) == 0
    return {
        "blocks_in_trace_order": blocks,
        "reading_multiplicities_at_spins_0_to_3": multiplicities,
        "left_gate_basis_columns": left,
        "inverse_right_point_basis_columns": points,
        "basis_pairs_checked": 16,
        "normalized_real_pairing_coefficients": [list(map(int, row)) for row in gram],
        "normalized_real_trace_weights": list(map(str, weights)),
        "aggregate_constant": str(constant),
        "blockwise_antipodal_pairing": antipodal,
    }


def main():
    layer = Counter({0: 1, 2: 1})
    target = tensor(tensor(layer, layer), layer)
    assert target == {0: 5, 2: 9, 4: 5, 6: 1}
    assert sum((spin + 1) * count for spin, count in target.items()) == 64
    candidates = list(eligible_blocks(target))
    matches = matching_sums(target, candidates)
    assert len(candidates) == 30 and len(matches) == 4
    spin_one_block = ("C", 3, (0, 0, 1, 0))
    survivors = [blocks for blocks in matches if spin_one_block not in blocks]
    assert survivors == [(("C", 8, (0, 2, 0, 1)),)]

    print(json.dumps({
        "target_multiplicities_at_twice_spin_0_to_6": [target[spin] for spin in range(7)],
        "candidate_count": len(candidates),
        "matches_as_field_size_lift_multiplicities": matches,
        "matches_with_irreducible_complex_spin_one_block": len(matches) - len(survivors),
        "surviving_match_under_blockwise_zero": survivors[0],
        "trace_witness": trace_witness(matches),
        "same_carrier_witness": same_carrier_witness(matches),
    }, indent=2))


if __name__ == "__main__":
    main()
