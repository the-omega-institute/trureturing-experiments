#!/usr/bin/env python3
"""Replay the Wang ranks, integral pairings and five common Spin-c indices."""

from itertools import product
from pathlib import Path
from runpy import run_path


SOURCE = run_path(str(Path(__file__).with_name("ch39-spin-c-common-determinant.py")))
TARGET = (18, 6, 9, 9, 3)
indices = SOURCE["indices"]
invert = SOURCE["invert"]


def fixed_rank(action):
    """Find the rational nullity of f* - 1 by integer row operations."""
    size = len(action)
    rows = [
        [entry - int(i == j) for j, entry in enumerate(row)]
        for i, row in enumerate(action)
    ]
    rank = 0
    for column in range(size):
        pivot = next((i for i in range(rank, size) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for i in range(rank + 1, size):
            coefficient = rows[i][column]
            if coefficient:
                rows[i] = [
                    rows[rank][column] * value - coefficient * pivot_value
                    for value, pivot_value in zip(rows[i], rows[rank], strict=True)
                ]
        rank += 1
    return size - rank


def intersection(parities, left, right):
    """Pair coordinates ordered e_1, y_1, e_2, y_2, and so on."""
    assert len(left) == len(right) == 2 * len(parities)
    pairing = 0
    for i, parity in enumerate(parities):
        a, b = left[2 * i:2 * i + 2]
        c, d = right[2 * i:2 * i + 2]
        pairing += a * d + b * c + parity * b * d
    return pairing


def check_form(parities, target_parameters):
    rank = len(parities)
    if rank == 0:
        assert intersection(parities, (), ()) == 0
        assert indices(0, 0, 0, 0, 0) != TARGET
        return

    zero = (0,) * (2 * rank)
    basis = tuple(
        tuple(int(i == j) for j in range(2 * rank))
        for i in range(2 * rank)
    )
    # Split each plane over Q into one positive and one negative line.
    signed_squares = []
    for e, y, parity in zip(basis[::2], basis[1::2], parities, strict=True):
        assert intersection(parities, e, e) == 0
        assert intersection(parities, e, y) == 1
        assert intersection(parities, y, y) == parity
        plus = y if parity else tuple(a + b for a, b in zip(e, y, strict=True))
        minus = tuple(a - b for a, b in zip(e, y, strict=True))
        assert intersection(parities, plus, minus) == 0
        signed_squares.extend(
            intersection(parities, vector, vector) for vector in (plus, minus)
        )
    positive = sum(square > 0 for square in signed_squares)
    negative = sum(square < 0 for square in signed_squares)
    assert (positive, negative) == (rank, rank)
    signature = positive - negative
    assert all(
        intersection(parities, left, right) == 0
        for i, left in enumerate(basis)
        for j, right in enumerate(basis)
        if i // 2 != j // 2
    )

    d = (1, 4) if parities[0] else (2, 6)
    for parity in parities[1:]:
        d += (parity, 0)
    assert all(
        (intersection(parities, d, z) - intersection(parities, z, z)) % 2 == 0
        for z in basis
    )
    square = intersection(parities, d, d)
    assert square == 24
    assert any(value % 2 for value in d) == any(parities)

    gauges = (zero, basis[2]) if rank >= 2 else (zero,)
    for x in gauges:
        a = intersection(parities, x, x)
        b_pairing = intersection(parities, d, x)
        untwisted, remainder = divmod(square - signature, 8)
        assert remainder == 0
        parameters = (untwisted, a, b_pairing, 0, 0)
        assert parameters == target_parameters
        assert indices(*parameters) == TARGET
        assert indices(0, a, 0, 0, 0) == (0,) * 5  # d = 0
        for k in (-3, -2, 0, 1, 2):
            character = tuple(k * coordinate for coordinate in x)
            assert intersection(parities, character, character) == k * k * a == 0
            assert intersection(parities, character, x) == k * a == 0

    if rank == 1:
        # In either plane there are just two rational isotropic lines.
        e, _ = basis
        other_null = (-parities[0], 2)
        assert intersection(parities, other_null, other_null) == 0
        assert intersection(parities, d, e) != 0
        assert intersection(parities, d, other_null) != 0


def check_torsion():
    # Finite groups model only the torsion arithmetic, not the cohomology proof.
    assert {2 * value % 2 for value in range(2)} == {0}
    assert {2 * value % 4 for value in range(4)} == {0, 2}
    assert {2 * value % 3 for value in range(3)} == {0, 1, 2}

    lens_fixed = {value for value in range(8) if (3 * value - value) % 8 == 0}
    assert lens_fixed == {0, 4}
    assert {2 * value % 8 for value in lens_fixed} == {0}
    # Spin lifts use half-angles in units of pi/8, so a change of eight
    # in either coordinate contributes a central sign.
    exponent = 3
    swap_angles = (3, 1)
    power_angles = (exponent, 3 * exponent)
    difference = tuple(left - right for left, right in zip(
        swap_angles, power_angles, strict=True
    ))
    assert all(value % 8 == 0 for value in difference)
    sign = (-1) ** (sum(value // 8 for value in difference) % 2)
    assert sign == -1 and exponent % 2 == 1


def main():
    target_parameters = invert(TARGET)
    assert target_parameters == (3, 0, 0, 0, 0)
    cases = (
        ("S^3 product", (), 0),
        ("L(8,3) swap", (), 0),
        ("RP^3 # RP^3 product", (), 0),
        ("S^2 x S^1 product", ((1,),), 1),
        ("S^2 x S^1 simultaneous orientation flips", ((-1,),), 0),
        ("S^2 x S^1 sphere rotation", ((1,),), 1),
        ("flat b1=0 product", (), 0),
        ("flat b1=1 product", ((1,),), 1),
        ("flat b1=1 axis reversal", ((-1,),), 0),
        ("T^3 product", ((1, 0, 0), (0, 1, 0), (0, 0, 1)), 3),
        ("T^3 half-turn", ((1, 0, 0), (0, -1, 0), (0, 0, -1)), 1),
        ("T^3 shear", ((1, 1, 0), (0, 1, 0), (0, 0, 1)), 2),
        ("T^3 no fixed class", ((0, 0, 1), (1, 0, 1), (0, 1, 0)), 0),
    )
    for name, action, expected in cases:
        rank = fixed_rank(action)
        assert rank == expected, name
        print(f"{name} | r={rank} | b2={2 * rank}")
    # Exhaust the block parities through the largest invariant rank in the table.
    # The topology proof determines the applicability of each pairing model.
    checked_forms = 0
    for rank in range(4):
        for parities in product((0, 1), repeat=rank):
            check_form(parities, target_parameters)
            checked_forms += 1
    check_torsion()
    print(f"{len(cases)} Wang rank checks, {checked_forms} signature-zero pairing models")
    print("Torsion checks passed.")
    print(f"Independent determinant target {TARGET} reproduced for every positive-rank model.")


if __name__ == "__main__":
    main()
