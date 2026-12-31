"""Replay the same-height obstruction and the 711-row exact Hopf witness."""

from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
from typing import NamedTuple
import json
import sys


class Row(NamedTuple):
    tag: int
    successor: int
    move: int


# Aligned with the mask file. The table itself is sorted by decreasing tag.
BLOCK_STARTS = (
    2, 4, 21, 38, 57, 79, 105, 132, 163, 194, 227, 261, 295, 331,
    612, 648, 367, 407, 446, 686, 487, 529, 571,
)
PAYLOADS = (
    ((0, 0, 1, 0), (0, 0, 0, 1)),
    ((-2, -2, -2, 5), (-2, -5, 2, -2)),
)
ALPHA = Fraction(144, 1369)
BETA = Fraction(144, 169)
LOW_WEIGHT = Fraction(1, 2) / (1 - ALPHA)
HEIGHT_TAG = 725
LAGS = range(1, 24)


def read_pinned(path, digest):
    source = path.read_bytes()
    if sha256(source).hexdigest() != digest:
        raise ValueError(f"{path} has the wrong digest for the pinned input")
    return source


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def norm_squared(v):
    return dot(v, v)


def conjugate(v):
    return (v[0], *(-x for x in v[1:]))


def mismatch(word, lag):
    count = sum(bit != word[(phase + lag) % len(word)] for phase, bit in enumerate(word))
    return Fraction(count, len(word))


def verify_height_obstruction(kernel, target):
    plane_directions = set()
    for sign_i, sign_j, sign_k in kernel["SIGNS"]:
        t = Fraction(3 * sign_j + 4 * sign_k, 5)
        along_i = sign_i * (t * t - 1) / (1 + t * t)
        along_b = -2 * t / (1 + t * t)
        off_axis = (along_i, 3 * along_b / 5, 4 * along_b / 5)
        assert norm_squared(off_axis) == 1
        assert dot((sign_i, sign_j, sign_k), off_axis) == -1
        plane_directions.update(((-sign_i, 0, 0), off_axis))
    assert {w[0] ** 2 for w in plane_directions} == {1, ALPHA, BETA}
    low = {w for w in plane_directions if w[0] ** 2 == ALPHA}
    assert len(low) == 4 and all(w[0].denominator == 37 for w in low)

    apply = kernel["apply"]
    basis = tuple(zip(*kernel["ID"]))
    for gate in kernel["LETTERS"]:
        assert all(apply(gate, apply(gate, apply(gate, vector))) == vector for vector in basis)
        entries = [value for row in gate for value in row]
        assert all((2 * value).denominator == 1 for value in entries)
        if all(value.denominator == 1 for value in entries):
            assert all(norm_squared(row) == 1 for row in gate)
        else:
            assert all(abs(value) == Fraction(1, 2) for value in entries)

    first_cap = 37 * 21**2 - 1
    second_cap = 37 * 22**2 - 1
    assert isqrt(first_cap // 37) + isqrt(first_cap // 148) == 30
    assert isqrt(second_cap // 37) + isqrt(second_cap // 148) == 31
    assert 2 * isqrt(second_cap // 74) == 30
    assert isqrt(second_cap // 37) == 21
    assert max(min(23 % p, (-23) % p) for p in range(1, 31)) == 7
    two_changes = (0,) * 21 + (1,) * 10
    assert tuple(mismatch(two_changes, s) for s in (1, 10, 23)) == tuple(
        Fraction(t, 31) for t in (2, 20, 16)
    )
    assert Fraction(20, 31) <= 7 * Fraction(4, 31)

    assert target[0].lo > 0
    ratio_23 = Fraction(183, 20)
    ratio_10 = Fraction(28, 5)
    assert target[22].lo > ratio_23 * target[0].hi
    assert target[9].hi < ratio_10 * target[0].lo
    assert all(entry.hi <= 10 * target[0].lo for entry in target)
    lam_min = (BETA - Fraction(1, 2)) / (BETA - ALPHA)
    coeff = 11 + 10 * 1025 * 230
    gap = 9 * lam_min - 7 * LOW_WEIGHT
    assert gap == Fraction(17797, 53760)
    assert gap / coeff > Fraction(1, 8_000_000)
    eta = Fraction(1, 10)
    gap = ratio_23 * lam_min - (7 + eta * ratio_10) * LOW_WEIGHT
    assert gap == Fraction(7163977, 80640000)
    assert gap / coeff > Fraction(1, 30_000_000)
    assert Fraction(5) / (BETA - ALPHA) + (7 + eta * ratio_10) * LOW_WEIGHT < 11
    assert lam_min + 1 / (BETA - ALPHA) + (7 + eta) / (1 - ALPHA) < 10
    print("Native half-turn types, period bounds and both same-height error constants replayed.")


def verify_mask_weights(kernel, spacing, target, words):
    matrix = [[mismatch(word, lag) for word in words] for lag in LAGS]
    inverse = kernel["inverse"](matrix)
    for i, row in enumerate(matrix):
        for j, col in enumerate(zip(*inverse)):
            assert dot(row, col) == (i == j)
    interval = kernel["I"]
    weights = [
        sum((entry * value for entry, value in zip(row, target, strict=True)), interval(0))
        * spacing / kernel["M"]
        for row in inverse
    ]
    assert all(weight.lo > 0 for weight in weights)
    assert sum(weights, interval(0)).hi < Fraction(9, 10)
    print("23 positive mask weights and positive hold on the entire span interval.")


def make_rows(words):
    phases = []
    for start, word in zip(BLOCK_STARTS, words, strict=True):
        for phase, bit in enumerate(word):
            next_phase = (phase + 1) % len(word)
            next_bit = word[next_phase]
            phases.append((Row(start + phase, start + next_phase, next_bit - bit), bit, next_bit))
    assert len(phases) == len({row.tag for row, _, _ in phases}) == 710
    assert all(2 <= row.tag <= HEIGHT_TAG and gcd(row.tag, row.successor) == 1
               for row, _, _ in phases)
    assert max(row.tag for row, _, _ in phases) == HEIGHT_TAG
    odd_periods = sum(len(word) % 2 for word in words)
    odd_tags_needed = (len(phases) + odd_periods) // 2
    assert odd_periods == 14 and odd_tags_needed == 362
    assert (HEIGHT_TAG - 2) // 2 == odd_tags_needed - 1
    rows = sorted((row for row, _, _ in phases), reverse=True)
    return phases, rows


def verify_witness(kernel, phases, rows):
    apply = kernel["apply"]
    multiply = kernel["multiply"]
    signs = (1, -1, -1)
    inverse_signs = tuple(-sign for sign in signs)
    gates = {
        -1: kernel["gate"](inverse_signs, inverse_signs),
        0: kernel["ID"],
        1: kernel["gate"](signs, signs),
    }
    doubled = {}
    for move, matrix in gates.items():
        assert matrix in kernel["LETTERS"]
        assert all((2 * value).denominator == 1 for row in matrix for value in row)
        doubled[move] = tuple(tuple(int(2 * value) for value in row) for row in matrix)

    def first_passing(tag, images):
        for row in rows:
            numerator = tuple(tag * row.successor * x for x in images[row.move])
            denominator = 2 * row.tag
            if all(value % denominator == 0 for value in numerator):
                return row, tuple(value // denominator for value in numerator)
        return None, tuple(tag * x // 2 for x in images[0])

    hold = (1, 0, 0, 0)
    assert first_passing(1, {move: apply(matrix, hold) for move, matrix in doubled.items()}) == (
        None, hold
    )
    states = set()
    axis_a = (1, 0, 0)
    axis_b = (0, Fraction(3, 5), Fraction(4, 5))
    directions = []
    for endpoints, expected_norm in zip(PAYLOADS, (1, 37), strict=True):
        x, y = endpoints
        assert norm_squared(x) == norm_squared(y) == expected_norm and dot(x, y) == 0
        relative = multiply(conjugate(x), y)
        assert relative[0] == 0
        directions.append(tuple(Fraction(entry, expected_norm) for entry in relative[1:]))
        images = [{move: apply(matrix, v) for move, matrix in doubled.items()} for v in endpoints]
        for row, bit, next_bit in phases:
            state = tuple(row.tag * entry for entry in endpoints[bit])
            expected = tuple(row.successor * entry for entry in endpoints[next_bit])
            assert state not in states
            states.add(state)
            assert first_passing(row.tag, images[bit]) == (row, expected)

    for direction in directions:
        assert norm_squared(direction) == 1 and 3 * direction[2] == 4 * direction[1]
    for axis in (axis_a, axis_b):
        assert (1 - LOW_WEIGHT) * dot(directions[0], axis) ** 2 + (
            LOW_WEIGHT * dot(directions[1], axis) ** 2
        ) == Fraction(1, 2)
    assert len(states) == 1420 and hold not in states
    assert max(norm_squared(state) for state in states) == 37 * HEIGHT_TAG**2
    print(f"711 ordered rows, {len(states)} distinct tagged states, squared height {37 * HEIGHT_TAG**2}.")


def main(kernel_path, masks_path):
    kernel_bytes = read_pinned(
        kernel_path, "e3f810b14612eeb84230829b1c68556088527193056ecb90bb387b559722d74c"
    )
    # Reuse the frozen runtime exactly, including its own certificate checks.
    kernel = {"__name__": "__pinned_kernel__"}
    exec(compile(kernel_bytes, str(kernel_path), "exec"), kernel)
    data = json.loads(read_pinned(
        masks_path, "9d1cdc22706a8705cc0a26e39dbd2f5fc47e9a16462e407b22e3b5268c6ae0c2"
    ))
    center, radius = Fraction(data["span"]), Fraction(data["radius"])
    assert (center, radius) == (Fraction(3, 50), Fraction(1, 10**9))
    assert kernel["P"] == 41 and kernel["M"].lo > 0
    spacing = kernel["I"](center - radius, center + radius) / kernel["P"]
    assert spacing.lo > 0 and (23 * spacing).hi < Fraction(1, 20)
    masks = [tuple(mask) for mask in data["masks"]]
    assert len(masks) == len(set(masks)) == len(BLOCK_STARTS) == len(LAGS) == 23
    assert all(2 <= p <= kernel["P"] and 0 < mask < (1 << p) - 1 for p, mask in masks)
    words = [tuple((mask >> t) & 1 for t in range(p)) for p, mask in masks]
    target = [kernel["rhs"](lag, spacing) for lag in LAGS]
    verify_height_obstruction(kernel, target)
    verify_mask_weights(kernel, spacing, target, words)
    verify_witness(kernel, *make_rows(words))


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 3:
        raise SystemExit("Use python3 -I -B verify.py stationary-cap41-native.py hopf24-masks.json")
    main(Path(sys.argv[1]), Path(sys.argv[2]))
