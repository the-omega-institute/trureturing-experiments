"""Signed terminal laws for depth 2*ell-1 and moduli 64**ell ± 1."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz, fmpz_mat


left_matrix = run_path(str(Path(__file__).with_name("robin-hurwitz-products.py")))["left_matrix"]
SIGNS = list(product((1, -1), repeat=3))
GATES = [(1, *signs) for signs in SIGNS]
ONE = (2, 0, 0, 0)
UNITS = list(product((1, -1), repeat=4)) + [
    tuple(sign if j == i else 0 for j in range(4)) for i in range(4) for sign in (2, -2)]
MULTIPLY = {(a, b): tuple(v // 2 for v in (left_matrix(a) * fmpz_mat(4, 1, b)).entries())
            for a in UNITS for b in UNITS}
assert set(MULTIPLY.values()) == set(UNITS)


def signed_law(left, right):
    result = Counter()
    for a, n in left.items():
        for b, m in right.items():
            pair = a + b
            result[max(pair, tuple(-v for v in pair))] += n * m
    return result


def terminal_counts(states, center):
    counts = Counter()
    for (forward, second), n in states.items():
        counts[MULTIPLY[second, MULTIPLY[center, forward]]] += n
    return counts


def verify_family(complement):
    # The full sentinel word is u,complement(u) or u,u. With u=(1,w),
    # the gate word has central digit 62 (complement) or 1 (copy).
    middle = 62 if complement else 1
    states = Counter({(ONE, ONE): 1})
    expected = [1, 16, 32, 32, 32] if complement else [1, 34, 98, 98, 98]
    for ell, size in enumerate(expected, start=1):
        left = terminal_counts(states, GATES[middle // 8])
        right = terminal_counts(states, GATES[middle % 8])
        law = signed_law(left, right)
        total = 64**(ell - 1)
        assert len(law) == size and sum(law.values()) == total
        assert 288 * min(law.values()) > total
        if ell < len(expected):
            following = Counter()
            for (first, second), count in states.items():
                for d, gate in enumerate(GATES):
                    other = GATES[7-d] if complement else gate
                    following[MULTIPLY[gate, first], MULTIPLY[other, second]] += count
            states = following
    # The normalized minimum on a closed group cannot fall under further
    # convolutions by permutation steps. Each one-sided output has at
    # least 24 preimages for the complement, or two for the square.
    state_count, min_preimages, min_paths = ((192, 24, 15) if complement else (24, 2, 140))
    assert len(states) == state_count and min(states.values()) == min_paths
    for a, b in states:
        for d, gate in enumerate(GATES):
            other = GATES[7-d] if complement else gate
            assert (MULTIPLY[gate, a], MULTIPLY[other, b]) in states
    uniform = {s: 1 for s in states}
    left = terminal_counts(uniform, GATES[middle // 8])
    right = terminal_counts(uniform, GATES[middle % 8])
    assert min(min(left.values()), min(right.values())) >= min_preimages
    limiting = signed_law(left, right)
    assert len(limiting) == size
    assert 288 * (min_preimages * min_paths)**2 > (8**4)**2
    spectrum = Counter(Fraction(n, state_count**2) for n in limiting.values())
    if complement:
        assert spectrum == {Fraction(1, 32): 32}
    else:
        assert spectrum == {Fraction(1, 144): 80, Fraction(1, 48): 16,
                            Fraction(1, 24): 1, Fraction(5, 72): 1}
    print(f"64^ell {'-' if complement else '+'} 1: supports {expected}, "
          f"TV from 288 uniform states for ell >= 3: {1 - Fraction(size, 288)}")


def layer_multiples(depth, modulus):
    low = 64**depth
    first = ((low + modulus - 1) // modulus) * modulus
    return range(first, 2 * low, modulus)


def verify_margin(parents, winner, lowest_k):
    # Beyond each tested endpoint, the increasing reference value minus
    # the saturation bounds the entire remaining ray.
    c = arb.const_euler().exp()
    step = arb(64).log()
    integer = fmpz(winner * 64**lowest_k)
    optimum = c*arb(integer).log().log() - arb(integer.divisor_sigma(1))/integer
    assert optimum > 0
    assert winner in parents
    for q in parents:
        two_part = q & -q
        odd = fmpz(q//two_part)
        saturation = 2*arb(odd.divisor_sigma(1))/odd
        correction = saturation/(2*two_part)
        logarithm = arb(q).log()
        k = 0
        while True:
            floor = c*(logarithm+k*step).log() - saturation
            if floor > optimum:
                break
            actual = floor + correction*arb(64)**-k
            if (q, k) != (winner, lowest_k):
                assert actual > optimum
            k += 1
    print(f"M={parents.step}: smallest margin {optimum.str(18)}, parent {winner}, k={lowest_k}")


def verify_square_blocks(depth, expected_parents, expected_operators, winner):
    ell = 1 + isqrt(depth - 1)
    block_size = 64**ell
    modulus = block_size**2 - 1
    parents = layer_multiples(depth, modulus)
    assert len(parents) == expected_parents
    operators = set()
    for q in parents:
        # Extract blocks directly from the full sentinel integer. Computing
        # both sums checks the direction of the alternating fold as well.
        remaining = q
        blocks = []
        while remaining:
            remaining, block = divmod(remaining, block_size)
            blocks.append(block)
        assert sum(blocks) % (block_size - 1) == 0
        assert (sum(blocks[::2]) - sum(blocks[1::2])) % (block_size + 1) == 0
        left = right = ONE
        for position in reversed(range(depth)):
            digit = (q >> (6 * position)) & 63
            left = MULTIPLY[GATES[digit // 8], left]
            right = MULTIPLY[GATES[digit % 8], right]
        pair = left + right
        operators.add(max(pair, tuple(-v for v in pair)))
    assert len(operators) == expected_operators
    print(f"Depth {depth}, {ell} frames per block: {len(parents)} parents, "
          f"{len(operators)} signed operators")
    verify_margin(parents, winner, 1)


if __name__ == "__main__":
    ctx.prec = 192
    verify_family(True)
    verify_family(False)
    for modulus, winner in [(64**3 - 1, 1874322450), (64**3 + 1, 1816664850)]:
        parents = layer_multiples(5, modulus)
        assert len(parents) == 4096
        verify_margin(parents, winner, 1)
    verify_square_blocks(7, 64, 16, 7559142440850)
    verify_square_blocks(8, 4096, 32, 449768975230575)
