"""Check the smooth missing divisors for four- and five-frame blueprint periods.

Run python3 robin-blueprint-period-halves.py. Enumerate halves of the first
arithmetic period block. At initial offset zero, blueprint and arithmetic
digits correspond bijectively. A second pass through the same blueprint word
adds the net offset modulo three to every corner and fixes each center.
"""

import runpy
from collections import Counter
from itertools import product
from math import isqrt, prod
from pathlib import Path


def rotated_half(value, width, offset):
    """Pack a half-word after rotating its corner digits; return its last corner."""
    result = 0
    last_corner = None
    for shift in reversed(range(0, 6 * width, 2)):
        digit = (value >> shift) & 3
        if digit != 3:
            last_corner = digit
            digit = (digit + offset) % 3
        result = 4 * result + digit
    return result, last_corner


def half_contributions(width, shift, length, offset):
    """Classify packed three-round contributions by last corner of this half."""
    groups = {None: [], 0: [], 1: [], 2: []}
    radix = 64**length
    for value in range(64**width):
        middle, last_corner = rotated_half(value, width, offset)
        final, _ = rotated_half(value, width, 2 * offset)
        packed = (value * radix**2 + middle * radix + final) << shift
        groups[last_corner].append(packed)
    return groups


def matching_phases(left, right, length, modulus):
    """Count multiples among the two alternating phase representatives x and U-1."""
    hits = 0
    for phase in range(3 * length):
        suffix_bits = 6 * (3 * length - phase)
        mask = (1 << suffix_bits) - 1
        sentinel = 64**phase
        prefixes = Counter((value >> suffix_bits) % modulus for value in left)
        suffixes = Counter((value & mask) % modulus for value in left)
        for value in right:
            hits += prefixes[(-sentinel - (value >> suffix_bits)) % modulus]
            hits += suffixes[(1 - (value & mask)) % modulus]
    return hits


def split_count(length, modulus):
    assert (64**(3 * length) + 1) % modulus == 0
    left_width = length // 2
    right_width = length - left_width
    hits = words = 0
    for offset in (1, 2):
        left = half_contributions(left_width, 6 * right_width, length, offset)
        right = half_contributions(right_width, 0, length, offset)
        # The last corner in the whole initial block gives its net offset.
        # If there is no corner in the right half, look in the left half.
        left_all = [value for group in left.values() for value in group]
        for heads, tails in ((left_all, right[offset]), (left[offset], right[None])):
            words += len(heads) * len(tails)
            hits += matching_phases(heads, tails, length, modulus)
    # Apart from the all-center word, the final corner takes each label equally often.
    assert words == 2 * (64**length - 1) // 3
    return words, hits


def direct_count(length, modulus):
    """Calibrate the split search with a literal enumeration of blueprint words."""
    path = Path(__file__).with_name("robin-blueprint-period-sieve.py")
    arithmetic_period = runpy.run_path(str(path))["arithmetic_period"]
    hits = words = 0
    for word in product(range(64), repeat=length):
        gates = arithmetic_period(word)
        if len(gates) == length:
            continue
        words += 1
        full = 0
        for gate in gates:
            full = 64 * full + gate
        for phase in range(len(gates)):
            radix = 64**(len(gates) - phase)
            prefix, suffix = divmod(full, radix)
            hits += (64**phase + prefix) % modulus == 0
            hits += (suffix - 1) % modulus == 0
    return words, hits


def check_factors(period, factors, *, complete):
    modulus = 64**period + 1
    for prime, exponent in Counter(factors).items():
        assert prime**exponent <= 300_000
        assert all(prime % trial for trial in range(2, isqrt(prime) + 1))
    divisor = prod(factors)
    assert modulus % divisor == 0
    if complete:
        assert modulus == divisor
    return divisor


if __name__ == "__main__":
    calibration = direct_count(2, 17)
    assert split_count(2, 17) == calibration and calibration[1] > 0
    print(f"period=2  calibration_modulus=17  shifting_words={calibration[0]}  hits={calibration[1]}")

    for length, closed_primes, shifting_primes in (
        (4, (97, 257, 673), (97, 257, 577, 673)),
        (5, (5, 5, 13, 41, 61, 1321), (13, 37, 41, 61, 109, 181, 1321, 54001)),
    ):
        check_factors(length, closed_primes, complete=True)
        divisor = check_factors(3 * length, shifting_primes, complete=False)
        words, hits = split_count(length, divisor)
        print(f"period={length}  modulus={divisor}  shifting_words={words}"
              f"  phase_representatives={6 * length * words}  hits={hits}")
        if hits:
            raise ArithmeticError("a phase representative is divisible by the full test modulus")
