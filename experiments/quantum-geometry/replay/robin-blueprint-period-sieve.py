"""Certify strict Robin positivity for rooted blueprint periods of at most five frames.

Run python3 robin-blueprint-period-sieve.py. The sentinel is 1, the initial
vertex offset is 0. The raw-endpoint certificate covers periods up to five.
The zero-extension certificate covers periods one and two by default. Pass
--three-frame-rays to include the complete three-frame search. In
both cases the strict Robin inequality is asserted for addresses above 5040.
Hertlein's Theorems 1 and 2 and Axler's Theorem 3 give the necessary divisors.
"""

import argparse
from itertools import product
from math import gcd


PRIMES = (3, 5, 7, 11, 13, 17, 19, 23)
TWO_POWER = 2**20


def candidate_words(length):
    """All rooted rotations containing the required cyclic substring 21|21|21."""
    words = set()
    for extra in product(range(64), repeat=length - 3):
        word = (21, 21, 21) + extra
        for start in range(length):
            words.add(word[start:] + word[:start])
    return words


def arithmetic_substep(branch, offset):
    """Return the arithmetic digit and the new cyclic offset for a blueprint child."""
    if branch == 0:
        return 3, offset
    corner = (offset + branch - 1) % 3
    return corner, corner


def arithmetic_period(word):
    """Translate from the sentinel until the cyclic vertex offset returns to 0."""
    gates = []
    offset = 0
    for _ in range(3):
        for gate in word:
            converted = 0
            for shift in (4, 2, 0):
                branch = (gate >> shift) & 3
                digit, offset = arithmetic_substep(branch, offset)
                converted = 4 * converted + digit
            gates.append(converted)
        if offset == 0:
            return gates
    raise AssertionError("the three cyclic vertex offsets did not close")


def zero_hits(start, multiplier, increment, prime):
    """Return the congruence class of iteration counts yielding zero, if any."""
    first = residue = start % prime
    hit = None
    for step in range(1, prime + 1):
        if residue == 0:
            hit = step - 1
        residue = (multiplier * residue + increment) % prime
        if residue == first:
            return None if hit is None else (hit, step)
    raise AssertionError("an invertible affine map must close its orbit")


def intersect(left, right):
    a, m = left
    b, n = right
    common = gcd(m, n)
    if (b - a) % common:
        return None
    scale = n // common
    offset = (b - a) // common * pow(m // common, -1, scale) % scale
    return a + m * offset, m * scale


def certify(length, words, primes, *, zero_extensions=False):
    word_count = phase_count = 0
    survivors = [0] * len(primes)
    for word in words:
        word_count += 1
        gates = arithmetic_period(word)
        size = len(gates)
        phase_count += size
        multiplier = 64**size
        addresses = [1]
        for digit in gates + gates:
            addresses.append(64 * addresses[-1] + digit)

        for phase in range(size):
            start = addresses[phase]
            following = addresses[phase + size]
            # In the raw-endpoint scan size >= 4, so iterations have the same last
            # 20 bits. The initial endpoint either shares those bits (phase
            # >= 4) or is smaller than 2**20, and hence cannot be divisible.
            if not zero_extensions and following % TWO_POWER:
                assert start % TWO_POWER
                continue
            increment = following - multiplier * start
            indices = (0, 1)
            for i, prime in enumerate(primes):
                hits = zero_hits(start, multiplier, increment, prime)
                if hits is None:
                    break
                indices = intersect(indices, hits)
                if indices is None:
                    break
                survivors[i] += 1
    scope = "zero_extensions" if zero_extensions else "raw_endpoints"
    print(f"{scope}  period={length}  rooted_words={word_count}  phases={phase_count}"
          f"  primes={primes}  surviving_phases={survivors}")
    if survivors[-1]:
        raise ArithmeticError("some phases still pass every necessary divisor")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--three-frame-rays", action="store_true",
                        help="also check every three-frame word and all its arithmetic zero extensions")
    options = parser.parse_args()

    # For shorter periods the cyclic substring forces the all-21 word.
    # Its arithmetic digits are all zero, so every endpoint is a power of 2.
    assert arithmetic_period((21,)) == [0]
    print(f"periods=1..3  only_candidate=all-21  missing_prime=3  primes={PRIMES}")
    for length in (4, 5):
        certify(length, candidate_words(length), PRIMES)

    # Multiplication by 64 preserves each odd divisibility condition. Include
    # every word and phase, even those with small 2-adic valuation.
    for length, primes in ((1, PRIMES[:5]), (2, PRIMES + (29,))):
        certify(length, product(range(64), repeat=length), primes, zero_extensions=True)
    if options.three_frame_rays:
        certify(3, product(range(64), repeat=3), PRIMES + (29, 31), zero_extensions=True)
