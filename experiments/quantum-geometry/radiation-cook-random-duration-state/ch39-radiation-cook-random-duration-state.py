"""Exact finite spectral examples for the time-averaged state and erasure readout."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


SOURCE_DIGEST = "0e91486eafa1dbf5d39dfcd0bb38eed9a9e89b7cc8c6726468a0cd8fbc099e3f"


def check_source():
    parser = argparse.ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent / "radiation-four-standing-active-cook-squeeze"
    parser.add_argument("--source", type=Path, default=sibling / "README.md")
    source = parser.parse_args().source
    actual = sha256(source.read_bytes()).hexdigest()
    assert actual == SOURCE_DIGEST, f"{source} has SHA-256 {actual}, expected {SOURCE_DIGEST}"


def exact_average(low_amplitude, upper_amplitude, levels):
    """Integrate integer-frequency phases uniformly on [0, 2π]."""
    low_mass = low_amplitude**2
    upper_mass = upper_amplitude**2
    total = low_mass + upper_mass
    normalized_low = low_mass / total
    normalized_upper = upper_mass / total

    # The common zero-frequency sector retains its coherent two-dimensional block.
    low_block = ((normalized_low / 2, normalized_low / 2),
                 (normalized_low / 2, normalized_low / 2))
    # Each nonzero, distinct integer frequency integrates orthogonally.
    upper_diagonal = (normalized_upper / levels,) * levels
    trace = low_block[0][0] + low_block[1][1] + sum(upper_diagonal)
    purity = sum(entry**2 for row in low_block for entry in row)
    purity += sum(entry**2 for entry in upper_diagonal)
    assert trace == 1
    assert purity == normalized_low**2 + normalized_upper**2 / levels
    assert sum(upper_diagonal) == normalized_upper
    receiver = (low_block, normalized_upper)
    assert receiver[0][0][1] == normalized_low / 2
    assert receiver[0][0][0] + receiver[0][1][1] + receiver[1] == 1
    return normalized_low, normalized_upper, purity


def check():
    cases = 0
    for low_amplitude, upper_amplitude in ((Q(0), Q(1)), (Q(3), Q(4)), (Q(2), Q(7)), (Q(1), Q(0))):
        previous = 2
        for levels in (1, 2, 4, 8, 32, 128, 512):
            low, upper, purity = exact_average(low_amplitude, upper_amplitude, levels)
            assert low**2 <= purity <= previous
            assert purity - low**2 == upper**2 / levels
            previous = purity
            cases += 1
    # A point mass at duration 2π preserves all phases of the same integer spectrum.
    # The orthogonal upper part has purity one in this pure input.
    _, upper, distributed_purity = exact_average(Q(0), Q(1), 16)
    assert upper == 1 and distributed_purity == Q(1, 16)
    assert distributed_purity < 1
    return cases


if __name__ == "__main__":
    check_source()
    print(f"{check()} exact spectral-state examples passed")
