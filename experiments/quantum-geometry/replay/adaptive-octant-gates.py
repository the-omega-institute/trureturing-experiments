"""Certify the one-frame conditional gate maximum and its Robin ray bound.

Run with Python and python-flint 0.9.0. Gate words use arithmetic vertex order.
"""

from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


geometry = run_path(str(Path(__file__).with_name("first-frame-qubit-minimum.py")))
odd_primes = run_path(str(Path(__file__).with_name("robin-first-two-frame-gap.py")))["odd_primes"]


def maximum(cell, octant):
    """Larger generalized eigenvalue of the cell effect relative to the root."""
    area, vector = geometry["effect"](cell)
    total, moment = octant
    dot = geometry["dot"]
    leading = total**2 - dot(moment, moment)
    middle = total * area - dot(moment, vector)
    constant = area**2 - dot(vector, vector)
    return (middle + (middle**2 - leading * constant).sqrt()) / leading


def main():
    ctx.prec = 192
    root = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    octant = geometry["effect"](root)
    cells = {"": root}
    for _ in range(3):
        cells = {word + str(i): child for word, cell in cells.items()
                 for i, child in enumerate(geometry["children"](cell))}
    # Coordinate permutations identify the three repeated-corner cells.
    winners = {"000", "111", "222"}
    for word, cell in cells.items():
        probability = maximum(cell, octant)
        if word in winners:
            assert arb("0.10708946653515287442557") < probability < arb("0.10708946653515287442559")
            print(f"{word}: {probability.str(24)}")
        else:
            assert probability < arb("0.05785")

    beta = arb(10709) / 100000
    suffix_lengths = []
    primes = odd_primes(300_763)
    for limit in (300_000, 300_763):
        modulus = prod(p for p in primes if 5 <= p <= limit)
        bits = modulus.bit_length()
        frames = (bits - 1) // 6
        suffix_lengths.append(frames)
        print(f"primes 5..{limit}: {bits} modulus bits, {frames} suffix frames")
        if limit == 300_000:
            assert bits == 431_431
    first, second = suffix_lengths
    assert (first, second) == (71_905, 72_102)
    assert beta**first < arb(10)**-69765
    # Last range: sum_{i>10^44} i^-1692 <= (10^44)^-1691 / 1691.
    threshold = arb(10)**44
    total = 2 * arb(10)**29 * beta**first + threshold * beta**second + threshold**-1691 / 1691
    assert total < arb(10)**-69736
    print(f"whole-history probability upper bound: {total.str(10)}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled to verify the bounds")
    main()
