# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.8.0"]
# ///
"""Verify the finite phase-cell construction for the all-ordinate additive bound."""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

gate = run_path(str(Path(__file__).with_name("zero-clock-orthogonal-support.py")))
primes = (2, 3, 5, 7, 11, 13)


def cells():
    """First signs are free. Among the second signs only the prime two is free."""
    for first in product((0, 1), repeat=6):
        for second_two in (0, 1):
            address = 0
            centers = []
            for coordinate, (prime, minus) in enumerate(zip(primes, first, strict=True)):
                side, axis = divmod(coordinate, 3)
                bit = 6 * side + axis
                second = second_two if coordinate == 0 else 0
                address |= (minus << bit) | (second << (bit + 3))
                # Center in units of pi/8. Positive doubled signs have radius
                # pi/4 around 0 or pi. Negative ones have radius pi/8.
                center = ((5 if minus else 3) if second else (8 if minus else 0))
                centers.append((center, 1 if second else 2, minus, second, prime))
            yield address, centers


def main():
    ctx.prec = 128
    cap = arb.pi() / (4 * arb(13).log())
    assert arb("0.3062041599818314") < cap < arb("0.3062041599818316")
    counts = Counter()
    for address, centers in cells():
        for center, radius, first, second, prime in centers:
            for offset in (-radius, 0, radius):
                # Evaluate at the center and half way to both angular boundaries.
                # Exact integer residues give the signs of the two cosines.
                phase = (2 * center + offset) % 32
                assert (8 < phase < 24) == bool(first)
                assert (8 < 2 * phase % 32 < 24) == bool(second)
            cuts = (2, 4, 6, 10, 12, 14)
            distance = min(min((center - cut) % 16, (cut - center) % 16) for cut in cuts)
            assert distance == radius
            if prime == 13:
                assert radius == 2
            else:
                assert radius * arb.pi() / (8 * arb(prime).log()) > cap
        counts[gate["rotor_class"](address)] += 1
    assert counts.pop(None) == 96 and len(counts) == 32
    assert set(counts.values()) == {1}
    # The three slow clocks alone can keep the left rotor inactive at the endpoint.
    left_bits = 1
    assert gate["words"][left_bits][0] == 0
    assert all(arb.pi() / (4 * arb(p).log()) > cap for p in primes[:3])
    for address in range(4096):
        if gate["rotor_class"](address) is not None:
            assert all(gate["rotor_class"](address ^ (1 << bit)) is None for bit in range(12))
    print("Additive supremum", cap)
    print("128 phase boxes: 32 distinct active classes, 96 inactive addresses")


if __name__ == "__main__":
    main()
