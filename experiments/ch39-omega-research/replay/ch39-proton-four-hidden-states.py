"""Enumerate all Fourier products supported by the positive four-state example."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod


def harmonic(freqs):
    total = F(0)
    for h in range(4):
        first = F((-1)**h, 4) if freqs[0] else F(1)
        other = prod(F(h, 12) if k else F(1) for k in freqs[1:])
        total += F(comb(3, h), 8)*first*other
    return total


if __name__ == "__main__":
    counts = [0]*5
    for freqs in product((-1, 0, 1), (-3, 0, 3), (-3, 0, 3), (-3, 0, 3)):
        if sum(freqs) % 3:
            support = sum(k != 0 for k in freqs)
            value = harmonic(freqs)
            if value:
                counts[support] += 1
                assert value == F(-1, 9216)
    assert counts == [0, 0, 0, 0, 16]
    print("Nonzero charged modes by support size:", counts)
    print("Four-site charged harmonic:", harmonic((1, 3, 3, 3)))
