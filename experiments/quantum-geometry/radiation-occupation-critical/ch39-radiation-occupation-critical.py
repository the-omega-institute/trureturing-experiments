"""Hard sections in two representative critical Wick Hamiltonians."""

from math import pi, sqrt

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve


def resolvent(cutoff, width):
    # Odd oscillator parity n=2k+1 avoids the isolated n=0 component
    # in the width-one symbol. Use the initial odd vector as the source.
    n = 2 * np.arange(cutoff + 1, dtype=float) + 1
    if width == 1:
        # -q² p² - p⁴, normally ordered, plus N.
        diagonal = -2 * n * (n - 1) + n
        one = n[:-1] * np.sqrt((n[:-1] + 1) * (n[:-1] + 2))
        bands = (one, diagonal - 1j, one)
        offsets = (-1, 0, 1)
    else:
        # -q² p² - 2p⁴, normally ordered, plus N.
        diagonal = -3.5 * n * (n - 1) + n
        one = 2 * n[:-1] * np.sqrt((n[:-1] + 1) * (n[:-1] + 2))
        tail = n[:-2]
        two = -0.25 * np.sqrt((tail + 1) * (tail + 2) * (tail + 3) * (tail + 4))
        bands = (two, one, diagonal - 1j, one, two)
        offsets = (-2, -1, 0, 1, 2)
    matrix = diags(bands, offsets, format="csc")
    source = np.zeros(cutoff + 1)
    source[0] = 1
    return spsolve(matrix, source)[0]


def main():
    for width in (1, 2):
        for period in (8, 16, 32, 64):
            values = []
            for offset in (0, pi):
                cutoff = round(((2 * pi * period + offset) / 4)**2 - 1)
                phase = -np.exp(4j * sqrt(cutoff + 1))
                value = resolvent(cutoff, width)
                values.append(value)
                print(f"width={width} K={cutoff:5d} wall={phase:.6f} resolvent={value:.8f}")
            print(f"separation={abs(values[0] - values[1]):.8f}")


if __name__ == "__main__":
    main()
