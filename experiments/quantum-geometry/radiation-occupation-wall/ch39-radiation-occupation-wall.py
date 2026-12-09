"""Hard occupation sections of a representative two-direction Wick quartic."""

from math import sqrt

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve


def vacuum_resolvent(cutoff):
    # Even sector n=2k, with omega=4. The ascending Wick monomials are
    # a†⁴, -3 a†³ a, and 2 a†² a², with the lowering terms by adjunction.
    n = 2 * np.arange(cutoff + 1, dtype=float)
    diagonal = 2 * n * (n - 1) + 4 * n
    n_one = n[:-1]
    one = -3 * n_one * np.sqrt((n_one + 1) * (n_one + 2))
    n_two = n[:-2]
    two = np.sqrt((n_two + 1) * (n_two + 2) * (n_two + 3) * (n_two + 4))
    matrix = diags((two, one, diagonal - 1j, one, two), (-2, -1, 0, 1, 2), format="csc")
    vacuum = np.zeros(cutoff + 1)
    vacuum[0] = 1
    return spsolve(matrix, vacuum)[0]


def main():
    growing = (3 + sqrt(5)) / 2
    # The real projective directions correspond to parity transfer roots ±i.
    # Their powers both equal k^-1 when omega=4.
    factor = -(1j - growing) / (-1j - growing)
    assert abs(abs(factor) - 1) < 1e-14
    for even in (40, 120, 400, 1200, 4000):
        values = []
        for cutoff in (even, even + 1):
            phase = factor * (-1)**(cutoff + 1)
            value = vacuum_resolvent(cutoff)
            values.append(value)
            print(f"K={cutoff:4d} wall={phase:.8f} vacuum={value:.10f}")
        print(f"separation={abs(values[0] - values[1]):.8f}")


if __name__ == "__main__":
    main()
