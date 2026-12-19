"""Sharp parity-section resolvents with four square-summable branches."""

from math import pi, sqrt

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve


def resolvent(cutoff, h0, h1, h2, omega):
    n = 2 * np.arange(cutoff + 1, dtype=float)
    diagonal = h2 * n * (n - 1) + omega * n
    one = h1 * n[:-1] * np.sqrt((n[:-1] + 1) * (n[:-1] + 2))
    tail = n[:-2]
    two = h0 * np.sqrt((tail + 1) * (tail + 2) * (tail + 3) * (tail + 4))
    matrix = diags((two, one, diagonal - 1j, one, two), (-2, -1, 0, 1, 2), format="csc")
    source = np.zeros(cutoff + 1)
    source[0] = 1
    return spsolve(matrix, source)[0]


def four_simple():
    # P/4 = (rho + rho^(-1))² - 1 on both parities.
    for period in (10, 100, 1000):
        index = 6 * period
        values = [resolvent(k, 1, 0, 1, 2) for k in (index, index + 2)]
        print(f"simple K={index:5d},{index+2:5d}: {values[0]:.8f}, {values[1]:.8f}, "
              f"separation={abs(values[0]-values[1]):.8f}")


def double_and_two_simple():
    # P/4 = (rho + rho^(-1))(rho + rho^(-1) - 2).
    # Keep K even to fix the simple-root rotation to leading order.
    sigma = sqrt(6)
    for period in (12, 30, 60):
        values = []
        for phase in (0, pi):
            index = 2 * round((((2 * pi * period + phase) / (2 * sigma))**2 - 1) / 2)
            wall = -np.exp(2j * sigma * sqrt(index + 1))
            value = resolvent(index, 1, -2, 2, 4)
            values.append(value)
            print(f"double K={index:5d} slow phase={wall:.6f}, vacuum={value:.8f}")
        print(f"separation={abs(values[0]-values[1]):.8f}")


def main():
    four_simple()
    double_and_two_simple()


if __name__ == "__main__":
    main()
