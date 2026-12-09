#!/usr/bin/env python3
"""Replay two Fourier calculations for the marked mixed density."""

from fractions import Fraction


def solve_cutoff(size):
    """Solve (1 + P_N D(1+cos x)D P_N)u = e_1 on the positive modes."""
    diagonal = [Fraction(1 + n * n) for n in range(1, size + 1)]
    off_diagonal = [Fraction(n * (n + 1), 2) for n in range(1, size)]
    source = [Fraction(1)] + [Fraction(0)] * (size - 1)
    reduced_diagonal = diagonal.copy()
    solution = source.copy()
    for index, entry in enumerate(off_diagonal):
        multiplier = entry / reduced_diagonal[index]
        reduced_diagonal[index + 1] -= multiplier * entry
        solution[index + 1] -= multiplier * solution[index]
    solution[-1] /= reduced_diagonal[-1]
    for index in reversed(range(size - 1)):
        solution[index] -= off_diagonal[index] * solution[index + 1]
        solution[index] /= reduced_diagonal[index]
    for index, value in enumerate(solution):
        row = diagonal[index] * value
        if index:
            row += off_diagonal[index - 1] * solution[index - 1]
        if index < size - 1:
            row += off_diagonal[index] * solution[index + 1]
        assert row == source[index]
    return solution


def check_cutoff_resolvent():
    for size in (8, 16, 32, 64, 128, 256):
        values = solve_cutoff(size)
        tail = Fraction(0)
        for n in range(size, 0, -1):
            tail += Fraction(1, n**2 * (n + 1)**2)
            assert values[n - 1] == 2 * (-1)**(n - 1) * n * tail
        # The omitted n=N+1 row is the only contribution to the full residual.
        residual = abs(Fraction(size * (size + 1), 2) * values[-1])
        assert residual == Fraction(1, size + 1)
        print(f"N={size:3d}  certified resolvent error <= {residual}")


def multiply(first, second):
    return tuple(
        tuple(sum(first[row][k] * second[k][column] for k in range(2))
              for column in range(2))
        for row in range(2)
    )


def check_translation_commutator():
    # Removing the scalar diagonal and dividing by the nonzero c gives X and Y.
    x_matrix = ((0, 1), (1, 0))
    y_matrix = ((0, -1j), (1j, 0))
    xy = multiply(x_matrix, y_matrix)
    yx = multiply(y_matrix, x_matrix)
    commutator = tuple(tuple(a - b for a, b in zip(x_row, y_row))
                       for x_row, y_row in zip(xy, yx))
    assert commutator == ((2j, 0), (0, -2j))
    print("N=1  cutoff commutator divided by c^2 = diag(2i,-2i)")


if __name__ == "__main__":
    check_cutoff_resolvent()
    check_translation_commutator()
