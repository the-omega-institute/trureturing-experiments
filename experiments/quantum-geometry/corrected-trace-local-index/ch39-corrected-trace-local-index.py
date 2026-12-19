#!/usr/bin/env python3
"""Check the index and interval compression for a rank-one covariance remainder."""

from math import fsum, log1p


def relative_eigenvalue(lower, upper, cells):
    """Use normalized cell coordinates to compress p=1+t and K(t,s)=-2."""
    spacing = (upper - lower) / cells
    diagonal = [1 + lower + (cell + 0.5) * spacing for cell in range(cells)]
    return -2 * spacing * fsum(1 / entry for entry in diagonal)


def main():
    windows = ((0.0, 1.0), (0.0, 0.25), (0.5, 0.75))
    expect_negative = (True, False, False)
    for index, (lower, upper) in enumerate(windows):
        exact = -2 * (log1p(upper) - log1p(lower))
        coarse = relative_eigenvalue(lower, upper, 32)
        fine = relative_eigenvalue(lower, upper, 128)
        assert abs(fine - exact) < abs(coarse - exact)
        assert abs(fine - exact) < 1e-5
        assert (fine < -1) == expect_negative[index]
        if not expect_negative[index]:
            schur_lower_bound = 1 + lower - 2 * (upper - lower)
            assert schur_lower_bound > 0
        print(f"I=[{lower:g},{upper:g}] relative eigenvalue {fine:.9f}, exact {exact:.9f}")


if __name__ == "__main__":
    main()
