"""Exact covariance fixtures for the two ordinary spatial Wick squares."""

from fractions import Fraction as F


def wick_variance(covariance):
    return 2 * sum(entry**2 for row in covariance for entry in row)


def cutoff_floor(bracket_scale, cutoff):
    sum_fourth = F(
        cutoff * (cutoff + 1) * (2 * cutoff + 1) * (3 * cutoff**2 + 3 * cutoff - 1), 30
    )
    assert sum_fourth == sum(mode**4 for mode in range(1, cutoff + 1))
    return 2 * bracket_scale**2 * sum_fourth


def check_saturation(bracket_scale, cutoff):
    # One entry for sine and one for cosine at each nonzero mode.
    diagonal = [bracket_scale * mode**2 / 2 for mode in range(1, cutoff + 1) for _ in range(2)]
    covariance = [
        [variance if row == col else 0 for col in range(len(diagonal))]
        for row, variance in enumerate(diagonal)
    ]
    assert 2 * wick_variance(covariance) == cutoff_floor(bracket_scale, cutoff)


def check_correlated_pair():
    # Add positive common Gaussian position noise to two canonical pairs.
    bracket_scale = F(2)
    a = ((F(3, 2), F(1, 2)), (F(1, 2), F(3, 2)))
    v = ((F(1), F(0)), (F(0), F(1)))
    # The added position noise has matrix 1/2 times the rank-one all-ones matrix.
    assert a[0][0] - 1 == a[1][1] - 1 == a[0][1] == F(1, 2)
    assert wick_variance(a) + wick_variance(v) == 14
    assert cutoff_floor(bracket_scale, 1) == 8


if __name__ == "__main__":
    for cutoff in (1, 2, 5, 12):
        check_saturation(F(3, 2), cutoff)
    check_correlated_pair()
    print("The exact Wick bound is attained at four tested cutoffs.")
    print("Positive off-diagonal Gaussian noise raises the variance above the floor.")
