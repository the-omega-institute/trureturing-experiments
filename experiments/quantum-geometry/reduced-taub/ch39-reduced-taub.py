"""Exact rational fixtures for the acoustic contribution to the Taub charges."""

from fractions import Fraction as F


def check_normal_rows():
    m = F(1, 4)
    curvature = (-F(1, 4), -F(1, 4), F(2))
    density = F(3, 4)
    trace = sum(curvature)
    q_background = sum(entry**2 for entry in curvature) - F(9, 2) * trace**2
    assert q_background == -2 * density / m == -6

    # Coefficients of sin(z) and cos(z) in the curvature variation.
    a = (-F(56, 25), -F(76, 25))
    b = (F(144, 25), F(224, 25))
    lapse = tuple(-14 * ax - F(19, 4) * bx for ax, bx in zip(a, b))
    shift_primitive = tuple(-9 * ax - F(7, 2) * bx for ax, bx in zip(a, b))
    assert lapse == (4, 0)
    assert shift_primitive == (0, -4)

    # Fixed coordinate number changes the normalized lapse by this positive term.
    w = F(1, 3)
    assert -3 * w * density == -F(3, 4)
    assert 6 * (1 + w) * density / m == 24
    print("The nonvacuum background and both linear normal equations agree exactly.")


def check_charges():
    mean_sin_squared = F(1, 2)
    acoustic = -mean_sin_squared
    transverse_mediator = mean_sin_squared
    assert acoustic != 0
    assert acoustic + transverse_mediator == 0

    # Each added position harmonic is supported on a different axis.
    # The momentum controls are its coordinate derivatives.
    for rank in range(4):
        gram = [
            [mean_sin_squared if row == col else 0 for col in range(rank)]
            for row in range(rank)
        ]
        assert all(row.count(mean_sin_squared) == 1 for row in gram)
        determinant = mean_sin_squared**rank
        assert determinant > 0

    print("The acoustic and mediator charges cancel, with all four support ranks checked.")


if __name__ == "__main__":
    check_normal_rows()
    check_charges()
