"""Exact pole, gradient and static checks for the two-field TT model."""

from fractions import Fraction as F


def main():
    speed_h2 = speed_x2 = F(1, 2)
    mixing = F(1, 8)
    mass2 = F(3, 4)
    matter = F(2)

    front_low, front_high = speed_h2 - mixing, speed_h2 + mixing
    assert 0 < front_low == F(3, 8) < front_high == F(5, 8) < 1
    # The gradient matrix has eigenvalues 1/2 ± 1/8.
    assert front_low * front_high == speed_h2 * speed_x2 - mixing**2

    wave2 = F(4)
    diagonal_h = speed_h2 * wave2
    diagonal_x = mass2 + speed_x2 * wave2
    off_diagonal = mixing * wave2
    pole_low, pole_high = F(7, 4), F(3)
    assert pole_low + pole_high == diagonal_h + diagonal_x
    assert pole_low * pole_high == diagonal_h * diagonal_x - off_diagonal**2
    assert (pole_low - diagonal_h) / off_diagonal == F(-1, 2)

    curvature_coupling = -2 * mixing
    low_energy_vertex = curvature_coupling * matter / mass2
    curvature_square_lagrangian = curvature_coupling**2 / (2 * mass2)
    static_h = diagonal_h - off_diagonal**2 / diagonal_x
    assert low_energy_vertex == F(-2, 3)
    assert curvature_square_lagrangian == F(1, 24) > 0
    assert static_h == F(21, 11) > 0

    # For a unit infrared h speed, det(I - C) is negative for every nonzero mixing.
    luminal_h, other_speed2, other_mixing = F(1), F(1, 2), F(1, 4)
    assert luminal_h * other_speed2 - other_mixing**2 > 0
    assert (1 - luminal_h) * (1 - other_speed2) - other_mixing**2 == F(-1, 16)
    print("Subluminal fixture: squared front speeds 3/8 and 5/8, squared poles 7/4 and 3.")
    print("Unit infrared tensor speed forces a wider front with nonzero spatial mixing.")
    print("Static elimination gives a positive Lagrangian curvature-square coefficient 1/24.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
