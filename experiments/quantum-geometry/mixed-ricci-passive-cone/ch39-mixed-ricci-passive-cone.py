"""Rational two-field checks of the general passive Schur argument."""

from fractions import Fraction as F


def infrared_schur(speed, light_gradient, mass_square, time_skew, space_skew):
    return light_gradient - speed**2 - (speed * time_skew + space_skew)**2 / mass_square


def pencil_column(wave, frequency, light_gradient, spatial_mix, time_skew, space_skew):
    # The off-diagonal column has independent real and imaginary parts.
    return (light_gradient * wave**2 - frequency**2,
            spatial_mix * wave**2,
            frequency * time_skew + wave * space_skew)


def main():
    mass_square = F(9)
    # A purely temporal skew with principal front one reduces the IR speed.
    assert infrared_schur(F(3, 5), F(1), mass_square, F(4), F(0)) == 0
    assert infrared_schur(F(1), F(1), mass_square, F(4), F(0)) == -F(16, 9)

    light_gradient, heavy_gradient = F(1), F(1, 2)
    time_skew, space_skew = F(2), F(-2)
    assert 0 < heavy_gradient < light_gradient == 1
    assert infrared_schur(F(1), light_gradient, mass_square, time_skew, space_skew) == 0
    for wave in map(F, (0, F(1, 3), 1, 7)):
        assert pencil_column(wave, wave, light_gradient, F(0), time_skew, space_skew) == (0, 0, 0)
        if wave:
            assert pencil_column(
                wave, wave + F(1, 4), light_gradient, F(0), time_skew, space_skew
            )[2] == F(1, 2)
    # At a finite crossing, inverting the full frequency derivative
    # can give a mixed residue even though the pure light overlap is zero.
    crossing_mass, crossing_gradient, skew = F(1, 4), F(3, 4), F(1, 4)
    assert crossing_mass + crossing_gradient - 1 == 0
    assert -skew / (4 - skew**2) == -F(4, 63)
    print("Temporal mixing lowers the infrared speed to 3/5 in the first fixture.")
    print("Unit-speed saturation in the second fixture gives an exactly pure light pole.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
