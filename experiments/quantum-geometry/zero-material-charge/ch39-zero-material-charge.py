"""Exact fixtures for the pressure action and zero material charge."""

from fractions import Fraction


def check_pressure_action():
    # For w=1/3 and C=3/4, the pressure is H**4/4 and its derivative is H**3.
    w = Fraction(1, 3)
    coefficient = Fraction(3, 4)
    enthalpy = Fraction(2)
    number = enthalpy**3
    pressure = enthalpy**4 / 4
    energy = coefficient * enthalpy**4
    assert pressure == w * energy
    assert enthalpy * number == energy + pressure

    time_entry = -number / (enthalpy * w)
    space_entry = number / enthalpy
    assert -space_entry / time_entry == w
    print("Pressure Legendre identities hold and squared sound speed is 1/3.")


def check_circulation():
    # Uniform drift with periods and charges normalized by coordinate volume as appropriate.
    enthalpy = Fraction(2)
    number = Fraction(8)
    speed = Fraction(3, 5)
    gamma = Fraction(5, 4)
    assert gamma**2 * (1 - speed**2) == 1
    number_density = number * gamma
    alpha_x = enthalpy * gamma * speed
    # The constant one-form alpha_x dx is closed and has this nonzero
    # normalized x-period. The constant target generator detects it.
    assert alpha_x == Fraction(3, 2)
    assert -number_density * alpha_x == -15
    print("The curl-free drift has a nonzero normalized translation relabeling charge.")


def check_canonical_pairing():
    number_density = Fraction(5, 4)
    # In the variation xi=sin(x)∂x, delta D=D*cos(x). Pair with phi=cos(x).
    # Order the potential variation first. The common symplectic pairing
    # uses averages of sin² and cos² in the two descriptions.
    mean_sin_squared = Fraction(1, 2)
    mean_cos_squared = Fraction(1, 2)
    label_pairing = number_density * mean_sin_squared
    scalar_pairing = number_density * mean_cos_squared
    assert label_pairing == scalar_pairing == Fraction(5, 8)
    print("The two canonical Fourier pairings agree exactly.")


if __name__ == "__main__":
    check_pressure_action()
    check_circulation()
    check_canonical_pairing()
