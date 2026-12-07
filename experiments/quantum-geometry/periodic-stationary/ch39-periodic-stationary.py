"""Rational checks of the periodic scalar threshold and mode covariance."""

from fractions import Fraction


def scalar_schur(beta: Fraction, momentum_squared: Fraction) -> Fraction:
    mass_squared = speed_squared = Fraction(1, 2)
    diagonal = mass_squared + speed_squared * momentum_squared
    # In the original scalar metric coordinate at alpha=1, the wave
    # pivot is 2 K² and the off-diagonal entry is 2 K beta.
    pivot = 2 * momentum_squared
    cross_squared = 4 * momentum_squared * beta**2
    mediator_pivot = diagonal + beta**2
    determinant = pivot * mediator_pivot - cross_squared
    assert determinant / pivot == diagonal - beta**2
    assert determinant / pivot == diagonal * (1 - beta**2 / diagonal)
    return determinant / pivot


def check_transverse_energy(beta: Fraction) -> None:
    speed_a_squared = Fraction(3, 4)
    mass_squared = speed_squared = Fraction(1, 2)
    momentum_squared = Fraction(1)
    wave_stiffness = speed_a_squared * momentum_squared
    mediator_stiffness = mass_squared + speed_squared * momentum_squared
    # The only off-diagonal energy block is between X and p_A. Its
    # Schur pivot on eliminating p_A is the bare mediator stiffness.
    mixed_block_determinant = (mediator_stiffness + beta**2) - beta**2
    assert wave_stiffness > 0
    assert mixed_block_determinant == mediator_stiffness > 0


def check_harmonic_covariance(frequency: Fraction) -> None:
    position_variance = 1 / (2 * frequency)
    momentum_variance = frequency / 2
    assert position_variance * momentum_variance == Fraction(1, 4)

    # Quarter-period evolution sends (q,p) to (p/omega,-omega*q).
    assert momentum_variance / frequency**2 == position_variance
    assert frequency**2 * position_variance == momentum_variance
    # W(t,0) = -i/(2 omega) at this time. Subtract its transpose.
    antisymmetric_imaginary_coefficient = -2 * position_variance
    assert antisymmetric_imaginary_coefficient == -1 / frequency


def main() -> None:
    for beta, expected in (
        (Fraction(3, 4), Fraction(7, 16)),
        (Fraction(1), Fraction(0)),
        (Fraction(5, 4), Fraction(-9, 16)),
    ):
        assert scalar_schur(beta, Fraction(1)) == expected
        check_transverse_energy(beta)
        print(f"beta={beta}: K=1 scalar Schur pivot {expected}")

    beta = Fraction(3, 4)
    assert beta**2 / Fraction(1, 2) == Fraction(9, 8)
    assert scalar_schur(beta, Fraction(1, 16)) == Fraction(-1, 32)
    assert scalar_schur(beta, Fraction(1, 8)) == 0
    assert scalar_schur(beta, Fraction(1, 4)) == Fraction(1, 16)
    check_harmonic_covariance(Fraction(3, 2))
    print("critical squared momentum 1/8; oscillator normalization verified")


if __name__ == "__main__":
    main()
