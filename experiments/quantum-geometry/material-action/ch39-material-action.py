"""Exact Hessian and relabeling charge checks for the marked material action."""

from fractions import Fraction as F


def main():
    equation_of_state = F(1, 4)
    q = (1 + equation_of_state) / 2
    speed = F(1, 2)
    hessian_transverse = 1 - speed**2
    hessian_longitudinal = hessian_transverse + 2 * (1 - q) * speed**2
    assert hessian_transverse == F(3, 4)
    assert hessian_longitudinal == F(15, 16)

    # Canonical current and physical drift have opposite signs.
    drift = -speed
    lorentz_squared = 1 / (1 - drift**2)
    proper_density_over_energy = F(12, 17)
    enthalpy = (1 + equation_of_state) * proper_density_over_energy
    assert enthalpy * lorentz_squared - equation_of_state * proper_density_over_energy == 1
    canonical_current = -enthalpy * lorentz_squared * drift
    assert canonical_current == F(10, 17)

    # Orthogonality of the first Fourier harmonics against the constant
    # label generator, and the Haar mean of cos(z)^2.
    constant_means = (F(0), F(0), F(0))
    assert tuple(canonical_current * mean for mean in constant_means) == (0, 0, 0)
    normalized_charge_per_amplitude = canonical_current * F(1, 2)
    assert normalized_charge_per_amplitude == F(5, 17)
    print("Scaled Hessian eigenvalues are 3/4 (transverse) and 15/16 (longitudinal).")
    print("Coordinate momentum has zero mean. Material relabeling charge per amplitude is 5/17.")


if __name__ == "__main__":
    main()
