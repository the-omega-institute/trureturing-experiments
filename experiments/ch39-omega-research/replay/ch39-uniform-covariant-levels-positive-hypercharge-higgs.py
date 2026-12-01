#!/usr/bin/env python3
"""Check the explicit spectral, hypercharge and Higgs bounds with rational arithmetic."""

from fractions import Fraction as F


def arctan_partial(x, terms):
    return sum((-1)**k * x**(2*k + 1) / (2*k + 1) for k in range(terms))


def main():
    if not __debug__:
        raise RuntimeError("Run this certificate with assertions enabled.")

    # Machin's formula with even/odd alternating sums directed outwards.
    pi_lower = 16 * arctan_partial(F(1, 5), 4) - 4 * arctan_partial(F(1, 239), 3)
    pi_upper = 16 * arctan_partial(F(1, 5), 5) - 4 * arctan_partial(F(1, 239), 2)
    assert F(157, 50) < pi_lower < pi_upper < F(22, 7)

    dimension, grid_side, charge = 4, 4, 3
    radius = F(1, 12)
    levels = grid_side**dimension
    # Five integer entries of a nonzero lattice lift have at least four unequal pairs.
    primal_min_squared = F(4, 5)
    center_distance_squared = primal_min_squared / grid_side**2
    assert (2 * radius)**2 < center_distance_squared == F(1, 20)
    assert levels == 256

    # Integrating either endpoint at fixed t costs at most 2**4 in the Jacobian.
    jacobian_cost = 2**dimension
    radial_constant = F(2**2, 2) * F(1, 2) * jacobian_cost
    assert radial_constant == 16
    ball_volume_over_pi_squared = radius**dimension / 2
    cutoff_mass_fraction = F(1, 2)**dimension
    curvature_energy_over_pi_squared = 8 * charge
    rayleigh_bound = (
        (2 / radius)**2
        + radial_constant * radius**2 * curvature_energy_over_pi_squared
        / ball_volume_over_pi_squared
    ) / cutoff_mass_fraction
    mass_factor = 213
    assert rayleigh_bound == 1778688
    assert rayleigh_bound < (2 * pi_lower * mass_factor)**2

    mu_0, mu_min = 10**3, 10**13
    max_time, mass_divisor = 32, 8
    assert max_time * mu_0**2 <= mu_min**2
    assert F(max_time, mass_divisor**2) == F(1, 2)
    # log(2) > 2/3 follows by integrating 2/(1-t**2) from 0 to 1/3.
    log_time_lower = 5 * F(2, 3)
    assert max_time == 2**5
    exposure_lower = (log_time_lower - F(max_time - 1, mass_divisor**2)) / 2
    assert exposure_lower == F(547, 384) > F(7, 5)

    g1_lower = F("0.467453") - F("0.000027")
    u_hypercharge = F(-4, 6)
    u_beta = F(4, 3) * F(3, 5) * u_hypercharge**2 * 3
    assert u_beta == F(16, 15)
    bare_inverse_upper = 4 * pi_upper / g1_lower**2
    subtraction_lower = levels * u_beta * exposure_lower / (2 * F(22, 7))
    assert bare_inverse_upper < 58
    assert subtraction_lower == F(30632, 495) > 58
    kk_divisor = mass_divisor * mass_factor
    assert kk_divisor == 1704 and F(mu_min, kk_divisor) > 5_860_000_000

    # The two necessary arcs respectively bound dist(3d+1/2,Z) by 3r and r.
    arc_radius = F(2097, 125000)
    h_distance_lower = F(1, 2) - max(3 * arc_radius, arc_radius)
    assert h_distance_lower == F(56209, 125000) > 0
    h_mass_factor = F(127, 200)
    assert 2 * h_distance_lower**2 > h_mass_factor**2
    h_over_mu = h_mass_factor / kk_divisor
    assert h_over_mu * mu_min > 3_720_000_000
    mu_if_light = 130 / h_over_mu
    assert mu_if_light == F(44304000, 127) < 348_851 < mu_min

    # A complex scalar doublet is one weak fundamental with Y=1/2.
    higgs_beta = (F(1, 3) * F(3, 5) * F(1, 2)**2 * 2, F(1, 6), F(0))
    j_projection = (F(23, 6), -F(111, 10), F(109, 15))
    v_projection = (F(2, 3), -F(6, 5), F(8, 15))
    assert higgs_beta == (F(1, 10), F(1, 6), F(0))
    assert sum(w * b for w, b in zip(j_projection, higgs_beta)) == -F(22, 15)
    assert sum(w * b for w, b in zip(v_projection, higgs_beta)) == -F(2, 15)
    assert F(41, 10) - higgs_beta[0] == 4

    print(f"{levels} disjoint balls: center distance squared >= {center_distance_squared}")
    print(f"lambda_{levels} <= {rayleigh_bound}; m_{levels} < {mass_factor} M_KK")
    print(f"At m <= mu/{mass_divisor}: W > {exposure_lower}; U subtraction > {subtraction_lower}")
    print(f"Fixed 1 TeV boundary: A1 < 58 before tower subtraction; M_KK > mu/{kk_divisor}")
    print(f"Spin 0011: dist(3d,Z) > {h_distance_lower}; m_H > {h_mass_factor} M_KK")
    print(f"At mu >= {mu_min} GeV: m_H > 3720000000 GeV")
    print(f"At m_H <= 130 GeV: mu < {mu_if_light} GeV < 348851 GeV")


if __name__ == "__main__":
    main()
