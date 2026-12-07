"""Exact small-momentum rate fixture with a dispersive clock pole."""

from fractions import Fraction as F


def main():
    wave, omega = F(1), F(5, 4)
    light_mass, light_energy = F(4, 3), F(5, 3)
    heavy_mass = F(35, 12)
    dispersion = F(9, 16)
    trace_kinetic, regulator = F(54), F(243, 128)
    assert dispersion == 16 * regulator / trace_kinetic
    assert omega**2 == wave**2 + dispersion * wave**4
    assert light_energy**2 == light_mass**2 + wave**2
    assert heavy_mass == light_energy + omega
    group_speed = (wave + 2 * dispersion * wave**3) / omega
    assert group_speed == F(17, 10) > 1

    # These coefficients have the common factor lambda_s²/pi removed.
    coefficient = wave**8 / (6 * heavy_mass * omega * (light_energy * group_speed + wave))
    equivalent = wave**7 / (6 * heavy_mass * (heavy_mass + 2 * light_energy * dispersion * wave**2))
    assert coefficient == equivalent == F(48, 4025)
    linear_wave = (heavy_mass**2 - light_mass**2) / (2 * heavy_mass)
    linear_coefficient = linear_wave**7 / (6 * heavy_mass**2)
    assert linear_wave == F(323, 280) > wave
    assert coefficient < linear_coefficient

    print(f"Dispersive clock fixture: pi * leading coefficient / lambda_s^2 = {coefficient}.")
    print("The linear-dispersion coefficient for the same masses is larger.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
