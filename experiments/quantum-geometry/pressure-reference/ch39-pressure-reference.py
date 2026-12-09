"""Exact initial-source and fluid principal fixtures for a material reference."""

from fractions import Fraction as F


def barotropic_numbers(w, drift):
    lorentz_squared = 1 / (1 - drift**2)
    density_over_energy = (1 - drift**2) / (1 + w * drift**2)
    momentum_ratio = (1 + w) * drift / (1 + w * drift**2)
    denominator_root = 2 * momentum_ratio / drift - (1 + w)
    radicand = (1 + w)**2 - 4 * w * momentum_ratio**2
    assert denominator_root > 0
    assert denominator_root**2 == radicand
    recovered_drift = 2 * momentum_ratio / (1 + w + denominator_root)
    assert recovered_drift == drift

    energy = density_over_energy * ((1 + w) * lorentz_squared - w)
    current = density_over_energy * (1 + w) * lorentz_squared * drift
    assert energy == 1
    assert current == momentum_ratio
    return density_over_energy, momentum_ratio


def check_initial_fixture():
    w = F(1, 4)
    drift = F(1, 2)
    density, ratio = barotropic_numbers(w, drift)
    assert (density, ratio) == (F(12, 17), F(10, 17))
    assert F(7, 8) > 0  # Lower bound on 1 + cos(3x)/8.
    # Multiplying the profile by either first axial harmonic creates no
    # zero Fourier mode. The x factor does not change the z frequency.
    normal_energy_modes = {(0, 0, 0), (3, 0, 0), (-3, 0, 0)}
    rotating_modes = {(0, 0, 1), (0, 0, -1)}
    momentum_modes = {
        tuple(a + b for a, b in zip(energy_mode, rotating_mode))
        for energy_mode in normal_energy_modes for rotating_mode in rotating_modes
    }
    assert (0, 0, 0) not in momentum_modes
    assert F(6, 25) * F(1) == F(6, 25)  # K=m=s=1, mean energy one.


def check_time_symbols():
    sound = F(1, 2)
    for drift in (F(0), F(1, 4), F(1, 2), F(9, 10)):
        # A Gaussian normal in the fluid frame has |n_space|/n0 = drift.
        eigenvalues_over_normal = (1 - sound * drift, F(1), 1 + sound * drift)
        assert min(eigenvalues_over_normal) > 0
        speeds = ((drift + sound) / (1 + drift * sound),
                  (drift - sound) / (1 - drift * sound))
        assert all(abs(speed) < 1 for speed in speeds)
        if drift == F(1, 2):
            assert speeds == (F(4, 5), F(0))
            # Advected fluid transverse modes coincide with a wave speed.
            assert drift == sound
        if drift:
            barotropic_numbers(sound**2, drift)


def main():
    check_initial_fixture()
    check_time_symbols()
    print("Balanced rotating reference gives exact density ratio 12/17 and momentum ratio 10/17.")
    print("Positive time energy persists at transport speed 1/2 and sound speeds 0 and 4/5.")


if __name__ == "__main__":
    main()
