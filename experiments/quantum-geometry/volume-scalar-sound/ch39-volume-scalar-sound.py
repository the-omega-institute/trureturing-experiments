"""Exact log-volume-clock scalar quadratic and sound-frequency replay."""

from fractions import Fraction as F


def check_mode(eos, scale, expansion, planck_squared, wave_squared):
    volume = scale**3
    planck_volume = planck_squared * volume
    rest_density = 3 * planck_volume * expansion**2
    scaled_wave_squared = wave_squared / (expansion * scale)**2
    d = planck_volume / (2 * expansion * scale**2)
    shift = d * wave_squared

    # Read the coefficients of p², u p, and u² in the original quadratic.
    kinetic = 1 / (6 * expansion * planck_volume)
    pressure = wave_squared / (9 * expansion * (1 + eos) * rest_density * scale**2)
    curvature = planck_volume * wave_squared / (8 * expansion * scale**2)
    original_a = kinetic + pressure
    original_b = -2 * pressure * shift
    original_c = (pressure - kinetic) * shift**2 - curvature

    frozen_determinant = original_a * original_c - original_b**2 / 4
    assert frozen_determinant == -(kinetic * shift)**2 - original_a * curvature
    if wave_squared:
        assert frozen_determinant < 0

    # The time derivative of the first shift adds to the u² coefficient.
    shift_prime = (5 + 3 * eos) * shift / 4
    a = original_a
    b = original_b + 2 * original_a * shift
    c = original_c + original_b * shift + original_a * shift**2 + shift_prime / 2
    x = 2 * scaled_wave_squared / (9 * (1 + eos))
    assert a == (1 + x) / (6 * expansion * planck_volume)
    assert b == scaled_wave_squared / 6
    assert c == 3 * (1 + eos) * planck_volume * wave_squared / (16 * expansion * scale**2)

    # W = J - completion * u. Differentiate the completion in two forms.
    completion = b / (2 * a)
    assert completion == shift / (1 + x)
    x_prime = (1 + 3 * eos) * x / 2
    planck_volume_h = planck_volume * expansion
    planck_volume_h_prime = 3 * (1 - eos) * planck_volume_h / 4
    completion_prime = F(9, 4) * (1 + eos) * (
        planck_volume_h_prime * x / (1 + x)
        + planck_volume_h * x_prime / (1 + x)**2
    )
    assert completion_prime == shift_prime / (1 + x) - shift * x_prime / (1 + x)**2
    assert b - 2 * a * completion == 0
    remaining_c = c - b * completion + a * completion**2 - completion_prime / 2

    # Hamilton's equations give the coefficient 4 A C_eff of u in the
    # second-order equation with a first-derivative term.
    omega_squared = 4 * a * remaining_c
    expected = scaled_wave_squared * (eos / 4 - (1 + 3 * eos) / (12 * (1 + x)))
    assert omega_squared == expected
    return omega_squared, frozen_determinant


def check_threshold_and_sound():
    scale, expansion, planck_squared = F(3, 2), F(2, 3), F(5, 4)
    radiation = F(1, 3)
    for wave_squared, sign in ((1, -1), (6, 0), (8, 1)):
        frequency, frozen = check_mode(radiation, scale, expansion, planck_squared, wave_squared)
        assert (frequency > 0) - (frequency < 0) == sign
        print(f"radiation R={wave_squared}, Omega^2={frequency}, frozen determinant={frozen}")

    for eos in (F(0), F(1, 5), radiation, F(3, 5)):
        deviations = []
        for wave_squared in (16, 256, 4096):
            # This slice has h ell = 1, so the scaled wave squared is |k|².
            frequency, _ = check_mode(eos, scale, expansion, planck_squared, wave_squared)
            deviations.append(eos / 4 - frequency / wave_squared)
        assert 0 < deviations[2] < deviations[1] < deviations[0]
        assert deviations[-1] < F(1, 1000)
        print(f"w={eos}, high-mode Omega^2/R={frequency / wave_squared}, "
              f"sound limit={eos / 4}")
        if eos == 0:
            # In dust the sound term vanishes and the full Omega² tends to -3/8.
            assert 0 < frequency + F(3, 8) < F(1, 1000)
            print(f"dust high-mode Omega^2={frequency}, limit=-3/8")

    assert check_mode(radiation, scale, expansion, planck_squared, 0) == (0, 0)
    for eos in (F(0), radiation):
        check_mode(eos, F(5, 4), F(7, 6), F(4, 3), 49)


if __name__ == "__main__":
    check_threshold_and_sound()
