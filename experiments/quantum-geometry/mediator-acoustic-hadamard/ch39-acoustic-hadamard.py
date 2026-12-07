"""Exact frozen-frame checks for the decoupled acoustic spectator."""

from fractions import Fraction


def check_cones(speed: Fraction, wave_number: Fraction) -> None:
    covector = (speed * wave_number, wave_number)
    frequency, momentum = covector
    acoustic_inverse_norm = -(frequency / speed) ** 2 + momentum**2
    physical_inverse_norm = -frequency**2 + momentum**2
    assert acoustic_inverse_norm == 0
    assert physical_inverse_norm == (1 - speed**2) * momentum**2 > 0

    # Apply the inverse acoustic metric to the null covector.
    time, distance = -frequency / speed**2, momentum
    assert -speed**2 * time**2 + distance**2 == 0
    assert -time**2 + distance**2 < 0


def check_pairing(speed: Fraction, wave_number: Fraction) -> None:
    physical_volume = Fraction(7, 5)
    physical_fiber_norm = Fraction(13, 9)
    acoustic_volume = speed * physical_volume
    acoustic_fiber_norm = speed * physical_fiber_norm
    source_scale = 1 / speed**2
    assert (
        acoustic_volume * acoustic_fiber_norm * source_scale
        == physical_volume * physical_fiber_norm
    )

    # The acoustic fiber dual of h_E(X_0, ·) is X_0/c.
    diagonal = acoustic_fiber_norm / speed**2
    assert diagonal == physical_fiber_norm / speed > 0

    # For P = -(d_t² + omega²), (G_ret - G_adv)'(0) = -1.
    # W = exp(-i omega t)/(2 omega) gives the same derivative after
    # subtracting its transpose and dividing by i.
    frequency = speed * wave_number
    covariance_amplitude = 1 / (2 * frequency)
    assert -2 * frequency * covariance_amplitude == -1


def main() -> None:
    for speed in (Fraction(1, 2), Fraction(2, 3), Fraction(9, 10)):
        wave_number = Fraction(7, 3)
        check_cones(speed, wave_number)
        check_pairing(speed, wave_number)
        print(f"c={speed}: cones, normalization, projected singular coefficient")


if __name__ == "__main__":
    main()
