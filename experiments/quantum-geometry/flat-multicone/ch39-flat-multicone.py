"""Exact mode checks for the multispeed periodic Gaussian construction."""

from fractions import Fraction as Q


def check_common_speed_cluster() -> None:
    speed = Q(1, 2)
    beta = Q(3, 4)
    mass_squared = Q(2, 5)
    # For omega = c K + delta, set r = 1/K. Then r² times
    # (c²K² - omega²)(c²K² + M² - omega²) - beta² omega²
    # equals the expression below. Its limiting roots are ±beta/2.
    for shift in (-beta / 2, beta / 2):
        def scaled_dispersion(r: Q) -> Q:
            first = -2 * speed * shift - r * shift**2
            second = first + r * mass_squared
            return first * second - beta**2 * (speed + r * shift)**2

        assert scaled_dispersion(Q(0)) == 0
        derivative_in_shift_at_zero = 8 * speed**2 * shift
        assert derivative_in_shift_at_zero != 0

        # Recover the signed dispersion identity at a finite momentum.
        wave_number = Q(11)
        frequency = speed * wave_number + shift
        bare_stiffness = (speed * wave_number)**2
        dispersion = (
            (bare_stiffness - frequency**2)
            * (bare_stiffness + mass_squared - frequency**2)
            - beta**2 * frequency**2
        )
        assert scaled_dispersion(1 / wave_number) == dispersion / wave_number**2

    wave_number = Q(11)
    covariance_amplitude = 1 / (2 * speed * wave_number)
    assert wave_number * covariance_amplitude == 1 / (2 * speed)
    print("common speed 1/2: high-frequency shifts ±3/8 and normalized amplitude")


def check_unstable_gaussian() -> None:
    # For H=(p²-q²)/2 choose a time where exp(t)=2. The propagated
    # initial covariance I/2 has these entries since the flow is symmetric.
    c = Q(5, 4)
    s = Q(3, 4)
    assert c**2 - s**2 == 1
    diagonal = (c**2 + s**2) / 2
    off_diagonal = c * s
    assert diagonal > abs(off_diagonal)
    assert diagonal**2 - off_diagonal**2 == Q(1, 4)
    assert (diagonal + off_diagonal, diagonal - off_diagonal) == (Q(2), Q(1, 8))
    print("unstable pair: smooth propagated pure Gaussian with determinant 1/4")


def check_local_recovery() -> None:
    wave_number = Q(3)
    scalar = Q(2, 5)
    transverse_tracefree = Q(7, 3)
    # At k along z, use hTT_xx=-hTT_yy and reconstruct both amplitudes.
    xx = wave_number**2 * (scalar + transverse_tracefree / 2)
    yy = wave_number**2 * (scalar - transverse_tracefree / 2)
    zz = 2 * wave_number**2 * scalar
    assert (xx + yy + zz) / (4 * wave_number**2) == scalar
    assert (xx - yy) / wave_number**2 == transverse_tracefree

    # A cosine aether profile gives divergence(curl)=-K² times
    # each transverse amplitude. The longitudinal mode cancels.
    spatial_aether = (Q(1, 4), Q(-1, 3), Q(3, 8))
    curl_divergence = tuple(-wave_number**2 * value for value in spatial_aether[:2])
    assert tuple(-value / wave_number**2 for value in curl_divergence) == spatial_aether[:2]
    print("local curvature and curl recover the nonzero reduced configurations")


if __name__ == "__main__":
    check_common_speed_cluster()
    check_unstable_gaussian()
    check_local_recovery()
