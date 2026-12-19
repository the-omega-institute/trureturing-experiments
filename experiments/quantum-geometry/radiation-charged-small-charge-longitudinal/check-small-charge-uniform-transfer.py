"""Replay rational uniform bounds for the small-charge longitudinal transfer."""

from fractions import Fraction as Q


def check_uniform_constants():
    ell_max = Q(1, 6)
    inverse_frame = Q(25, 16)
    frame_max = Q(3, 2)
    error_in_integral = inverse_frame * ell_max / (ell_max + Q(2, 3))
    assert error_in_integral == Q(5, 16)

    # Each coefficient bounds the corresponding quantity after division by v^(2/3).
    leading_difference = (1 + frame_max) + (1 + inverse_frame) * frame_max**2 * error_in_integral
    assert leading_difference == Q(5, 2) + Q(1845, 1024) < Q(9, 2)

    log_derivative_error = Q(5, 36) + Q(1, 36) + Q(1, 3) * (ell_max / 2 + Q(1, 6))
    assert log_derivative_error == Q(1, 4)
    geometry_coefficient = frame_max**2 * log_derivative_error + ell_max**2 / 4 * Q(9, 2)
    assert geometry_coefficient == Q(19, 32)

    geometry = Q(25, 12) * geometry_coefficient * inverse_frame / (Q(2, 3) - ell_max)
    transverse = Q(5, 4)**6 * inverse_frame / (2 - 2 * ell_max)
    mass = Q(5, 4)**4 * inverse_frame / (2 - ell_max)
    assert geometry < 4 and transverse < 4 and mass < 3
    return geometry, transverse, mass


def check_charge_normalization():
    shear = coupling = Q(1)
    lengths = [Q(4, 3)] + [1 + Q(1, 10**n) for n in (1, 2, 4, 6, 8, 10)]
    for length in lengths:
        charge_squared = 2 * (length**2 - shear**2) / (3 * coupling)
        ell = Q(2, 3) * (1 - shear / length)
        assert 0 < ell <= Q(1, 6)
        assert ell == coupling * charge_squared / (length * (length + shear))
        assert length * ell / charge_squared == coupling / (length + shear)
        distance_from_limit = coupling / (2 * shear) - length * ell / charge_squared
        assert distance_from_limit == (length - shear) / (2 * (length + shear))
    return len(lengths)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    geometry, transverse, mass = check_uniform_constants()
    samples = check_charge_normalization()
    print(f"geometry_bound={geometry} transverse_bound={transverse} mass_bound={mass}")
    print(f"exact_charge_normalization_samples={samples}")
