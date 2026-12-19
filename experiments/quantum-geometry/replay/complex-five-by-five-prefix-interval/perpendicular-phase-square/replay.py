"""Exact controls for the complex Gram pencil phase comparison."""
from fractions import Fraction as Q
import json


def cap_slack(real, imag, d, rho, p, s):
    real_shift = rho * p * (real - imag)
    imag_shift = rho * p * (real + imag)
    return s**2 - (d + real_shift)**2 - imag_shift**2


def scalar_phase_control():
    s, d, rho, p = Q(5, 4), Q(4, 5), Q(3, 4), Q(1, 2)
    r = rho**2
    assert r == s**2 - 1 and s > d
    axes = ((1, 0), (-1, 0), (0, 1), (0, -1))
    axis_reserve = min(cap_slack(a, b, d, rho, p, s) for a, b in axes)
    assert axis_reserve > 0
    rational_phase = Q(3, 5), -Q(4, 5)
    assert sum(part**2 for part in rational_phase) == 1
    phase_reserve = cap_slack(*rational_phase, d, rho, p, s)
    assert phase_reserve < 0

    p_norm_sq = 2 * p**2
    energy = r * s * p_norm_sq / (s**2 - d**2)
    phase_gain = r * d * p_norm_sq / (s**2 - d**2)
    axis_energy_reserve = s - d - energy
    phase_energy_reserve = axis_energy_reserve - phase_gain
    assert axis_energy_reserve > 0 and phase_energy_reserve < 0
    assert axis_energy_reserve**2 < phase_gain**2
    return {
        "minimum_axis_psd_slack_in_squared_cap": str(axis_reserve),
        "rational_phase_slack_in_squared_cap": str(phase_reserve),
        "non_phase_optimized_square_reserve": str(axis_energy_reserve),
        "phase_optimized_square_reserve": str(phase_energy_reserve),
    }


def perpendicular_direction_control():
    s, d, rho, t = Q(5, 4), Q(4, 5), Q(3, 4), Q(19, 20)
    r = rho**2
    singular_gap = s**2 - d**2
    assert r == s**2 - 1

    # For z on the unit circle and P=tE_12, the determinant of
    # s²I-(D+rho*z*P)*(D+rho*z*P)^* is independent of z.
    coordinate_diagonal = singular_gap - r * t**2
    coordinate_determinant = singular_gap**2 - s**2 * r * t**2
    assert min(singular_gap, coordinate_diagonal, coordinate_determinant) > 0

    # At a=1 the two basis contributions to the row and column
    # energies are identical and have no mixed Hermitian coefficient.
    energy = r * s * t**2 / (2 * singular_gap)
    diagonal = s - d - energy
    assert diagonal > 0
    phase_off_diagonal = r * d * t**2 / (2 * singular_gap)

    real_principal_minor = diagonal**2 - phase_off_diagonal**2
    mixed_direction_reserve = diagonal - phase_off_diagonal
    assert mixed_direction_reserve < 0 and real_principal_minor < 0
    assert (s-d)**2 < r*t**2/2
    return {
        "single_coordinate_psd_determinant": str(coordinate_determinant),
        "uniform_four_phase_energy_reserve": str(diagonal),
        "mixed_direction_phase_optimized_reserve": str(mixed_direction_reserve),
        "perpendicular_real_principal_minor": str(real_principal_minor),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions.")
    receipt = {
        "classification": "MODEL",
        "scalar_phase_control": scalar_phase_control(),
        "perpendicular_direction_control": perpendicular_direction_control(),
    }
    print(json.dumps(receipt, sort_keys=True, allow_nan=False, separators=(",", ":")))
