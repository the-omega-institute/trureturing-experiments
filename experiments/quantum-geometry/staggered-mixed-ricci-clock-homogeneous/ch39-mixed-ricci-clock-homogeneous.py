"""Check the homogeneous lapse coefficient before and after mode reduction."""

from fractions import Fraction as F


def trace_coefficients(a, b, c, f):
    trace = a + 3 * b
    shift = a + b
    assert a > 0 and c > 0 and 0 < f < 2 * c and shift != 0
    kinetic = 2 * a * trace / shift
    stiffness = 4 * c**2 / f - 2 * c
    assert kinetic > 0 and stiffness > 0
    return trace, shift, kinetic, stiffness


def check_scalar_mode(a, b, c, f, wave, value, velocity, norm):
    trace, shift, kinetic, stiffness = trace_coefficients(a, b, c, f)
    lapse = -2 * c * value / f
    shift_laplacian = trace * velocity / shift
    shear_square = 3 * velocity**2 - 2 * velocity * shift_laplacian + shift_laplacian**2
    trace_square = (3 * velocity - shift_laplacian)**2
    # Different signs arise from K carrying one inverse lapse and
    # the curvature and lapse-gradient terms carrying none.
    raw = norm * (
        -a * shear_square - b * trace_square
        + wave * (2 * c * value**2 + 4 * c * lapse * value + f * lapse**2)
    )
    energy = norm * (kinetic * velocity**2 + stiffness * wave * value**2)
    assert raw == -energy
    assert shift * shift_laplacian - trace * velocity == 0
    assert f * lapse + 2 * c * value == 0
    return energy


def main():
    positive = F(1), F(0), F(1), F(1)
    trace, _, _, _ = trace_coefficients(*positive)
    assert trace > 0
    cosine_norm = F(1, 2)
    scalar = check_scalar_mode(*positive, F(4), F(2, 3), F(-5, 4), cosine_norm)
    # Use unit-norm TT polarization and a canonical matter field.
    a, _, c, _ = positive
    tensor = (a * F(1, 3)**2 + c * 9 * F(1, 2)**2) * cosine_norm / 4
    matter = (F(2, 3)**2 + (4 + 9) * F(1, 5)**2) * cosine_norm / 2
    homogeneous_shear = a * F(1, 4)**2 / 4
    assert all(energy > 0 for energy in (scalar, tensor, matter, homogeneous_shear))
    charge = 3 * trace + scalar + tensor + matter + homogeneous_shear
    assert charge == F(99247, 14400) > 0

    negative = F(3), F(-4), F(3), F(3)
    trace, _, _, _ = trace_coefficients(*negative)
    assert trace < 0
    standing_wave = check_scalar_mode(*negative, F(1), F(0), F(1), cosine_norm)
    homogeneous_volume = 3 * trace
    assert standing_wave == 27 and homogeneous_volume == -27
    assert homogeneous_volume + standing_wave == 0

    print("Positive homogeneous trace sector: each retained oscillator and homogeneous velocity has positive energy.")
    print("Negative homogeneous trace sector: a unit trace velocity cancels one nonzero standing wave, -27 + 27 = 0.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
