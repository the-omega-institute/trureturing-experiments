"""Exact lattice checks and a continuum angular integral replay."""

from fractions import Fraction as Q
from math import cos, isqrt, log, pi, sqrt


AXES = range(3)
TAU = 1
SPACING = 2
CFL_AXIS = Q(TAU, SPACING) ** 2
HALF_SINE_SQUARED = (0, Q(1, 4), Q(3, 4), 1, Q(3, 4), Q(1, 4))
# The step angle is expressed in units of pi/3 and b in units of sqrt(3)/4.
SINE_RATIO = (0, 1, 1, 0, -1, -1)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def shell(momentum):
    return CFL_AXIS * sum(HALF_SINE_SQUARED[component % 6] for component in momentum)


def sine_signature(momentum):
    half_sine_squared = shell(momentum)
    sine_squared = 4 * half_sine_squared * (1 - half_sine_squared)
    assert 0 < half_sine_squared < 1
    return sine_squared, tuple(SINE_RATIO[component % 6] for component in momentum)


def rational_sqrt(value):
    root = Q(isqrt(value.numerator), isqrt(value.denominator))
    assert root ** 2 == value
    return root


def normalized_profile(signature, direction):
    """Return TT/(1-v·n) with the common scalar factor ν²/(sqrt(2) τ) removed."""
    sine_squared, bilocal_units = signature
    direction_squared = dot(direction, direction)
    assert direction_squared > 0
    longitudinal = dot(bilocal_units, direction)
    transverse_units = tuple(
        value - Q(longitudinal * axis_value, direction_squared)
        for value, axis_value in zip(bilocal_units, direction, strict=True)
    )
    transverse_squared = dot(transverse_units, transverse_units)
    if transverse_squared == 0:
        return (Q(0),) * 9

    # Only the chosen direction's Doppler projection has to be rational.
    velocity_unit_squared = Q(3, 16) / sine_squared
    projected_velocity = rational_sqrt(Q(longitudinal ** 2, direction_squared) * velocity_unit_squared)
    if longitudinal < 0:
        projected_velocity = -projected_velocity
    assert 1 - projected_velocity > 0

    return tuple(
        Q(3, 16)
        * (transverse_units[i] * transverse_units[j]
           - transverse_squared * (int(i == j) - Q(direction[i] * direction[j], direction_squared)) / 2)
        / (1 - projected_velocity)
        for i in AXES for j in AXES
    )


def relative_squared(left, right, direction):
    left_signature, right_signature = sine_signature(left), sine_signature(right)
    # All comparisons using this function have the same positive sine of the time angle.
    assert left_signature[0] == right_signature[0]
    left_tensor = normalized_profile(left_signature, direction)
    right_tensor = normalized_profile(right_signature, direction)
    return sum((x - y) ** 2 for x, y in zip(left_tensor, right_tensor, strict=True)) / (8 * left_signature[0])


def check_profiles():
    assert 3 * CFL_AXIS == Q(3, 4) < 1
    axis = (1, 0, 0)
    first, second = (1, 0, 0), (0, 1, 0)
    assert shell(first) == shell(second) == Q(1, 16)
    assert sine_signature(first)[1] != sine_signature(second)[1]
    axis_mismatch = relative_squared(first, second, axis)
    assert axis_mismatch == Q(3, 320)
    print(f"Equal energy, different axes. Squared relative profile at e1 = {axis_mismatch}.")

    first, second = (1, 2, 0), (2, 1, 0)
    assert shell(first) == shell(second) == Q(1, 4)
    assert sine_signature(first) == sine_signature(second)
    assert relative_squared(first, second, (0, 0, 1)) == 0

    first, second = (1, 2, 2), (2, 2, 2)
    assert (shell(first), shell(second)) == (Q(7, 16), Q(9, 16))
    assert sine_signature(first) == sine_signature(second) == (Q(63, 64), (1, 1, 1))
    equator = (1, -1, 0)
    assert any(normalized_profile(sine_signature(first), equator))
    assert relative_squared(first, second, equator) == 0
    print("Complementary branches 7/16 and 9/16 give equal nonzero moving profiles.")

    first, second = (1, 2, 0), (-1, -2, 0)
    assert sine_signature(first)[1] == (1, 1, 0)
    assert sine_signature(second)[1] == (-1, -1, 0)
    opposite_mismatch = relative_squared(first, second, axis)
    assert opposite_mismatch == Q(1, 192)
    print(f"Opposite velocities. Squared relative profile at e1 = {opposite_mismatch}.")

    first, second = (3, 0, 0), (3, 3, 0)
    assert shell(first) != shell(second)
    assert sine_signature(first)[1] == sine_signature(second)[1] == (0, 0, 0)
    assert not any(normalized_profile(sine_signature(first), axis))
    assert not any(normalized_profile(sine_signature(second), axis))
    print("Both stationary profiles vanish.")


def continuum_contraction(cosine, polar_bins=192, azimuth_bins=384):
    """Average the TT contraction for unit hard momenta with this cosine."""
    sine = sqrt(1 - cosine**2)
    azimuths = tuple(cos(2 * pi * (i + 0.5) / azimuth_bins) for i in range(azimuth_bins))
    integral = 0.0
    for i in range(polar_bins):
        along_first = -1 + 2 * (i + 0.5) / polar_bins
        transverse = sqrt(1 - along_first**2)
        for azimuth in azimuths:
            along_second = cosine * along_first + sine * transverse * azimuth
            cross = cosine - along_first * along_second
            trace = (1 - along_first**2) * (1 - along_second**2) / 2
            integral += (cross**2 - trace) / ((1 - along_first) * (1 - along_second))
    return integral / (polar_bins * azimuth_bins)


def check_continuum():
    # ln(2) = 2 atanh(1/3), with a positive geometric bound on its tail.
    terms = 14
    log_two_lower = 2 * sum(Q(1, (2*j + 1) * 3**(2*j + 1)) for j in range(terms))
    log_two_upper = log_two_lower + Q(9, 4 * (2*terms + 1) * 3**(2*terms + 1))
    assert log_two_upper - log_two_lower < Q(1, 10**14)
    log_two = float((log_two_lower + log_two_upper) / 2)

    for cosine, expected in ((-1, 1/3), (0, 1/2 - log_two), (1, 2/3)):
        numerical = continuum_contraction(cosine)
        assert abs(numerical - expected) < 3e-4
        print(f"Continuum cosine {cosine:+d}. Angular contraction {numerical:.8f}.")
    # Equal unit momenta have coefficient π² L = 1/12 − f(s)/8.
    assert Q(1, 12) - Q(1, 3) / 8 == Q(1, 24)
    assert Q(1, 12) - Q(2, 3) / 8 == 0
    assert abs(log(2) - log_two) < 1e-14


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_profiles()
    check_continuum()
