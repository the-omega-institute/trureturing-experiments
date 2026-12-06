"""Soft number-transfer coefficients and finite radial checks at strict CFL."""

from fractions import Fraction as Q
from math import asin, cos, log, log1p, pi, sin, sqrt


def angular_series_bounds(speed_squared, count):
    partial = 16 * sum(
        speed_squared**index / ((2 * index + 3) * (2 * index + 5))
        for index in range(count)
    )
    first_omitted = 16 * speed_squared**count / ((2 * count + 3) * (2 * count + 5))
    return partial, partial + first_omitted / (1 - speed_squared)


def angular_closed_form(speed):
    # Use at the moving fixture's speed, away from the removable zero singularity.
    logarithm = log1p(speed) - log1p(-speed)
    return (8 * speed - 16 * speed**3 / 3 + 4 * (speed**2 - 1) * logarithm) / speed**5


def angular_quadrature(speed):
    size = 4096
    step = 2 / size
    return step * sum(
        (1 - t**2)**2 / (1 - speed * t)**2
        for t in (-1 + (index + 0.5) * step for index in range(size))
    )


def angle(momentum):
    # The fixture has τ=1 and unit physical wave speed at zero momentum, with a_i=2.
    return 2 * asin(sqrt(sum(sin(value)**2 for value in momentum)) / 2)


def primitive(point, soft, initial_angle):
    outgoing = tuple(p - k for p, k in zip(point, soft))
    outgoing_angle = angle(outgoing)
    graviton_angle = angle(soft)
    detuning = graviton_angle + outgoing_angle - initial_angle
    assert 0 < detuning < 2 * pi
    covector = tuple(sin(value) for value in soft)
    bilocal = tuple(sin(p + q) / 2 for p, q in zip(point, outgoing))
    covector_norm = sum(value**2 for value in covector)
    projection = sum(b * s for b, s in zip(bilocal, covector)) / covector_norm
    screen_squared = sum((b - projection * s)**2 for b, s in zip(bilocal, covector))
    polarization_weight = screen_squared**2 / 2
    oscillator_weight = 1 / (
        8 * sin(initial_angle) * sin(outgoing_angle) * sin(graviton_angle)
    )
    denominator = 4 * sin(detuning / 2)**2
    return polarization_weight * oscillator_weight / denominator, detuning


def sphere_directions():
    polar_bins, azimuthal_bins = 24, 12
    for i in range(polar_bins):
        x = -1 + (i + 0.5) * 2 / polar_bins
        radius = sqrt(1 - x*x)
        for j in range(azimuthal_bins):
            phase = (j + 0.5) * 2 * pi / azimuthal_bins
            yield (x, radius * cos(phase), radius * sin(phase))


def radial_checks():
    cfl = 3 * Q(1, 2)**2
    cos_initial = 1 - Q(1, 4)
    sin_initial_squared = 1 - cos_initial**2
    speed_squared = Q(1, 2)**2 / sin_initial_squared
    assert cfl == Q(3, 4) and sin_initial_squared == Q(7, 16)
    assert speed_squared == Q(4, 7) < 1
    # For p=(π/2,0,0) in step angles, ν_p⁴ |b|⁴/16 = 1/448.
    assert Q(1, 4) / sin_initial_squared * Q(1, 2)**4 / 16 == Q(1, 448)
    speed = sqrt(float(speed_squared))
    lower, upper = angular_series_bounds(speed_squared, 56)
    assert upper - lower < Q(1, 10**12)
    angular = float((lower + upper) / 2)
    assert abs(angular_closed_form(speed) - angular) < 1e-12
    assert abs(angular_quadrature(speed) - angular) < 1e-8
    coefficient = angular / (448 * pi**2)

    moving = (pi / 4, 0.0, 0.0)
    stationary = (pi / 2, 0.0, 0.0)
    directions = tuple(sphere_directions())
    measure = 4 * pi / (len(directions) * (2 * pi)**3)
    moving_angle, stationary_angle = angle(moving), angle(stationary)

    def octave_density(point, theta, upper_radius):
        # Average the exact primitive over one radial octave in log radius.
        return measure / 6 * sum(
            radius**3 * primitive(point, tuple(radius * t for t in direction), theta)[0]
            for radius in (upper_radius * 2**((index + 0.5) / 6 - 1) for index in range(6))
            for direction in directions
        )

    octave_values = [octave_density(moving, moving_angle, radius) for radius in (.04, .01, .0025)]
    assert abs(octave_values[-1] / coefficient - 1) < .004
    stationary_ratios = [octave_density(stationary, stationary_angle, radius)
                         for radius in (.02, .01, .005)]
    assert all(12 < outer / inner < 20 for outer, inner in
               zip(stationary_ratios, stationary_ratios[1:]))

    # Here the outgoing scalar is soft, while the TT momentum tends to p.
    endpoint = [
        primitive(moving, (moving[0], -radius, 0.0), moving_angle)[0]
        for radius in (.02, .01, .005)
    ]
    assert all(1.8 < outer / inner < 2.2 for outer, inner in zip(endpoint, endpoint[1:]))

    durations = (512, 1024, 2048)
    values = [0.0] * len(durations)
    radial_bins = 1200
    step = .08 / radial_bins
    for radial_index in range(radial_bins):
        radius = (radial_index + .5) * step
        for direction in directions:
            amplitude_squared, detuning = primitive(
                moving, tuple(radius * t for t in direction), moving_angle
            )
            radial_weight = measure * step * radius**2 * amplitude_squared
            for index, duration in enumerate(durations):
                values[index] += radial_weight * 4 * sin(duration * detuning / 2)**2
    slopes = [(right - left) / log(2) for left, right in zip(values, values[1:])]
    assert all(abs(slope / (2 * coefficient) - 1) < .06 for slope in slopes)

    print(f"J(2/sqrt(7)) = {angular:.10f}, L(p) = {coefficient:.10f}.")
    print("Moving primitive octave coefficients:", ", ".join(f"{value:.10f}" for value in octave_values))
    print("Finite-duration logarithmic slopes:", ", ".join(f"{value:.10f}" for value in slopes))
    print("Stationary and soft outgoing scalar controls agree with the vanishing orders.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    radial_checks()
