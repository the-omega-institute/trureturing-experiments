#!/usr/bin/env python3
"""Check the leading nonlinear ray integral on one compact profile."""

from math import cos, fsum, sin


def profile(time):
    """Evaluate the time factor and its first two derivatives on [2, 3]."""
    local = time - 2
    argument = 4 * local * (1 - local)
    slope = 4 * (1 - 2 * local)
    return (
        argument**6,
        6 * argument**5 * slope,
        30 * argument**4 * slope**2 - 48 * argument**5,
    )


def potential(time, frequency, include_square=True):
    """Evaluate Q on the ray x = (time, 1, 0).

    The spatial factor is (1 - |x - (time, 1, 0)|^2)^6 on its unit ball.
    On the ray its gradient is zero and its Laplacian is -36. Its
    second partial time derivative at fixed x is -12.
    """
    value, slope, second = profile(time)
    phase = frequency * time
    inverse = 1 / frequency
    time_derivative = inverse * (inverse * slope * cos(phase) - value * sin(phase))
    wave = inverse**2 * (
        (second + 24 * value - frequency**2 * value) * cos(phase)
        - 2 * frequency * slope * sin(phase)
    )
    quadratic = time_derivative**2 if include_square else 0
    return wave + 2 * time_derivative / time + quadratic


def integrate(function, steps):
    step = 1 / steps
    odd_sum = fsum(function(2 + index * step) for index in range(1, steps, 2))
    even_sum = fsum(function(2 + index * step) for index in range(2, steps, 2))
    return step * (function(2) + 4 * odd_sum + 2 * even_sum + function(3)) / 3


def main():
    steps = 32768
    limit = integrate(lambda time: profile(time)[0] ** 2 / 2, steps)
    assert limit > 0
    for frequency in (64, 128, 256):
        integrand = lambda time: potential(time, frequency)
        leading = frequency**2 * integrate(integrand, steps)
        refined = frequency**2 * integrate(integrand, 2 * steps)
        potential_norm = integrate(lambda time: integrand(time) ** 2, steps)
        assert abs(refined - leading) < 1e-8
        assert abs(refined - limit) < 90 * limit / frequency**2
        assert abs(potential_norm - limit) < 400 * limit / frequency**2
        print(f"N={frequency:3d}  scaled ray={refined:.9f}  ray potential square={potential_norm:.9f}")

    omitted = 256**2 * integrate(lambda time: potential(time, 256, include_square=False), steps)
    assert abs(omitted) < 1e-4 * limit
    print(f"limit={limit:.9f}  scaled ray without derivative square={omitted:.3e}")


if __name__ == "__main__":
    main()
