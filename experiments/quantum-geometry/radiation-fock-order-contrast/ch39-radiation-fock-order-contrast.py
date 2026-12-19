"""Replay the ordered Fock formula and the compact-profile contrast."""

import cmath
import math
from pathlib import Path
import sys


def inner(first, second):
    return sum(left.conjugate() * right for left, right in zip(first, second, strict=True))


def direct_fock(energies, sources, parameters):
    """Compose all three factors of each displaced rotation on exponential vectors."""
    displacement = [0j] * len(energies[0])
    log_coefficient = 0j
    for energy, source, parameter in reversed(list(zip(energies, sources, parameters, strict=True))):
        shift = [value / rate for value, rate in zip(source, energy, strict=True)]
        log_coefficient -= inner(shift, shift).real / 2 + inner(shift, displacement)
        displacement = [
            cmath.exp(1j * parameter * rate) * (old + value)
            for rate, old, value in zip(energy, displacement, shift, strict=True)
        ]
        log_coefficient += -inner(shift, shift).real / 2 + inner(shift, displacement)
        log_coefficient -= 1j * parameter * sum(
            rate * abs(value) ** 2 for rate, value in zip(energy, shift, strict=True)
        )
        displacement = [old - value for old, value in zip(displacement, shift, strict=True)]
    return cmath.exp(log_coefficient)


def ordered_integral(energies, sources, parameters):
    exponent = 0j
    for energy, source in zip(zip(*energies), zip(*sources), strict=True):
        phase = [time * rate for time, rate in zip(parameters, energy, strict=True)]
        rotation = [cmath.exp(1j * value) for value in phase]
        factors = [(turn - 1) / rate for turn, rate in zip(rotation, energy, strict=True)]
        exponent += sum(
            abs(value / rate) ** 2 * (turn - 1 - 1j * angle)
            for value, rate, turn, angle in zip(source, energy, rotation, phase, strict=True)
        )
        for left in range(len(parameters)):
            for right in range(left + 1, len(parameters)):
                exponent += (
                    source[left].conjugate() * source[right] * factors[left] * factors[right]
                    * math.prod(rotation[left + 1:right])
                )
    return cmath.exp(exponent)


def simpson(function, start, stop, intervals):
    step = (stop - start) / intervals
    odd = math.fsum(function(start + index * step) for index in range(1, intervals, 2))
    even = math.fsum(function(start + index * step) for index in range(2, intervals, 2))
    return (step / 3) * (function(start) + function(stop) + 4 * odd + 2 * even)


def cubic_spline(time):
    radius = abs(time)
    if radius < 1:
        return (4 - 6 * radius**2 + 3 * radius**3) / 6
    return max(2 - radius, 0) ** 3 / 6


def cubic_spline_second(time):
    radius = abs(time)
    if radius < 1:
        return -2 + 3 * radius
    return max(2 - radius, 0)


def profile(time):
    return cubic_spline(time - 5) - cubic_spline(time)


def profile_second(time):
    return cubic_spline_second(time - 5) - cubic_spline_second(time)


def power_spectrum(momentum):
    if momentum == 0:
        return 0.0
    half = momentum / 2
    return (math.sin(half) / half) ** 8 * (2 * math.sin(5 * half)) ** 2


def correlation(lag):
    return math.pi * simpson(lambda time: profile(time) * profile(time + lag), -2, 7, 2304)


def scaled_contrast(ratio, first, second):
    """Return -r² times log of the contrast for c=1."""
    return simpson(
        lambda k: 8 * power_spectrum(k)
        * math.sin(ratio * first * k / 2) ** 2 * math.sin(ratio * second * k / 2) ** 2,
        0, 96, 24576,
    )


def correlation_contrast(ratio, first, second):
    return (
        2 * correlation(0) - 2 * correlation(ratio * first) - 2 * correlation(ratio * second)
        + correlation(ratio * (first - second)) + correlation(ratio * (first + second))
    )


def close(actual, expected, tolerance=1e-8):
    assert abs(actual - expected) <= tolerance, (actual, expected)


def main():
    if len(sys.argv) == 2:
        source_text = Path(sys.argv[1]).read_text()
        for marker in (r"d_j(k)=r b_0 k\int\phi_j", r"e^{i\sum_{i<\ell<j}L_\ell}", r"\tag{4}"):
            assert marker in source_text, marker

    energies = [[0.71, 2.41, 6.22], [0.4, 1.64, 3.1], [0.9, 3.2, 5.04]]
    sources = [[0.7 + 0.1j, 0.8j, -0.5j], [-0.13, 0.4 - 0.6j, 0.2],
               [0.7j, -0.53, 0.9 + 0.4j]]
    parameters = [0.3, -0.8, 0.6]
    close(direct_fock(energies, sources, parameters), ordered_integral(energies, sources, parameters))
    flipped = ordered_integral(energies[::-1], sources[::-1], parameters[::-1])
    assert abs(flipped - ordered_integral(energies, sources, parameters)) > 0.01

    pulse_energies = [energies[0], energies[1], energies[0], energies[1]]
    pulse_sources = [sources[0], sources[1], sources[0], sources[1]]
    pulse_parameters = [0.6, -0.7, -0.6, 0.7]
    shift_norm = 0.0
    for first_rate, second_rate, first_value, second_value in zip(
        *energies[:2], *sources[:2], strict=True
    ):
        shift_norm += abs(
            (cmath.exp(0.6j * first_rate) - 1) * (cmath.exp(-0.7j * second_rate) - 1)
            * (second_value / second_rate - first_value / first_rate)
        ) ** 2
    close(abs(direct_fock(pulse_energies, pulse_sources, pulse_parameters)), math.exp(-shift_norm / 2))

    samples = [(0.3, 1.4, 0.9), (1.4, 0.9, -1.2), (7, 1, 2), (12, 1, -1),
               (16, 1, 1.25), (16, 1, -0.75), (3, 1, 0)]
    for ratio, first, second in samples:
        close(scaled_contrast(ratio, first, second), correlation_contrast(ratio, first, second))
    close(scaled_contrast(16, 1, 2), 2 * correlation(0))
    close(scaled_contrast(16, 1, 1), 3 * correlation(0))
    close(scaled_contrast(16, 1, -1), 3 * correlation(0))
    close(scaled_contrast(40, 1, 1.125), 2 * correlation(0) + correlation(5))
    close(scaled_contrast(40, 1, -0.875), 2 * correlation(0) + correlation(5))
    assert correlation(5) < 0
    assert correlation(10) == 0
    assert correlation(5) == correlation(-5)
    ratio = 0.01
    coefficient = (math.pi / 2) * simpson(lambda t: profile_second(t) ** 2, -2, 7, 2304)
    close(scaled_contrast(ratio, 1, -1) / ratio**4, coefficient, 0.006)

    frequencies = [1, 2, 3, 4]
    displacement = [0.2 + 0.3j, -0.18j, 0.3, -0.5 + 0.7j]
    target = [1 + 0.2j, -1j, 0.53 + 0.5j, -0.9]
    rotation_times = [2 * math.pi * index / 9 for index in range(9)]
    desired_ratios = [value / shift for value, shift in zip(target, displacement, strict=True)]
    weights = [
        (2 / 9) * sum((value * cmath.exp(-1j * frequency * time)).real
                      for value, frequency in zip(desired_ratios, frequencies, strict=True))
        for time in rotation_times
    ]
    for frequency, shift, desired in zip(frequencies, displacement, target, strict=True):
        recovered = shift * sum(weight * cmath.exp(1j * frequency * time)
                                for weight, time in zip(weights, rotation_times, strict=True))
        close(recovered, desired)

    print("23 Fock composition, contrast, support, scaling and finite-span fixtures passed")
    print(f"small-r coefficient at unit pulse magnitudes: {coefficient:.10f}")
    print(f"large-r coefficients, distinct and resonant: {2 * correlation(0):.10f}, "
          f"{3 * correlation(0):.10f}")


if __name__ == "__main__":
    main()
