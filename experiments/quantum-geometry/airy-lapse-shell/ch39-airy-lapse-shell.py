#!/usr/bin/env python3
"""Airy spectral controls for the symmetric isotropic lapse constraint."""

from math import isclose, pi

from scipy.integrate import quad
from scipy.special import ai_zeros, airy, polygamma


def check_negative_weights(wave_number, zeros):
    levels = [wave_number ** 3 / a ** 1.5 for a in zeros]
    weights = [3 * level ** 2 / (2 * wave_number ** 2) for level in levels]
    for a, level, weight in zip(zeros[:5], levels[:5], weights[:5]):
        kappa = level ** (1 / 3)
        derivative = airy(-a)[1]
        # Convert the physical weighted norm to the real Airy coordinate.
        integral = quad(lambda y: (y + a) * airy(y)[0] ** 2, -a, 20, epsabs=1e-10)[0]
        norm_squared = integral / (kappa ** 4 * derivative ** 2)
        assert isclose(weight * norm_squared, 1, rel_tol=2e-9)

    asymptotic_level_coefficient = 2 * wave_number ** 3 / (3 * pi)
    asymptotic_weight_coefficient = 3 * asymptotic_level_coefficient ** 2 / (2 * wave_number ** 2)
    # From the first uncomputed index, use the leading Airy-zero approximation
    # a_j^(3/2) ~ (3*pi/2)(j-1/4) and sum its inverse square.
    tail = asymptotic_weight_coefficient * polygamma(1, len(zeros) + 0.75)
    slopes = []
    for relative_radius in (0.02, 0.004, 0.001):
        radius = wave_number ** 3 * relative_radius
        mass = sum(weight for level, weight in zip(levels, weights) if level < radius) + tail
        slopes.append(mass / radius)
    assert all(isclose(slope, wave_number / pi, rel_tol=0.05) for slope in slopes)
    assert isclose(slopes[-1], wave_number / pi, rel_tol=0.003)


def check_positive_weights(wave_number):
    for relative_eigenvalue in (0.01, 0.001, 0.0001):
        eigenvalue = wave_number ** 3 * relative_eigenvalue
        cube_root = eigenvalue ** (1 / 3)
        argument = -wave_number ** 2 / cube_root ** 2
        ai, aip, bi, bip = airy(argument)
        assert isclose(ai * bip - aip * bi, 1 / pi, rel_tol=2e-10)
        logarithmic_derivative = -cube_root * (bip + 1j * aip) / (bi + 1j * ai)
        density = cube_root / (pi ** 2 * (ai ** 2 + bi ** 2))
        assert isclose(logarithmic_derivative.imag / pi, density, rel_tol=2e-10)
        assert isclose(density, wave_number / pi, rel_tol=5e-4)


if __name__ == '__main__':
    airy_zeros = [-float(z) for z in ai_zeros(12000)[0]]
    for k0 in (0.7, 1.0, 1.6):
        check_negative_weights(k0, airy_zeros)
        check_positive_weights(k0)
    print('Airy pole weights, positive continuum and both near-zero slopes verified')
