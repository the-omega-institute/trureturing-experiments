#!/usr/bin/env python3
"""Numerical controls for the anisotropic original-lapse zero-shell limit."""

from cmath import sqrt
from math import pi

from scipy.integrate import solve_ivp
from scipy.special import hankel1, h1vp, jv


def logarithmic_derivative(order, wave_number, spectral_value, radius, match):
    coupling = order ** 2 - 0.25

    def riccati(x, data):
        return [coupling / x ** 2 - wave_number ** 2 - spectral_value * x - data[0] ** 2]

    q = wave_number ** 2 + spectral_value * radius
    initial = 1j * sqrt(q) - spectral_value / (4 * q)
    result = solve_ivp(
        riccati, (radius, match), [initial], t_eval=[match], method='DOP853',
        rtol=2e-10, atol=2e-12,
    )
    assert result.success
    return result.y[0, -1]


def regular_log_derivative(order, wave_number, spectral_value, x):
    coefficients = [1, 0]
    for i in range(2, 36):
        previous = wave_number ** 2 * coefficients[i - 2]
        if i >= 3:
            previous += spectral_value * coefficients[i - 3]
        coefficients.append(-previous / (i * (i + 2 * order)))
    v = sum(a * x ** i for i, a in enumerate(coefficients))
    dv = sum(i * a * x ** (i - 1) for i, a in enumerate(coefficients) if i)
    return (0.5 + order) / x + dv / v


def check_case(order, wave_number):
    match = 1.1
    exact = 0.5 / match + wave_number * h1vp(order, wave_number * match) / (
        hankel1(order, wave_number * match)
    )
    target_green = (pi / 2) * match ** 2 * jv(order, wave_number * match) ** 2
    errors = []
    for scale in (0.02, 0.004, 0.0008):
        spectral_value = scale * (0.4 + 1j)
        boundary = logarithmic_derivative(order, wave_number, spectral_value, 60, match)
        extended = logarithmic_derivative(order, wave_number, spectral_value, 100, match)
        assert abs(boundary - extended) < 1e-4
        errors.append(abs(extended - exact))
    assert errors[-1] < errors[0] and errors[-1] < 0.002
    regular = regular_log_derivative(order, wave_number, spectral_value, match)
    coordinate_green = -match / (extended - regular)
    assert abs(coordinate_green.imag - target_green) < 0.004


if __name__ == '__main__':
    for nu in (0.0, 0.21, 0.5):
        for k0 in (0.8, 1.4):
            check_case(nu, k0)
    print('anisotropic Weyl data and diagonal zero-shell normalization verified numerically')
