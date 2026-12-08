#!/usr/bin/env python3
"""Classical shape-time and complex Bessel reflection checks."""

import mpmath as mp


def check_clock(wave_number, frequency):
    scale = mp.mpf('0.7')
    ratio = wave_number * scale / frequency
    # Integrate in inverse scale so the finite endpoint is at zero.
    quadrature = mp.quad(lambda inverse: 1 / mp.sqrt(inverse ** 2 + ratio ** 2), [0, 1])
    assert abs(quadrature - mp.asinh(1 / ratio)) < mp.mpf('1e-35')


def amplitudes(order, mixture, argument):
    def mode(t):
        return mp.besselj(order, t) + mixture * mp.besselj(-order, t)

    value = mode(argument)
    derivative = mp.diff(mode, argument)
    return value, derivative


def check_reflection(wave_number, frequency, boundary_phase):
    phase = mp.exp(1j * boundary_phase)
    exp_s = mp.exp(mp.pi * frequency / 2)
    order = 1j * frequency
    mixture = (exp_s - phase / exp_s) / (phase * exp_s - 1 / exp_s)
    target = mixture * (wave_number / 2) ** (-2 * order) * (
        mp.gamma(1 + order) / mp.gamma(1 - order)
    )
    assert abs(abs(target) - 1) < mp.mpf('1e-35')

    errors = []
    for argument in (mp.mpf(150), mp.mpf(1200)):
        value, derivative = amplitudes(order, mixture, argument)
        angle = argument - mp.pi / 4
        normalized_derivative = derivative + value / (2 * argument)
        outgoing = mp.exp(-1j * angle) * (value - 1j * normalized_derivative)
        incident = mp.exp(1j * angle) * (value + 1j * normalized_derivative)
        errors.append(abs(outgoing / incident - phase))
    assert errors[-1] < min(errors[0], mp.mpf('0.006'))

    argument = mp.mpf('0.0000001')
    value, derivative = amplitudes(order, mixture, argument)
    log_scale = mp.log(argument / wave_number)
    incident = mp.exp(-order * log_scale) * (value + argument * derivative / order)
    reflected = mp.exp(order * log_scale) * (value - argument * derivative / order)
    assert abs(reflected / incident - target) < mp.mpf('1e-12')


if __name__ == '__main__':
    mp.mp.dps = 45
    for k0 in (mp.mpf('0.8'), mp.mpf('1.6')):
        for omega in (mp.mpf('0.4'), mp.mpf('1.5')):
            check_clock(k0, omega)
            for chi in (mp.mpf(0), mp.pi / 2, mp.pi):
                check_reflection(k0, omega, chi)
    print('finite shape-time interval and phase-dependent Bessel reflection verified')
