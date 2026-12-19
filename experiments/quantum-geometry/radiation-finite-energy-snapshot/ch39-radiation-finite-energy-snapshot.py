"""Replay late-shell zeros and the reciprocal-time phase integral."""

import argparse
from hashlib import sha256
from math import cos, exp, fsum, pi, sin
from pathlib import Path


SOURCES = (
    '14bfa21ff41c8c75846302c7f9157130d84249f37ff48b4a1a2d341a9ea5cd05',
    '4e7ff5f5029070616cef5eceb1074eda8c2b7fc9ea5b40fe0f8740629ef4e7d0',
    '43365ca38619fce1dc33727c96e34023aa82dcca4fdbc8b02e359502675dace2',
)
KAPPA = 1.25
HBAR_SCALE = 360.0


def require(condition, description):
    if not condition:
        raise ValueError(description)


def phase_distance():
    low, high = 0.125, 2.375
    steps = 16384
    measure_term = 2 * (high - low)
    for gap in (4.0, 16.0, 64.0, 256.0):
        width = (high - low) / steps
        direct = width * fsum(
            4 * sin((low + (j + 0.5) * width) * gap)**2 for j in range(steps)
        )
        exact = measure_term - (sin(2 * gap * high) - sin(2 * gap * low)) / gap
        error_bound = (high - low) * width**2 * (8 * gap**2) / 24
        require(abs(direct - exact) <= error_bound + 1e-12, 'phase distance quadrature')
        require(abs(exact - measure_term) <= 2 / gap, 'phase distance limit envelope')
        print(f'gap {gap:5.0f}: phase distance integral {exact:.8f}, limit {measure_term:.8f}')


def time_source(s):
    # f(s)=exp(-1/g) on (2,3) and zero outside, with g=(s-2)(3-s).
    g = (s - 2) * (3 - s)
    g_first = 5 - 2 * s
    f = exp(-1 / g)
    log_first = g_first / g**2
    log_second = -2 / g**2 - 2 * g_first**2 / g**3
    return f * (log_first**2 + log_second + 2 * log_first / s + KAPPA**2)


def inverse_power_derivatives(q, inverse_r, m, n):
    value = q**m * inverse_r**n
    first_log = -m * q - n * inverse_r
    second_ratio = first_log**2 + m * q**2 + n * inverse_r**2
    return value * first_log, value * second_ratio


def trace_kernel(t, s, gamma, integral):
    r = t - s
    q, inv = 1 / t, 1 / r
    c_first, c_second = inverse_power_derivatives(q, inv, 1, 1)
    q_squared_first, q_squared_second = inverse_power_derivatives(q, inv, 2, 1)
    r_squared_first, r_squared_second = inverse_power_derivatives(q, inv, 1, 2)
    b_first = 2 / KAPPA * ((integral - gamma / s) * c_first + gamma * (q_squared_first - r_squared_first))
    b_second = 2 / KAPPA * ((integral - gamma / s) * c_second + gamma * (q_squared_second - r_squared_second))
    return (
        (HBAR_SCALE / 2 * c_second + 2 * KAPPA * b_first) * cos(KAPPA * r)
        + (b_second - HBAR_SCALE * KAPPA * c_first) * sin(KAPPA * r)
    )


def energy_kernel(t, s, gamma, slope, integral):
    r = t - s
    q, inv = 1 / t, 1 / r
    cosine, sine = cos(KAPPA * r), sin(KAPPA * r)
    vacuum = HBAR_SCALE / 4 * (
        (q * inv**2 + q**2 * inv - KAPPA**2 * inv / 3) * cosine
        + KAPPA * q * inv * sine
    )
    covariance = slope * s + (integral - gamma / s + gamma * q) * inv - gamma * inv**2
    j_difference = -slope * s - gamma * inv**2 + gamma * q**2
    j_prime = slope + 2 * gamma / s**3
    j_source = slope * s - gamma / s**2
    average = inv * sine / KAPPA
    average_prime = inv * cosine - inv**2 * sine / KAPPA
    state = average * (q * j_difference + r * q**2 * covariance + j_prime / 2)
    state += average_prime * (s * q * covariance - j_source)
    return vacuum + state


def sampled_source(steps):
    return [(2 + (index + 0.5) / steps, time_source(2 + (index + 0.5) / steps) / steps)
            for index in range(steps)]


def response(t, source, kernel):
    return fsum(weight * kernel(t, s) for s, weight in source)


def check_shell_zeros(label, kernel):
    coarse = sampled_source(128)
    fine = sampled_source(256)
    brackets = []
    previous_time = 20.0
    previous_value = response(previous_time, coarse, kernel)
    for index in range(1, 65):
        time = 20 + index * pi / (8 * KAPPA)
        value = response(time, coarse, kernel)
        if previous_value * value < 0:
            for endpoint, earlier in ((previous_time, previous_value), (time, value)):
                refined = response(endpoint, fine, kernel)
                require(abs(refined - earlier) < 0.001 * abs(refined),
                        f'{label} sign stability under refinement')
            brackets.append((previous_time, time))
            if len(brackets) == 4:
                break
        previous_time, previous_value = time, value
    require(len(brackets) == 4, f'{label} four late sign changes')
    intervals = ', '.join(f'[{left:.4f}, {right:.4f}]' for left, right in brackets)
    print(f'{label}: {intervals}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('trace', type=Path)
    parser.add_argument('energy', type=Path)
    parser.add_argument('vacuum', type=Path)
    args = parser.parse_args()
    for path, digest in zip((args.trace, args.energy, args.vacuum), SOURCES):
        require(sha256(path.read_bytes()).hexdigest() == digest, f'pinned source: {path}')

    phase_distance()
    for state, gamma, slope, integral in (('vacuum', 0.0, 0.0, 0.0), ('Gaussian coefficients', 1.0, 7/3, 11/4)):
        check_shell_zeros(f'{state} trace', lambda t, s: trace_kernel(t, s, gamma, integral))
        check_shell_zeros(f'{state} energy', lambda t, s: energy_kernel(t, s, gamma, slope, integral))


if __name__ == '__main__':
    main()
