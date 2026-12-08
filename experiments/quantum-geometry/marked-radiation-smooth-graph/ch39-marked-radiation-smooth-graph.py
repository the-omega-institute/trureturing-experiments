"""Smooth-window graph norms for the marked planar radiation cubic.

Run with Python 3, NumPy and SciPy. The finite sums use Gaussian quadrature
and the full chiral branch. The mixed branch is truncated and refined.
"""

from itertools import permutations
from math import comb, factorial, log, pi, sqrt

import numpy as np
from scipy.special import roots_legendre


C = 1 / sqrt(3)
J = 1j * C
L = 1 / (3 * C)
VOLUME = (2 * pi)**3
PREF = L**3 / (4 * C**3.5 * sqrt(2 * VOLUME))
POWERS = (-1, 0, 1, 2, 3)


def bump_derivatives(nodes, halfwidth, maximum):
    # Derivatives of exp[-1/(1-z^2)] on -1<z<1 by the product rule.
    derivatives = [np.exp(-1 / (1 - nodes**2))]
    exponent = [None] + [
        -factorial(order) / 2 * (
            (1 - nodes)**(-order - 1) + (-1)**order * (1 + nodes)**(-order - 1)
        )
        for order in range(1, maximum + 1)
    ]
    for degree in range(maximum):
        derivatives.append(sum(
            comb(degree, order) * exponent[order + 1] * derivatives[degree - order]
            for order in range(degree + 1)
        ))
    return [value / halfwidth**degree for degree, value in enumerate(derivatives)]


def raw_mixed_symbol(k, n, t):
    # Independently polarize the unreduced trace and momentum contributions.
    spatial = J * np.array([-k, k + n, -n])
    temporal = J * np.array([k, -k - n, -n])
    u = temporal - 2 / t
    W = -3 * t * (u + 1 / t)
    du, ddu, dW = spatial * u, spatial**2 * u, spatial * W
    trace_one = 1.5 * t**3 * ddu
    p = W - trace_one
    cC1 = -2 * dW / 3

    def second_trace(i, j):
        return -t**2 / 2 * (
            (W[i] * W[j] - 2 * W[i] * trace_one[j]) / (3 * t**3)
            + 1.5 * t * (4 * u[i] * ddu[j] + 3.5 * du[i] * du[j])
            + dW[i] * dW[j] / (6 * t)
        )

    total = 0j
    for i, j, ell in permutations(range(3)):
        trace_two = second_trace(j, ell)
        cC2 = p[j] * du[ell] - 2 / 3 * (spatial[j] + spatial[ell]) * trace_two
        total += (
            -2 / (3 * t**2) * trace_one[i] * trace_two
            - 1.5 * t**2 * (4 * u[i] * u[j] * ddu[ell] + 7 * u[i] * du[j] * du[ell])
            + .75 * (cC1[i] * cC2 - u[i] * cC1[j] * cC1[ell])
        )
    return total / (3 * t**2)


def mixed_coefficients(n, moments):
    inverse, constant, linear, square, cube = (moments[j] for j in POWERS)
    a = -5 * linear / 9 - n**2 * cube / 9 - J * n * square / 18
    b = (
        4 * inverse / 3 - 19 * n**2 * linear / 9 - n**4 * cube / 9
        - J * (3.5 * n * constant - 5 * n**3 * square / 18)
    )
    d = (
        4 * n**2 * inverse / 3 - 5 * n**4 * linear / 3
        - J * (11 * n**3 * constant / 3 - 5 * n**5 * square / 9)
    )
    return a, b, d


def check_mixed_symbol():
    for k, n, t in ((1, 1, .8), (1, 3, 1.1), (3, 2, 1.2), (9, 4, .91)):
        a, b, d = mixed_coefficients(n, {j: t**j for j in POWERS})
        X = k * (k + n)
        expected = (a * X**2 + b * X + d).conjugate() / t**2
        np.testing.assert_allclose(raw_mixed_symbol(k, n, t), expected, rtol=3e-13)
    print("Four independent trace polarizations agree with the mixed symbol.")


def integrated_data(times, weights, window, indices):
    phase = np.exp(2j * C * indices[:, None] * times[None, :])
    moments = {power: (phase @ (weights * window * times**power)) for power in POWERS}
    chiral = {power: np.dot(weights, window * times**power) for power in POWERS}
    return chiral, mixed_coefficients(indices, moments), phase


def chiral_norm(k, moments):
    first = np.arange(1, k, dtype=float)
    second = k - first
    product = k * first * second
    x = k**2 - first * second
    bracket = (
        -4.5j * C**5 * product * x * moments[2]
        - 5 * C**4 * x**2 * moments[1]
        + 1.5j * C**3 * product * moments[0]
        + 4 * C**2 * x * moments[-1]
    )
    return 2 * PREF**2 * np.sum(np.abs(bracket)**2 / product)


def mixed_norm(k, indices, coefficients):
    a, b, d = coefficients
    X = k * (k + indices)
    return 4 * PREF**2 * np.sum(np.abs(a * X**2 + b * X + d)**2 / (indices * X))


def short_data(profile, quadrature, count):
    nodes, weights = roots_legendre(quadrature)
    center, width = 1., .34
    times = center + width * nodes
    weights *= width
    values = bump_derivatives(nodes, width, 5)
    if profile == 0:
        window, first, second = values[:3]
        zero_moments = ()
    elif profile == 1:
        window, first, second = [
            values[degree] + center * values[degree + 1] for degree in (1, 2, 3)
        ]
        zero_moments = (0, 2)
    else:
        window, first, second = values[3:]
        zero_moments = (0, 1, 2)

    indices = np.arange(1, count + 1, dtype=float)
    moments, coefficients, phase = integrated_data(times, weights, window, indices)
    for degree in zero_moments:
        assert abs(moments[degree]) < 1e-10
        moments[degree] = 0.
    Lf = .75 * times**3 * second + 4.75 * times**2 * first
    harmonic = phase @ (weights * Lf)
    np.testing.assert_allclose(coefficients[0][:64], harmonic[:64] / 9, rtol=1e-7, atol=6e-8)
    return moments, coefficients, harmonic


def check_short_windows():
    incoming = (512, 2048, 8192, 32768, 65536, 131072)
    indices = np.arange(1, 2049, dtype=float)
    for profile in (0, 1, 3):
        moments, coefficients, harmonic = short_data(profile, 1920, len(indices))
        coarse_count = 1536
        coarse_moments, coarse_coefficients, coarse_harmonic = short_data(profile, 1664, coarse_count)
        if profile == 0:
            expected = 27 * C**6 * PREF**2 * moments[2]**2 / 56
        elif profile == 1:
            expected = 100 * C**8 * PREF**2 * moments[1]**2
        else:
            expected = 4 * PREF**2 * np.sum(np.abs(harmonic)**2 / indices) / 81
        assert expected > 0
        chiral = [chiral_norm(k, moments) for k in incoming]
        mixed = [mixed_norm(k, indices, coefficients) for k in incoming]
        total = np.array(chiral) + mixed
        refined = chiral_norm(incoming[-1], coarse_moments) + mixed_norm(
            incoming[-1], indices[:coarse_count], coarse_coefficients
        )
        np.testing.assert_allclose(refined, total[-1], rtol=1e-5)
        power = 8 if profile == 0 else 6
        ratios = [s / k**power / expected for s, k in zip(total, incoming)]
        if profile == 1:
            chiral_ratios = [s / k**6 / expected for s, k in zip(chiral, incoming)]
            slope = (chiral_ratios[-1] - chiral_ratios[-2]) / log(2)
            mixed_limit = 4 * PREF**2 * np.sum(np.abs(harmonic)**2 / indices) / 81
            mix_ratio = mixed[-1] / incoming[-1]**6 / mixed_limit
            assert abs(slope - 1) < .002
            assert abs(mix_ratio - 1) < .01
            print(f"Short F2=0 fixture. Chiral logarithmic coefficient ratio={slope:.9f}, "
                  f"mixed K^6 coefficient ratio={mix_ratio:.9f}.")
            continue
        assert abs(ratios[-1] - 1) < .005
        label = "F2 nonzero" if profile == 0 else "F1=F2=0"
        print(f"Short {label} fixture. Ratios to predicted leading norm {np.array(ratios)}.")
        if profile == 3:
            coarse = 4 * PREF**2 * np.sum(np.abs(coarse_harmonic)**2 / indices[:coarse_count]) / 81
            np.testing.assert_allclose(coarse, expected, rtol=1e-5)


def check_long_window():
    period = pi / C
    halfwidth = .19
    centers = np.array([.75, 1.45, 2.3, 3.2])
    nodes, bump_weights = roots_legendre(128)
    original = centers[:, None] + halfwidth * nodes
    translated = original + period
    weighted_bump = halfwidth * bump_weights * bump_derivatives(nodes, halfwidth, 0)[0]

    def difference_moment(degree):
        return (translated**degree - original**degree) @ weighted_bump

    constraints = np.vstack([
        np.full(len(centers), weighted_bump.sum()),
        difference_moment(10 / 3),
        difference_moment(-2),
    ])
    _, singular, right_vectors = np.linalg.svd(constraints / np.linalg.norm(constraints, axis=1)[:, None])
    assert singular[-1] > 1e-3
    shape = right_vectors[-1]
    nonzero_mean = (-4 / 13) * (difference_moment(-1) @ shape)
    assert abs(nonzero_mean) > 1e-4
    shape /= nonzero_mean
    np.testing.assert_allclose(constraints @ shape, 0, rtol=0, atol=2e-9)

    # Integrate f(t)=1/4 integral_0^t (s^-2 - t^-16/3 s^10/3)g(s) ds.
    # Split the quadrature at all bump endpoints and across the intervening gaps.
    all_centers = np.concatenate([centers, centers + period])
    amplitudes = np.concatenate([-shape, shape])
    endpoints = np.sort(np.concatenate([all_centers - halfwidth, all_centers + halfwidth]))
    intervals = np.concatenate([
        np.linspace(left, right, int(np.ceil((right - left) / .25)) + 1)[:-1]
        for left, right in zip(endpoints[:-1], endpoints[1:])
    ] + [endpoints[-1:]])
    interval_nodes, interval_weights = roots_legendre(104)
    radii = np.diff(intervals) / 2
    times = ((intervals[1:] + intervals[:-1])[:, None] / 2 + radii[:, None] * interval_nodes).ravel()
    weights = (radii[:, None] * interval_weights).ravel()
    window, applied = np.zeros_like(times), np.zeros_like(times)
    for center, amplitude in zip(all_centers, amplitudes):
        lower = center - halfwidth
        upper = np.clip(times, lower, center + halfwidth)
        radius = (upper - lower) / 2
        samples = (upper + lower)[:, None] / 2 + radius[:, None] * nodes
        position = (samples - center) / halfwidth
        exponent = np.divide(-1, 1 - position**2, where=radius[:, None] > 0,
                             out=np.full_like(samples, -np.inf))
        local = np.exp(exponent)
        kernel = samples**-2 - times[:, None]**(-16 / 3) * samples**(10 / 3)
        window += .25 * amplitude * radius * ((local * kernel) @ bump_weights)
        inside = np.abs(times - center) < halfwidth
        applied[inside] += amplitude * bump_derivatives((times[inside] - center) / halfwidth, halfwidth, 0)[0]

    indices = np.arange(1, 513, dtype=float)
    moments, coefficients, phase = integrated_data(times, weights, window, indices)
    np.testing.assert_allclose([moments[0], moments[1], moments[2]], [1, 0, 0], atol=1e-8, rtol=0)
    harmonic_residual = np.max(np.abs(phase @ (weights * applied)))
    assert harmonic_residual < 2e-8
    np.testing.assert_allclose(coefficients[0][:64], 0, atol=2e-8, rtol=0)
    # Translation by one period cancels the top coefficient exactly at every harmonic.
    moments[0], moments[1], moments[2] = 1., 0., 0.
    coefficients = (np.zeros_like(indices), coefficients[1], coefficients[2])
    expected = .75 * C**6 * PREF**2
    ratios = [
        (chiral_norm(k, moments) + mixed_norm(k, indices, coefficients)) / k**4 / expected
        for k in (512, 2048, 8192, 32768, 65536)
    ]
    assert abs(ratios[-1] - 1) < .005
    print(f"Long translated fixture, harmonic residual {harmonic_residual:.3g}.")
    print(f"Long translated fixture, ratios to predicted K^4 norm {np.array(ratios)}.")


if __name__ == "__main__":
    check_mixed_symbol()
    check_short_windows()
    check_long_window()
