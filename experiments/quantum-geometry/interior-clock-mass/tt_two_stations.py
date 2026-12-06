"""Free-space angular concentration for a two-station TT readout (NumPy/SciPy)."""

from math import cos, pi, sin, sqrt, tan

import numpy as np
from scipy.linalg import eigvalsh


X0 = pi / 2
HALF_BAND = 0.01
CONE = 0.01


def transfer(x, mu):
    # Integrate both null segments along the same arm coordinate, 0 <= s <= 1.
    # A common exp(-i*x) drops from every power and Gram matrix.
    p, m = x * (mu + 1) / 2, x * (mu - 1) / 2
    return (np.exp(1j * (p - x)) * np.sinc(p / pi)
            + np.exp(1j * (m + x)) * np.sinc(m / pi)) / 2


def gram(x, low, order):
    # Integrate over t=cos(theta) in [low,1] and periodically over azimuth.
    t, weights = np.polynomial.legendre.leggauss(order)
    t = (1 + low + (1 - low) * t) / 2
    weights *= (1 - low) / 2
    phi = 2 * pi * np.arange(2 * order) / (2 * order)
    transverse = np.sqrt(1 - t[:, None]**2)
    nx, ny = transverse * np.cos(phi), transverse * np.sin(phi)
    dx, dy = transfer(x, nx), transfer(x, ny)
    pxx, pyy = 1 - nx**2, 1 - ny**2
    mixed = 2 * nx**2 * ny**2 - pxx * pyy
    power = abs(dx)**2 * pxx**2 + abs(dy)**2 * pyy**2 - 2 * (dx.conj() * dy).real * mixed
    ring = 2 * pi * power.mean(axis=1) * weights
    overlap = ring @ np.exp(1j * x * t)
    return np.array([[ring.sum(), overlap], [overlap.conjugate(), ring.sum()]])


def port_results(x, order):
    sky, cap = gram(x, -1, order), gram(x, cos(CONE), order)
    fixed = np.array([1, -1j])
    fraction = (np.vdot(fixed, cap @ fixed) / np.vdot(fixed, sky @ fixed)).real
    return np.array([fraction, eigvalsh(cap, sky)[-1]])


def analytic_ceiling():
    # Pair two polar caps with t >= t0 and t <= -t0 in the denominator.
    lo, hi = X0 * (1 - HALF_BAND), X0 * (1 + HALF_BAND)
    t0 = 0.92
    minimum_norm = 2 * t0 * sin(hi) / hi - hi * sqrt((1 - t0**2) / 2)
    cosine_bound = max(abs(cos(lo * t0)), abs(cos(hi)))
    numerator = 2 * (2 * sin(lo) / lo + hi * sin(CONE) / sqrt(2))**2
    assert minimum_norm > 0 and cosine_bound < 1
    return (1 - cos(CONE)) * numerator / (2 * (1 - t0) * minimum_norm**2 * (1 - cosine_bound))


if __name__ == "__main__":
    phase_error = max(X0 - X0 * (1 - HALF_BAND) * cos(CONE), X0 * HALF_BAND)
    leakage = tan(phase_error / 2)**2
    ceiling = analytic_ceiling()
    print(f"two-mode worst rejected/passed power <= {leakage:.9g}")
    print(f"uniform analytic all-sky cone fraction <= {ceiling:.9g}")
    for offset in (-HALF_BAND, 0, HALF_BAND):
        x = X0 * (1 + offset)
        rough, fine = port_results(x, 24), port_results(x, 48)
        np.testing.assert_allclose(rough, fine, atol=3e-13, rtol=0)
        assert 0 < fine[0] <= fine[1] < ceiling < 0.5
        print(f"x/x0={1+offset:.2f}  fixed={fine[0]:.10g}  optimum={fine[1]:.10g}")
    # An independent integration of the actual round-trip path checks complex phase.
    s = (np.arange(4096) + 0.5) / 4096
    for mu in (-0.89, 0.0, 0.77):
        direct = np.mean(np.exp(1j * X0 * mu * s) * np.cos(X0 * (1 - s)))
        assert abs(direct - transfer(X0, mu)) < 3e-8
