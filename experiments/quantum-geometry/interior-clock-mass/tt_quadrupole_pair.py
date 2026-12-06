"""Partial transpose of two simultaneous pulsed quadrupoles in linearized gravity."""
from itertools import product
from math import asinh, cos, hypot, exp, pi, sin, sinh, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from tt_retarded_tidal import C, OMEGA, angular_integral, retarded


def phase_response(y):
    return 2.5 * (np.exp(1j * y) * retarded(y)).real / y


def band_response(center, half_width=0.01):
    # Unit-integral number spectrum, supported on this fractional band.
    def average(response):
        return quad(lambda t: cos(pi * t / 2) ** 2 * response(center * (1 + half_width * t)),
                    -1, 1, epsabs=1e-12)[0]
    return average(phase_response), average(angular_integral)


def partial_transpose_spectrum(n, k, a, material=0):
    # Direct coherent-state inner products in a real two-mode representation
    # of the two radiated tags. Different bit assignments can share a mode.
    bits = list(product((0, 1), repeat=2))
    tags = [sqrt(n) * np.array([i + a * j, sqrt(max(0, 1 - a * a)) * j])
            for i, j in bits]
    rho = np.empty((4, 4), dtype=complex)
    for p, ((i, j), alpha) in enumerate(zip(bits, tags)):
        for q, ((r, s), beta) in enumerate(zip(bits, tags)):
            delta = alpha - beta
            loss = delta @ delta + material * ((i - r) ** 2 + (j - s) ** 2)
            rho[p, q] = np.exp(-loss / 2 + 1j * n * k * (i * j - r * s)) / 4
    assert abs(np.trace(rho) - 1) < 1e-15 and np.linalg.eigvalsh(rho)[0] >= -1e-14
    return np.linalg.eigvalsh(rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4))


def bell_spectrum(n, k, a):
    coherence = exp(-n / 2)
    minus, plus = exp(-n * (1 - a)), exp(-n * (1 + a))
    eigenvalues = []
    for parity, trig in [(1, cos), (-1, sin)]:
        trace = 2 + parity * (minus + plus)
        gap = sqrt((minus - plus) ** 2 + 16 * coherence ** 2 * trig(n * k / 2) ** 2)
        eigenvalues.extend(((trace - gap) / 8, (trace + gap) / 8))
    return sorted(eigenvalues)


def main():
    threshold = brentq(lambda y: 2.5 * abs(retarded(y)) / y - 1, 1.1, 1.2)
    print(f"monochromatic y*={threshold:.9f}, D*={threshold * C / OMEGA:.3f} m")
    print("y0      D(km)     K         A        |K+iA|    min PT at N=0.2")
    for y in (0.9, 1, 1.15, 1.2, 2, OMEGA * 100000 / C):
        k, a = band_response(y)
        # Independent contraction of full-sky radiation versus the imaginary
        # part of the retarded response, before averaging over the band.
        for yy in (y * 0.99, y, y * 1.01):
            assert abs(angular_integral(yy) - 2.5 * (np.exp(1j * yy) * retarded(yy)).imag / yy) < 2e-13
        for n in (0, 0.005, 0.2, 1, 2):
            spec = partial_transpose_spectrum(n, k, a)
            np.testing.assert_allclose(spec, bell_spectrum(n, k, a), rtol=0, atol=4e-15)
            decision = sin(n * k / 2) ** 2 > sinh(n * (1 - a) / 2) * sinh(n * (1 + a) / 2)
            assert (spec[0] < -1e-13) == decision
        value = partial_transpose_spectrum(0.2, k, a)[0]
        print(f"{y:7.3f} {y*C/OMEGA/1000:7.3f} {k:9.6f} {a:9.6f} {abs(complex(k,a)):9.6f} {value: .9f}")

    k, a = band_response(1)
    n = 0.2
    limit = 2 * asinh(hypot(sin(n * k / 2), sinh(n * a / 2))) - n
    for offset in (-0.001, 0, 0.001):
        eig = partial_transpose_spectrum(n, k, a, limit + offset)[0]
        assert abs(eig) < 1e-14 if offset == 0 else eig * offset > 0
    print(f"independent unobserved material record M < {limit:.9f} per driven site")


if __name__ == "__main__":
    main()
