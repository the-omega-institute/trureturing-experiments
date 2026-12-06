"""Earliest-time bounds for strictly supported, real quadrupole histories."""
from fractions import Fraction as F
from math import ceil, comb, factorial, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import spherical_jn

from tt_retarded_tidal import angular, retarded


def front_bounds(ell):
    alpha = 5 * pi / 6
    low = 1 / (6 * ell ** 6 * alpha ** 5 * (pi - alpha))
    # Absolute endpoint derivatives of the three unnormalized TT weights.
    data = [(0.5, 135 / 256, [0, 0, 12, 36, 36]),
            (0.5, 75 / 128, [0, 4, 12, 24, 24]),
            (1, 5 / 32, [2, 4, 6, 6, 6])]
    for width, density_floor, derivatives in data:
        covariance = 1 - (1 - low) * 2 * width * density_floor * (1 - sin(width) / width)
        ratio = max(1 - ell, 0) / ell
        phase = 5 * pi / 4 * sum(
            v * ratio ** (j + 1) / (factorial((j + 1) // 2) * factorial(j // 2))
            for j, v in enumerate(derivatives))
        yield phase, covariance


def time_integrals(ell):
    # All polynomial products and both integration limits here are rational.
    coefficients = [F(0)] * 4 + [F(256 * (-1) ** j * comb(4, j)) for j in range(5)]

    def derivative(order):
        return [c * (factorial(i) // factorial(i - order))
                for i, c in enumerate(coefficients) if i >= order]

    def overlap(left, right, delay):
        # Integral from delay to 1 of left(s) right(s-delay).
        return sum(a * b * comb(j, k) * (-delay) ** (j - k)
                   * (1 - delay ** (i + k + 1)) / (i + k + 1)
                   for i, a in enumerate(left) for j, b in enumerate(right)
                   for k in range(j + 1))

    f2, f3 = derivative(2), derivative(3)
    terms = [(4, 1), (3, 2 / ell), (2, 3 / ell ** 2),
             (1, 3 / ell ** 3), (0, 3 / ell ** 4)]
    cross = sum(weight * overlap(coefficients, derivative(j), ell)
                for j, weight in terms) if ell < 1 else F(0)
    return cross, overlap(f2, f2, F(0)), overlap(f3, f3, F(0))


def spectral_replay(ell, edge=800):
    def integrand(z, kind):
        t = z / 2
        power = z ** 5 * (384 * spherical_jn(4, t) / t ** 4) ** 2
        if kind == 'number':
            return power
        y = z * ell
        if kind == 'radiation':
            return power * angular(y)
        return power * 2.5 * (np.exp(1j * y) * retarded(y)).real / y

    t = edge / 2
    jbound = 1 + 10 / t + 45 / t ** 2 + 105 / t ** 3 + 105 / t ** 4
    tail = 384 ** 2 * 64 * jbound ** 2 / (4 * t ** 4)
    y = edge * ell
    assert 2.5 / y * (1 + 2 / y + 3 / y ** 2 + 3 / y ** 3 + 3 / y ** 4) < 1
    grid = np.linspace(0, edge, ceil(edge / pi) + 1)
    output = []
    for kind in ('number', 'phase', 'radiation'):
        output.append(sum(quad(integrand, left, right, args=(kind,), epsabs=1e-11)[0]
                          for left, right in zip(grid, grid[1:])))
    return output, tail


def main():
    for sector, (k, a) in enumerate(front_bounds(0.97)):
        modulus = abs(complex(k, a))
        assert modulus < 0.986
        print(f"|m|={sector}  |phase|<={k:.8f}  |covariance|<={a:.8f}  modulus<={modulus:.8f}")
    for ell in (F(3, 20), F(1)):
        cross, norm2, norm3 = time_integrals(ell)
        assert all(isinstance(v, F) for v in (cross, norm2, norm3))
        time_phase = 5 * pi / (2 * float(ell)) * float(cross)
        lower = abs(time_phase) / (pi * sqrt(float(norm2 * norm3)))
        (number, phase, covariance), tail = spectral_replay(float(ell))
        assert abs(phase - time_phase) < tail + 2e-8
        assert lower > 7.42 if ell < 1 else cross == 0
        assert abs(covariance) > tail
        print(f"ell={float(ell):.2f}  I5={number:.6f}  unnormalized tail<{tail:.7g}"
              f"  K={phase/number:.9f}  A={covariance/number:.9f}  |K| certified >= {lower:.6f}")


if __name__ == '__main__':
    main()
