#!/usr/bin/env python3
"""Replay the curl canonical split, shell bounds, and material source response."""

from fractions import Fraction as F
from itertools import product
from math import exp


def check_canonical_split():
    inverse_x, inverse_z = F(2, 3), F(7, 5)
    magnetic = F(3, 2) * inverse_x * inverse_z
    for kx, kz in product(range(-3, 4), repeat=2):
        if not (kx or kz):
            continue
        radius = inverse_x * kx**2 + inverse_z * kz**2
        mass = magnetic / radius
        for p, curl_rate in [(F(1), F(0)), (F(0), F(1))]:
            # These are the imaginary coefficients of the electric and
            # connection Fourier components in the chosen real phase.
            dx = -inverse_x * kx * p / radius - kz * mass * curl_rate
            dz = -inverse_z * kz * p / radius + kx * mass * curl_rate
            assert -kx * dx - kz * dz == p
            for dbx, dbz in [(F(1), F(0)), (F(0), F(1))]:
                delta_curl = -kz * dbx + kx * dbz
                delta_material = -(inverse_x * kx * dbx + inverse_z * kz * dbz) / radius
                assert dx * dbx + dz * dbz == mass * curl_rate * delta_curl + p * delta_material
    print("Verified the canonical splitting on 48 nonzero modes, with both axes.")


def check_shell_bounds():
    # With max norm n, the shell has 8n lattice points. Integral comparability
    # to the Euclidean norm only changes the upper bound by a constant.
    for exponent in (4, 3, 8):
        for level in range(7):
            lower = 2**level
            weight = sum(F(8 * n, n**exponent) for n in range(lower, 2 * lower))
            assert weight <= 12 * F(lower) ** (2 - exponent)
            outer = (4 * lower - 1) ** 2
            inner = (2 * lower - 1) ** 2
            assert outer - inner == 12 * lower**2 - 4 * lower
    print("Verified dyadic shell bounds for radiative, mixed, and material pairs.")


def oscillator_rhs(time, curvature, velocity, scale):
    # Smooth coefficient fixture a=e^(t/10), b=e^(-t/5), with mode (K,K),
    # unit m and p. This tests the sourced equation's high-mode estimate.
    inverse_x, inverse_z = exp(-time / 5), exp(2 * time / 5)
    radius = inverse_x + inverse_z
    radius_rate = (-inverse_x + 2 * inverse_z) / 5
    kappa = exp(time / 5) / 2
    source = 3 / (5 * kappa * radius)
    damping = 2 / 5 - radius_rate / radius
    return velocity, source - damping * velocity - scale**2 * radius * curvature


def integrate(scale, steps_per_scale):
    steps = scale * steps_per_scale
    step = 1 / steps
    curvature, velocity, peak = 0.0, 0.0, 0.0
    for index in range(steps):
        time = index * step
        k1f, k1v = oscillator_rhs(time, curvature, velocity, scale)
        k2f, k2v = oscillator_rhs(
            time + step / 2, curvature + step * k1f / 2, velocity + step * k1v / 2, scale
        )
        k3f, k3v = oscillator_rhs(
            time + step / 2, curvature + step * k2f / 2, velocity + step * k2v / 2, scale
        )
        k4f, k4v = oscillator_rhs(
            time + step, curvature + step * k3f, velocity + step * k3v, scale
        )
        curvature += step * (k1f + 2 * k2f + 2 * k3f + k4f) / 6
        velocity += step * (k1v + 2 * k2v + 2 * k3v + k4v) / 6
        peak = max(peak, abs(curvature))
    return scale**2 * curvature, scale**2 * peak


def main():
    check_canonical_split()
    check_shell_bounds()
    print("K   K² F(1)       K² max |F|")
    for scale in (4, 8, 16, 32, 64, 128):
        coarse_endpoint, coarse_peak = integrate(scale, 80)
        endpoint, peak = integrate(scale, 160)
        assert abs(coarse_endpoint - endpoint) < 1e-6
        assert abs(coarse_peak - peak) < 3e-4
        assert 0.4 < peak < 0.8
        print(f"{scale:<3} {endpoint: .8f}   {peak:.8f}")


if __name__ == "__main__":
    main()
