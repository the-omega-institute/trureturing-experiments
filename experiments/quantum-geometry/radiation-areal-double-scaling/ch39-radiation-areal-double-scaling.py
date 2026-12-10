"""Exact normalization checks and finite-cutoff sound Husimi diagnostics."""

import argparse
import hashlib
from fractions import Fraction as Q
from pathlib import Path

import numpy as np


def verify_sources(sources):
    pins = {
        "radiation-homogeneous-areal-quadratic/README.md":
            "f116bef8987a0078fe85e3aa16d8423c51f7fbf9ecd1c7c6ac80473d5b53054e",
        "radiation-areal-reciprocal-quantization/README.md":
            "5d91a6b6c834db633c94de12cfc943df16c82158e49298f9bc27631a6080689a",
        "radiation-areal-anti-wick-obstruction/README.md":
            "be5b60f66271dc268e158445c86d9a56ffc2c70ae743c55113e8a74d313a7952",
    }
    for name, expected in pins.items():
        source = sources / name
        assert hashlib.sha256(source.read_bytes()).hexdigest() == expected, source


def verify_exact_algebra():
    for curvature in (Q(1, 2), Q(2), Q(-7, 5)):
        for momentum in (Q(2, 3), Q(-1), Q(3)):
            for conformal_hubble in (Q(1, 4), Q(1), Q(3, 2)):
                Cstar = Q(3, 2)
                q = (3 * momentum / 2 - 2 * conformal_hubble * curvature) / Cstar
                s = (momentum - 2 * conformal_hubble * curvature) / Cstar
                ell = 2 * conformal_hubble * curvature / (3 * Cstar)
                assert 2 * q / 3 - s == ell

                # Taylor linear part of (1-exp(-q))s_x+exp(-q)s q_x.
                qx, ellx = Q(7, 3), Q(4, 5)
                sx = 2 * qx / 3 - ellx
                assert q * sx + s * qx == 4 * q * qx / 3 - q * ellx - ell * qx

    # Exact finite sums used for the leading point variances.
    for N in (1, 11, 128):
        assert sum(range(1, N + 1)) == N * (N + 1) // 2
        assert sum(k**3 for k in range(1, N + 1)) == (N * (N + 1) // 2)**2


def constitutive_energy(d):
    """E_*(d) from the unique t>=1 with t³-(9/16)d²t-1=0."""
    a = 0.75 * np.abs(d)
    t = 1 + a
    # The positive root is bracketed by max(1,a) and 1+a.
    # Newton from the upper end stays above this root, with positive slope.
    for _ in range(16):
        t -= ((t - a) * (t + a) * t - 1) / (3 * t**2 - a**2)
    return (4 * t - t**-2) / 3


def verify_constitutive():
    velocities = np.array([-0.999, -0.8, -0.1, 0, 0.1, 0.8, 0.999])
    t = (1 - velocities**2)**(-1 / 3)
    d = 4 / 3 * velocities * t
    expected = (1 + velocities**2 / 3) * t
    actual = constitutive_energy(d)
    np.testing.assert_allclose(actual, expected, rtol=1e-13)
    assert np.all(actual >= np.abs(d))
    assert np.all(actual <= np.abs(d) + 1)


def sample_exact_energy(N, hbar, samples, rng, grid_factor=8):
    # Fixed physical constants Hubble*=C*=R*=m*=a*=1, with M²=1/3.
    # We report the symbol divided by 2*pi*Hubble(t), at a(t)=1.
    k = np.arange(1, N + 1)
    omega_root = np.sqrt(k / np.sqrt(3))
    grid = grid_factor * N
    output = []
    slope_output = []
    for first in range(0, samples, 16):
        count = min(16, samples - first)
        sound_qc = rng.normal(size=(count, 2, N)) * np.sqrt(hbar) / omega_root
        sound_pc = rng.normal(size=(count, 2, N)) * np.sqrt(hbar) * omega_root
        q = 1.5 * sound_pc - 2 * sound_qc
        s = sound_pc - 2 * sound_qc
        ell = 2 / 3 * sound_qc

        def interpolate(coefficients):
            spectrum = np.zeros((count, grid // 2 + 1), dtype=complex)
            spectrum[:, 1:N + 1] = (
                coefficients[:, 0] - 1j * coefficients[:, 1]
            ) * grid / (2 * np.sqrt(np.pi))
            return (
                np.fft.irfft(spectrum, n=grid, axis=1),
                np.fft.irfft(spectrum * (1j * np.arange(grid // 2 + 1)), n=grid, axis=1),
            )

        q_grid, qx = interpolate(q)
        s_grid, sx = interpolate(s)
        _, ellx = interpolate(ell)
        # Exact L, using a numerically stable form of the cancellation.
        u = s_grid * np.exp(-q_grid)
        L = ellx - np.expm1(-q_grid) * sx + u * qx
        nonlinear = 4 / 3 * q_grid * qx
        energy = np.mean(
            np.exp(q_grid)
            + np.exp(u - q_grid) * constitutive_energy(np.exp(q_grid - u) * L),
            axis=1,
        )
        output.extend(energy)
        slope_output.extend(np.mean(np.abs(L - nonlinear), axis=1) / (hbar * N**3))
    return np.array(output), np.array(slope_output)


def normal_product_expectation(scale, order):
    nodes, weights = np.polynomial.hermite.hermgauss(order)
    # For a standard normal use sqrt(2)*node and weight/sqrt(pi).
    values = constitutive_energy(2 * scale * nodes[:, None] * nodes[None, :])
    return np.sum(weights[:, None] * weights[None, :] * values) / np.pi


def verify_limits(samples):
    A = 9 / (8 * np.sqrt(3) * np.pi)
    critical_lambda = 16
    scale = 4 * critical_lambda * A / (3 * np.sqrt(2))
    critical_target = 1 + normal_product_expectation(scale, 128)
    refine = 1 + normal_product_expectation(scale, 160)
    assert abs(critical_target - refine) < 0.003
    supercritical_target = (4 * A / (3 * np.sqrt(2))) * (2 / np.pi)
    print(f"Critical target H/(2*pi*Hubble)={critical_target:.8f}")
    print(f"Supercritical target H/(2*pi*Hubble*h*N^3)={supercritical_target:.8f}")
    rng = np.random.default_rng(395128)
    for N in (128, 512, 2048):
        sub, _ = sample_exact_energy(N, N**-4.0, samples, rng)
        crit, crit_error = sample_exact_energy(N, critical_lambda * N**-3.0, samples, rng)
        h = N**-2.5
        sup, sup_error = sample_exact_energy(N, h, samples, rng)
        sup /= h * N**3
        print(
            f"N={N:4d} sub={np.median(sub):.8f} "
            f"critical={np.median(crit):.8f} "
            f"super={np.median(sup):.8f} "
            f"L1 slope residual/r_N={np.median(crit_error):.6f}/{np.median(sup_error):.6f}"
        )
        if N == 2048:
            assert abs(np.median(sub) - 2) < 0.01
            assert abs(np.median(crit) - critical_target) < 0.08 * critical_target
            assert abs(np.median(sup) - supercritical_target) < 0.30 * supercritical_target
            assert np.median(crit_error) < 0.08
            assert np.median(sup_error) < 0.12

    # Same Gaussian draw and coefficients, two spatial resolutions.
    N = 512
    coarse, _ = sample_exact_energy(N, critical_lambda / N**3, 12, np.random.default_rng(0), 8)
    fine, _ = sample_exact_energy(N, critical_lambda / N**3, 12, np.random.default_rng(0), 16)
    assert np.max(np.abs(coarse - fine)) < 0.01
    print(f"Spatial grid refinement maximum difference={np.max(np.abs(coarse-fine)):.6e}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sources", type=Path, default=Path(__file__).resolve().parent.parent,
        help="directory containing the predecessor experiment directories",
    )
    args = parser.parse_args()
    verify_sources(args.sources)
    verify_exact_algebra()
    verify_constitutive()
    print("Three source pins and exact normalization checks passed.")
    verify_limits(256)
    print("All exact algebra and finite-cutoff diagnostics passed.")


if __name__ == "__main__":
    main()
