#!/usr/bin/env python3
"""Replay the curvature energy variation and growth-rate invariance."""

import argparse
from fractions import Fraction
from hashlib import sha256
from math import exp, isclose, log
from pathlib import Path


def check_curvature():
    # u=eta**m gives delta R=6 m(m+1) eta**(m-4)/A**2.
    # Compute 2 R00 delta R and 6 H delta(dot R) independently.
    amplitude = Fraction(7, 3)
    for power in (0, 1, 2, 3, 4, 7):
        time = Fraction(5, 2)
        scale = amplitude * time
        hubble = 1 / (amplitude * time**2)
        potential = power * (power + 1) * time**(power - 2)
        curvature = 6 * potential / scale**2
        curvature_time_derivative = (power - 4) * curvature / (amplitude * time**2)
        tensor_energy = scale**4 * (
            6 * hubble**2 * curvature + 6 * hubble * curvature_time_derivative
        )
        expected = 36 * (power - 3) * potential / time**2
        assert tensor_energy == expected


def rate(effective_scale, coefficient):
    lower = effective_scale
    upper = max(2 * lower, 2 * coefficient**.5)
    while upper**2 * log(upper / effective_scale) < coefficient:
        upper *= 2
    for _ in range(80):
        middle = (lower + upper) / 2
        if middle**2 * log(middle / effective_scale) < coefficient:
            lower = middle
        else:
            upper = middle
    return (lower + upper) / 2


def check_rates():
    coupling, quantum = 2., .3
    coefficient = 24 / (coupling * quantum)
    for curvature_coupling in (-.035, 0., .008):
        mass_scale = 1.7
        normalization = 2**.5 * exp(19 / 30 - 0.5772156649015329)
        effective_scale = normalization * mass_scale * exp(
            144 * curvature_coupling / (coupling * quantum)
        )
        root = rate(effective_scale, coefficient)
        assert isclose(root**2 * log(root / effective_scale), coefficient, rel_tol=1e-11)
        for shift in (-2., .6, 1.):
            changed_coupling = curvature_coupling - coupling * quantum * shift / 144
            changed_scale = normalization * mass_scale * exp(shift) * exp(
                144 * changed_coupling / (coupling * quantum)
            )
            assert isclose(rate(changed_scale, coefficient), root, rel_tol=1e-13)
        for cutoff in (.9 * root, 1.1 * root):
            allowed = effective_scale <= cutoff * exp(-coefficient / cutoff**2)
            assert allowed == (root <= cutoff)
        print(f"curvature coupling {curvature_coupling:+.3f}, proper-time rate {root:.9g}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-retarded-growth":
            "ad97494a62f01738e585a27a97216d5971f42f9c716d544b539c7439622546f1",
        "radiation-log-profile-response":
            "1d1860cc5380c4be1a6a02d2c560673aae3d22a8f468a6986e9c82d9bd2a0749",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest
    check_curvature()
    check_rates()
    print("Twenty-four curvature, scale-change and rate fixtures passed")


if __name__ == "__main__":
    main()
