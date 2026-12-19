#!/usr/bin/env python3
"""Finite numerical checks of the analytic cutoff-escape argument."""
import argparse
from hashlib import sha256
from math import ceil, cos, erf, exp, log, pi, sqrt
from pathlib import Path


PINS = {
    "radiation-areal-reciprocal-quantization": "5d91a6b6c834db633c94de12cfc943df16c82158e49298f9bc27631a6080689a",
    "radiation-homogeneous-areal-quadratic": "f116bef8987a0078fe85e3aa16d8423c51f7fbf9ecd1c7c6ac80473d5b53054e",
}


def check_sources(source_directory):
    for slug, digest in PINS.items():
        source = source_directory / slug / "README.md"
        assert sha256(source.read_bytes()).hexdigest() == digest, source


def mode_variances(k, hubble, trace, hbar):
    omega = k / sqrt(3)
    x = k*k / (6*hubble*hubble)
    a = -hubble*(1+x)/trace
    b = hubble*(1+3*x)
    frozen = hubble*sqrt(1+5*x)
    sound_variance = hbar*((9/4)*omega+4*hubble*hubble/omega)/(-2*hubble*trace)
    frozen_variance = hbar*(frozen+b*b/frozen)/(4*a*trace*trace)
    return sound_variance, frozen_variance


def interval_probability(radius, mean, sigma):
    scale = sqrt(2)*sigma
    return (erf((radius-mean)/scale)+erf((radius+mean)/scale))/2


def check_gaussian_bound():
    checks = 0
    for h, trace, hbar in ((1, -3, 0.1), (0.3, -5, 2), (4, -0.2, 0.5)):
        for k in (1, 2, 8, 32, 128, 512):
            variances = mode_variances(k, h, trace, hbar)
            for variance in variances:
                assert variance > 0
                sigma = sqrt(variance)
                for radius in (0.1, 1, 3):
                    maximum = interval_probability(radius, 0, sigma)
                    for shift in (-10, -1, 0, 1, 10):
                        assert interval_probability(radius, shift, sigma) <= maximum + 1e-14
                        checks += 1
        for polarization in (0, 1):
            v = mode_variances(10**6, h, trace, hbar)[polarization]
            doubled = mode_variances(2*10**6, h, trace, hbar)[polarization]
            assert abs(doubled/v-2) < 1e-7
            checks += 1
    return checks


def check_jensen():
    checks = 0
    size = 4096
    for k in (1, 3, 7):
        for coefficient in (-4, -0.5, 0, 0.5, 4):
            for mean in (-2, 0, 1):
                for unresolved in (-3, 0, 3):
                    values = [
                        exp(mean+coefficient*cos(k*2*pi*i/size)/sqrt(pi)
                            +unresolved*cos((k+2)*2*pi*i/size))
                        for i in range(size)
                    ]
                    observed = sum(values)/size
                    lower = exp(mean+abs(coefficient)/(2*sqrt(pi)))/2
                    assert observed >= lower
                    for sign in (-1, 1):
                        weighted = sum(
                            value*(1+sign*cos(k*2*pi*i/size))
                            for i, value in enumerate(values)
                        )/size
                        assert weighted + 1e-12 >= exp(mean+sign*coefficient/(2*sqrt(pi)))
                        assert weighted <= 2*observed + 1e-12
                    checks += 1
    return checks


def check_blocks():
    results = []
    a = 1/(2*sqrt(pi))
    delta = 1
    for pol in (0, 1):
        previous = float("inf")
        for n in (16, 64, 256, 1024):
            first = ceil(n/2)
            variances = [mode_variances(k, 1, -3, 1)[pol] for k in range(first, n+1)]
            sigma = sqrt(min(variances))
            theta = interval_probability(delta*sqrt(n), 0, sigma)
            assert 0 < theta < 1
            log_bound = (n-first+1)*log(theta)
            bound = exp(log_bound)+2*exp(-a*delta*sqrt(n))
            assert bound < previous
            previous = bound
            results.append((pol, n, bound))
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    args = parser.parse_args()
    check_sources(args.source_directory)
    print("Pinned sources:", len(PINS))
    print("Gaussian and asymptotic variance checks:", check_gaussian_bound())
    print("Jensen fixtures:", check_jensen())
    for pol, n, bound in check_blocks():
        print(("sound", "frozen")[pol], "N =", n, "norm bound =", f"{bound:.7g}")


if __name__ == "__main__":
    main()
