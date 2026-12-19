#!/usr/bin/env python3
"""Replay exact homogeneous volume-clock identities and comparison phases."""
import argparse
from cmath import exp as cexp
from hashlib import sha256
from itertools import product
from math import exp, isclose, log, log1p, sqrt
from pathlib import Path


def phase(energy, radiation, clock):
    hamiltonian = sqrt(energy**2 + radiation * exp(clock))
    difference = radiation * exp(clock) / (hamiltonian + energy)
    if energy == 0:
        return 2 * difference
    return 2 * (difference - energy * log1p(difference / (2 * energy)))


def replay():
    count = 0
    for mass, radiation, reference, clock, shear, charge in product(
        (0.4, 2.0), (0.6, 1.7), (0.5, 1.2), (-2.0, 0.5), (-0.8, 0.9), (0.0, 0.3, -1.2)
    ):
        volume = reference * exp(1.5 * clock)
        scalar = 1.5 * mass
        d = 3 * mass * radiation * reference**(2 / 3)
        momentum = mass * shear
        e = sqrt(momentum**2 + scalar * charge**2)
        h = sqrt(e**2 + d * exp(clock))
        y = sqrt(shear**2 + 1.5 * charge**2 / mass + 3 * radiation * volume**(2 / 3) / mass)
        assert isclose(h, mass * y)
        constraint = (momentum**2 - h**2) / (3 * mass * volume)
        constraint += radiation * volume**(-1 / 3) + charge**2/(2*volume)
        assert abs(constraint) < 1e-10
        assert isclose((1-momentum/h)/2, (1-shear/y)/2)
        assert 0 < h-momentum
        assert 0 <= h-e <= sqrt(d) * exp(clock/2)
        assert 0 < 3*mass*volume/(2*h) <= 3*mass*reference*exp(clock)/(2*sqrt(d))
        count += 6

    for energy, d, clock in product((0.0, 0.1, 1.2, 7.0), (0.4, 2.1), (-5, -1, 2)):
        phi = phase(energy, d, clock)
        step = 1e-4
        derivative = (phase(energy, d, clock+step) - phase(energy, d, clock-step))/(2*step)
        h = sqrt(energy**2 + d*exp(clock))
        target = d*exp(clock)/(h+energy)
        assert isclose(derivative, target, rel_tol=1e-7, abs_tol=1e-12)
        assert 0 <= phi <= 2*sqrt(d)*exp(clock/2)
        initial = 0.3
        past = -12
        exact = cexp(-1j*((past-initial)*energy + phase(energy, d, past)-phase(energy, d, initial)))
        comparator = cexp(-1j*(past-initial)*energy + 1j*phase(energy, d, initial))
        assert abs(exact-comparator) <= 2*sqrt(d)*exp(past/2)
        count += 3

    for momentum, charge, scalar, alpha, beta in product(
        (-1.2, 0.8), (0.2, 1.5), (0.7, 2.5), (-0.5, 0.3), (-0.4, 0.6)
    ):
        e = sqrt(momentum**2+scalar*charge**2)
        predicted = (alpha*momentum+beta*scalar*charge)/e
        for clock in (-1e4, -1e5):
            shifted = sqrt((momentum-alpha/clock)**2 + scalar*(charge-beta/clock)**2)
            actual = -(clock-0.3)*(shifted-e)
            assert abs(actual-predicted) < 4/abs(clock)
            count += 1
        assert (1-momentum/e)/2 > 0
        count += 1
    print(f"{count} numerical fixtures passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-material-areal-gauge":
            "638e560f4e3a5b277b7d948f143219550ec039e4392d9a697f05e0bfe954f8d7",
        "local-volume-clock":
            "f6fd79771a7ad6b1f3291e4249a064dbbed198ec2923ecab7fa6fdd21f3d6519",
        "radiation-stiff-horizon-instability":
            "de2c83913726b6e852223482017736eff16402621f970e24009b5512af0edda3",
    }
    for source,digest in sources.items():
        assert sha256((root/source/"README.md").read_bytes()).hexdigest() == digest
    print("Pinned sources verified:", len(sources))
    replay()
