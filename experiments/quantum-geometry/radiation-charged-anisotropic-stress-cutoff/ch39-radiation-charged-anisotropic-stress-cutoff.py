#!/usr/bin/env python3
"""Verify the anisotropic direction law and vacuum energy moments."""

import argparse
from hashlib import sha256
from math import ceil, isclose, pi, sqrt
from pathlib import Path


def lattice_moments(cutoff, longitudinal, transverse):
    spans = (cutoff**longitudinal, cutoff**transverse, cutoff**transverse)
    bounds = tuple(ceil(span) for span in spans)
    count = 0
    below = [0, 0, 0]
    thresholds = (0.25, 0.5, 0.75)
    for first in range(-bounds[0], bounds[0]+1):
        x_squared = (first/spans[0])**2
        for second in range(-bounds[1], bounds[1]+1):
            y_squared = (second/spans[1])**2
            for third in range(-bounds[2], bounds[2]+1):
                transverse_squared = y_squared + (third/spans[2])**2
                if not 0 < x_squared + transverse_squared <= 1:
                    continue
                count += 1
                for index, alpha in enumerate(thresholds):
                    if first == 0:
                        below[index] += 1
                    elif transverse_squared > 0:
                        # At fixed x, use u=(x²/alpha)^(1/(2*longitudinal)).
                        # A larger transverse square increases u and lowers alpha.
                        boundary = (1-alpha)*(x_squared/alpha)**(transverse/longitudinal)
                        below[index] += transverse_squared >= boundary
    return count/cutoff**2, [entry/count for entry in below]


def squared_on_vacuum(amplitude):
    # Apply (a amplitude + a† amplitude*)² to |0>, retaining |0> and |2>.
    return abs(amplitude)**2, sqrt(2)*amplitude.conjugate()**2


def check_vacuum_moments():
    for position, velocity, frequency in (
        (0.5, -1j, 2.0), (0.7+0.2j, 0.4-0.6j, 0.5), (1.0, 0.5-0.5j, 1.4)
    ):
        current = -2*(position.conjugate()*velocity).imag
        position /= sqrt(current)
        velocity /= sqrt(current)
        mean = abs(velocity)**2 + frequency**2*abs(position)**2
        vacuum_component, pair_component = [
            first+frequency**2*second for first, second in
            zip(squared_on_vacuum(velocity), squared_on_vacuum(position))
        ]
        assert isclose(vacuum_component, mean, rel_tol=1e-13)
        assert isclose(abs(pair_component)**2, 2*(mean**2-frequency**2), abs_tol=1e-13)
    print("Three vacuum mean and variance fixtures passed")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-charged-directional-ultraviolet":
            "f0972e07e46a9de74cd409c2e8529ec8ef6e78f3a6203a45f099b73897c0f50e",
        "radiation-charged-longitudinal-ultraviolet":
            "352555c807bc56e92365588cb6124578293de1168d7380199abbf5adb79dba3b",
    }
    for slug, digest in sources.items():
        assert sha256((root/slug/"README.md").read_bytes()).hexdigest() == digest
    for delta, cutoff in ((0.2, 480), (0.29, 320)):
        longitudinal = 2*delta
        transverse = 1-delta
        volume, direction = lattice_moments(cutoff, longitudinal, transverse)
        assert isclose(volume, 4*pi/3, rel_tol=0.015), volume
        for alpha, measured in zip((0.25, 0.5, 0.75), direction):
            target = sqrt(alpha)*(3*transverse+(longitudinal-transverse)*alpha)/2
            assert isclose(measured, target, abs_tol=0.011), (alpha, measured, target)
        print(f"delta={delta}: volume={volume:.5f}, direction fractions={direction}")
    check_vacuum_moments()
    print("Two source digests verified")


if __name__ == "__main__":
    main()
