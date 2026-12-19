#!/usr/bin/env python3
"""Check angular transition data for the limiting oscillator."""

import argparse
from hashlib import sha256
from math import exp, isclose, log, pi, sqrt
from pathlib import Path


def frequency(alpha, l, r, s):
    longitudinal = alpha * exp(2 * l * s)
    transverse = (1 - alpha) * exp(2 * r * s)
    square = longitudinal + transverse
    return square, (l * longitudinal + r * transverse) / square


def slope_squared(alpha, l, r, end):
    start = log(end) / (l if alpha == 1 else r)
    square, rate = frequency(alpha, l, r, start)
    omega = sqrt(square)
    value = 1 / sqrt(2 * omega)
    derivative = value * (-1j * omega - rate / 2)
    s = start

    def acceleration(point, amplitude):
        return -frequency(alpha, l, r, point)[0] * amplitude

    while s > -40:
        step = -min(s + 40, .015 / max(1, sqrt(frequency(alpha, l, r, s)[0])))
        k1 = acceleration(s, value)
        v2 = derivative + step * k1 / 2
        k2 = acceleration(s + step / 2, value + step * derivative / 2)
        v3 = derivative + step * k2 / 2
        k3 = acceleration(s + step / 2, value + step * v2 / 2)
        v4 = derivative + step * k3
        k4 = acceleration(s + step, value + step * v3)
        value += step * (derivative + 2 * v2 + 2 * v3 + v4) / 6
        derivative += step * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        s += step
    current = -2 * (value.conjugate() * derivative).imag
    assert isclose(current, 1, rel_tol=3e-6)
    return abs(derivative)**2


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-stiff-horizon-instability":
            "de2c83913726b6e852223482017736eff16402621f970e24009b5512af0edda3",
        "radiation-charged-endpoint-test-field":
            "4cd5e1d4e7b17337e611de889aefba74697e870ebfeb58703b321578f8397876",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest

    l, r = .4, .8
    previous = 1.0
    for alpha in (0.0, .2, .5, .8, 1.0):
        exact = l / pi if alpha == 1 else r * (1 + exp(-pi*alpha/(r*sqrt(1-alpha)))) / (2*pi)
        measured = slope_squared(alpha, l, r, 120)
        assert isclose(measured, exact, rel_tol=5e-4), (alpha, measured, exact)
        assert measured < previous
        previous = measured
        print(f"alpha={alpha:.1f} numeric={measured:.9f} closed={exact:.9f}")

    for delta in (.1, .29):
        for alpha in (0.0, 1.0):
            beta = 2 * delta if alpha else 1 - delta
            measured = slope_squared(alpha, 2 * delta, 1 - delta, 120)
            assert isclose(measured, beta/pi, rel_tol=5e-4)
    print("Two pinned sources and nine transition fixtures passed")


if __name__ == "__main__":
    main()
