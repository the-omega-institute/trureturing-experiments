#!/usr/bin/env python3
"""Replay the restricted kernel and near-saturation coefficients."""

import argparse
from hashlib import sha256
from math import cosh, isclose, log, pi
from pathlib import Path


def carleman_box_quotient(length):
    # The log-coordinate indicator on [0,length] has normalized
    # autocorrelation max(1-|s|/length,0), integrated against k(s).
    cells = 4096
    step = length / cells
    interior = 0.0
    for index in range(1, cells):
        distance = index * step
        value = (1 - distance / length) / cosh(distance / 2)
        interior += (4 if index % 2 else 2) * value
    return step * (1 + interior) / (3 * pi)


def check_schmidt_integral():
    gap, first, second = 0.4, 0.9, 1.1
    exact = log((gap + first) * (gap + second) / (gap * (gap + first + second)))
    cells = 256
    dx, dy = first / cells, second / cells
    numerical = dx * dy * sum(
        (gap + (row + 0.5) * dx + (column + 0.5) * dy)**-2
        for row in range(cells)
        for column in range(cells)
    )
    assert isclose(numerical, exact, rel_tol=2e-5), (numerical, exact)
    print("Restricted kernel integral verified")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-log-endpoint-window-variance": "02ba7ebc3fdb6494a1050853f7d9559fd72365612ee61ecd826a8aecff447c77",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest

    quotients = [carleman_box_quotient(length) for length in (8, 16, 32, 64, 128)]
    assert all(0 < lower < upper < 1 for lower, upper in zip(quotients, quotients[1:]))
    assert 0.98 < quotients[-1] < 1
    assert isclose(128 * (1 - quotients[-1]), 64 * (1 - quotients[-2]), rel_tol=1e-8)
    print("Five Carleman plateau fixtures verified:", [round(value, 8) for value in quotients])
    check_schmidt_integral()


if __name__ == "__main__":
    main()
