#!/usr/bin/env python3
"""Replay the radiation mode variance coefficient by independent quadratures."""

import argparse
from cmath import exp
from hashlib import sha256
from math import isclose, pi, sqrt
from pathlib import Path


def simpson(values, step):
    return step * (values[0] + values[-1] + 4 * sum(values[1:-1:2])
                   + 2 * sum(values[2:-1:2])) / 3


def window(sigma):
    # Unit integral polynomial window on [1,2].
    x = sigma - 1
    y = 2 - sigma
    return 630 * x**4 * y**4, 2520 * x**3 * y**3 * (y - x)


def check_window():
    # The same polynomial vanishes to fourth order at its endpoints,
    # so the integrations here only use a finite differentiability case.
    space_cells = 512
    space_step = 1 / space_cells
    samples = []
    for index in range(space_cells + 1):
        sigma = 1 + index * space_step
        g, derivative = window(sigma)
        z = 4 * sigma**0.5
        profile = derivative / (8 * sigma**1.5) - 3 * g / (16 * sigma**2.5)
        dz = 2 / sigma**0.5
        samples.append((sigma, z, g, profile, dz))

    target = pi * simpson([profile**2 * dz for _, _, _, profile, dz in samples],
                          space_step)
    assert target > 0
    momentum_step = 0.125
    momenta = [index * momentum_step for index in range(2561)]
    direct = []
    for momentum in momenta:
        from_modes = simpson(
            [exp(-1j * momentum * z) * g *
             (1j * momentum / (2 * sigma**2.5) + 1 / (8 * sigma**3))
             for sigma, z, g, _, _ in samples],
            space_step,
        )
        if momentum in (0, 0.5, 2, 8, 16):
            transformed = simpson(
                [exp(-1j * momentum * z) * profile * dz
                 for _, z, _, profile, dz in samples],
                space_step,
            )
            assert abs(from_modes - transformed) < 2e-7
        direct.append(abs(from_modes)**2)
    observed = simpson(direct, momentum_step)
    assert isclose(observed, target, rel_tol=3e-6), (observed, target)
    print(f"Five amplitude fixtures and the variance integral passed ({observed:.10f})")



def check_ordered_covariance():
    cells = 64
    step = 1 / cells
    samples = []
    for offset in (0, 1.25):
        values = []
        for index in range(cells + 1):
            sigma = 1 + offset + index * step
            g, derivative = window(sigma - offset)
            z = 4 * sqrt(sigma)
            profile = derivative / (8 * sigma**1.5) - 3 * g / (16 * sigma**2.5)
            q = g / (4 * sigma**2)
            values.append((z, profile, q, 2 / sqrt(sigma)))
        samples.append(values)

    direct, integrated = [], []
    for z, first, q_first, dz in samples[0]:
        direct_row, integrated_row = [], []
        for w, second, q_second, dw in samples[1]:
            gap = w - z
            assert 0 < gap**2 < z * w
            direct_row.append(first * second * dw / gap)
            integrated_row.append(2 * q_first * q_second * dw *
                                  (1 / (z * w * gap) - 1 / gap**3))
        direct.append(dz * simpson(direct_row, step))
        integrated.append(dz * simpson(integrated_row, step))
    imaginary = simpson(direct, step) / pi**2
    assert imaginary < 0
    assert isclose(imaginary, simpson(integrated, step) / pi**2, rel_tol=1e-4)
    print(f"Ordered covariance fixture passed ({imaginary:.10f})")

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-log-endpoint-noise-nonclosure": "511c47749f9f69464445a6bc96704ae2945c7712d9611e763d00c07161982a31",
        "radiation-charged-time-smeared-variance": "af1fbefe3ef5ac5f94eaaaffd4f89f74f932032f9e2137f1134691ed008fe25e",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest
    check_window()
    check_ordered_covariance()


if __name__ == "__main__":
    main()
