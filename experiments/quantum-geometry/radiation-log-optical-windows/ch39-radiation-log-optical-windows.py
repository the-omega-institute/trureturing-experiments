#!/usr/bin/env python3
"""Check the high frequency optical-time pair coefficient with an exact ODE."""

import argparse
from hashlib import sha256
from math import sqrt
from pathlib import Path


def background(eta, deformation):
    """Return conformal Hubble rate and the conformal potential."""
    x = (eta - 2.5) / 1.5
    taper = 1 - x * x
    slope = -20 * x * taper**4 / 3
    curvature = (-5 * taper**4 + 40 * x * x * taper**3) * 8 / 9
    hubble = 1 / eta + deformation * slope
    potential = deformation * (curvature + 2 * slope / eta) + (deformation * slope)**2
    return hubble, potential


def pair_error(momentum, deformation):
    # The test metric is a(eta)=eta/2 * exp(deformation * taper**5)
    # on [1,4]. At eta=4 its massless mode has exact plane-wave data.
    # Propagate its normalized data and the potential integral in the
    # plane-wave frame. Center phases at eta=4.
    def derivative(eta, data):
        wave, velocity, _ = data
        _, potential = background(eta, deformation)
        return (momentum * (velocity + 1j * wave),
                (-momentum + potential / momentum) * wave + 1j * momentum * velocity,
                potential)

    cells = 8192
    step = -3 / cells
    data = (1 + 0j, -1j, 0.0)
    errors = []
    for index in range(cells):
        eta = 4 + index * step
        wave, velocity, phase = data
        if 1.5 <= eta <= 2.5:
            hubble, potential = background(eta, deformation)
            # Set q=1 at the sample point. The coefficients are linear in
            # the window and the comparison precedes integration in z.
            exact = ((momentum * velocity - hubble * wave)**2
                     + (momentum * wave)**2) / (2 * hubble)
            approx = 1j * momentum + (hubble**2 + potential) / (2 * hubble) - phase
            errors.append(abs(exact - approx)**2)
        k1 = derivative(eta, data)
        k2 = derivative(eta + step / 2,
                        tuple(value + step * rate / 2 for value, rate in zip(data, k1)))
        k3 = derivative(eta + step / 2,
                        tuple(value + step * rate / 2 for value, rate in zip(data, k2)))
        k4 = derivative(eta + step,
                        tuple(value + step * rate for value, rate in zip(data, k3)))
        data = tuple(value + step * (a + 2 * b + 2 * c + d) / 6
                     for value, a, b, c, d in zip(data, k1, k2, k3, k4))
    return sqrt(sum(errors) / len(errors))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-log-endpoint-window-variance":
            "02ba7ebc3fdb6494a1050853f7d9559fd72365612ee61ecd826a8aecff447c77",
        "radiation-log-profile-response":
            "1d1860cc5380c4be1a6a02d2c560673aae3d22a8f468a6986e9c82d9bd2a0749",
        "radiation-window-gap-rate":
            "e937f5375e6a6c453c801efd1a2b3d3081f1f132205326bc3be9689ba218e620",
        "radiation-window-joint-rate":
            "cc1100e75c64d66314d4064daa2858f45ac6d438fde3ebe5bc1152a4b8458375",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest

    assert pair_error(8, 0) < 1e-13
    for deformation in (.025, -.025, .0125, -.0125):
        values = []
        for momentum in (8, 16, 32):
            error = pair_error(momentum, deformation)
            scaled = momentum * error / abs(deformation)
            assert 0 < scaled < 12, (momentum, deformation, scaled)
            values.append(error)
            print(f"deformation {deformation:+.4f}, P={momentum:2d}, "
                  f"scaled amplitude error {scaled:.8f}")
        assert values[1] < .7 * values[0] and values[2] < .7 * values[1]
    print("Thirteen optical amplitude fixtures passed")


if __name__ == "__main__":
    main()
