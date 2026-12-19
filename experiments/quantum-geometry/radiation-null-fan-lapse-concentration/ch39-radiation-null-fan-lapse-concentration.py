"""Replay the two fan scales and the integrated lapse surplus."""

import argparse
from hashlib import sha256
from math import exp, sqrt
from pathlib import Path


C = 1 / sqrt(3)
P = 1 / C
KAPPA = (1 - C) / (1 + C)
SOURCES = {
    "radiation-four-standing-energy-asymptotic":
        "79fee4637ebf61e508db03f109a368ea939552a2b2d19f857bd0a4ebf20bd293",
    "radiation-planar-volume-clock-fan":
        "5b979efcf94cbab7c909c2a6cf49ea656ed394641995f9b2fb3ab5585729368f",
}


def check_sources():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().sources
    for name, digest in SOURCES.items():
        path = root / name / "README.md"
        actual = sha256(path.read_bytes()).hexdigest()
        assert actual == digest, f"{path} has SHA-256 {actual}, expected {digest}"


def right_fan(xi, u, sigma):
    r = 1.0 if xi <= C else sqrt((1 - xi) / (KAPPA * (1 + xi)))
    v = (1 - r**2) / (1 + r**2)
    gamma = (1 + r**2) / (2 * r)
    normalized_n = sigma / r**P
    rest_fraction_sq = normalized_n**2
    b = sqrt(1 - rest_fraction_sq)
    one_minus_b = rest_fraction_sq / (1 + b)
    denominator = 2 * r**2 / (1 + r**2) + v * one_minus_b
    slope = (one_minus_b - 2 * r**2 / (1 + r**2)) / denominator
    zeta = (xi - v) * normalized_n * gamma
    return slope, zeta


def replay_leaf(u, radius, samples):
    """Integrate the two halves against the tent test at center time one."""
    v0 = (1 - u**2) / (1 + u**2)
    delta = 4 * u**2 / (1 + u**2)**2
    sigma = 2 * u**(P + 1) / (1 + u**2)
    edge = 1 - 2 * KAPPA * u**2 / (1 + KAPPA * u**2)
    zeta_edge = C * delta / (1 + C * v0)
    assert abs(right_fan(edge, u, sigma)[1] - zeta_edge) < 2e-15
    assert abs(right_fan(C, u, sigma)[1] - C * sigma) < 2e-15

    # On the fan, g_s * (dx/dxi) = A**2 when center time is one.
    exponent, interior_mass = 0.0, 0.0
    for start, end in ((0, C), (C, edge)):
        step = (end - start) / samples
        for n in range(samples):
            xi = start + (n + 0.5) * step
            slope, zeta = right_fan(xi, u, sigma)
            increment = step * slope / (1 - xi * slope)
            a = exp(exponent + increment / 2)
            z_label = a * zeta
            interior_mass += step * a**2 * max(1 - z_label / radius, 0)
            exponent += increment
    plateau = exp(exponent)
    edge_label = plateau * zeta_edge
    assert edge_label < radius
    exterior_mass = plateau * (radius - edge_label)**2 / (2 * radius)
    return plateau, 2 * (interior_mass + exterior_mass)


def main():
    check_sources()
    for radius in (0.4, 1.0, 2.5):
        errors = []
        for u in (1 / 4, 1 / 16, 1 / 64, 1 / 256):
            plateau, integral = replay_leaf(u, radius, 4096)
            expected = 1 + radius / 2
            errors.append(abs(integral - expected))
            print(f"radius={radius:g}, u={u:.6f}, plateau={plateau:.9f}, lapse integral={integral:.9f}")
        assert abs(plateau - 0.5) < 0.001
        assert all(next_error < error for error, next_error in zip(errors, errors[1:]))
        assert errors[-1] < 0.001
    print("Two source digests and three numerical convergence tests passed.")


if __name__ == "__main__":
    main()
