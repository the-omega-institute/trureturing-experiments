#!/usr/bin/env python3
"""Replay the diagonal curvature identities and the marginal mode coefficient."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from math import isclose, pi, sqrt
from pathlib import Path


def energy_polynomial(total, square_sum):
    return total**2 * (total**2 - 12 * total + 18) + (6 - 4 * total) * square_sum - 9 * square_sum**2


def curvature_coefficients(powers):
    total = sum(powers)
    square_sum = sum(power**2 for power in powers)
    temporal_ricci = total - square_sum
    spatial_rate = total - 1
    scalar = square_sum + total**2 - 2 * total
    ricci_squared = temporal_ricci**2 + spatial_rate**2 * square_sum
    lapse_ricci = total * temporal_ricci - spatial_rate * square_sum
    curvature_energy = -3 * scalar**2 / 2 + 2 * total * scalar * (total - 3)
    ricci_energy = -3 * ricci_squared / 2 - lapse_ricci * (total - 3)
    pressures = []
    for power in powers:
        curvature_pressure = -scalar**2 / 2 + 2 * scalar * (total - 3) * (2 + power)
        ricci_pressure = -ricci_squared / 2 + (total - 3) * (
            2 * (square_sum - 1) * power + temporal_ricci * (total - 2) + spatial_rate * square_sum
        )
        pressures.append(curvature_pressure / 120 + ricci_pressure / 60)

    energy = curvature_energy / 120 + ricci_energy / 60
    return energy, pressures


def check_geometric_tensors():
    triples = (
        (Q(1, 20), Q(1, 10), Q(1, 5)),
        (Q(3, 5), Q(1, 5), Q(1, 5)),
        (Q(9, 10), Q(3, 10), Q(1, 5)),
        (Q(1, 2), Q(1, 2), Q(1, 2)),
        (Q(3, 4), Q(4, 5), Q(1, 10)),
        (Q(2, 3), Q(2, 3), Q(2, 3)),
        (Q(9, 10), Q(3, 5), Q(1, 2)),
        (Q(9, 10), Q(4, 5), Q(3, 4)),
    )
    for powers in triples:
        total = sum(powers)
        square_sum = sum(power**2 for power in powers)
        energy, pressures = curvature_coefficients(powers)
        scalar = square_sum + total**2 - 2 * total
        assert 240 * energy == energy_polynomial(total, square_sum)
        assert sum(pressures) - energy == scalar * (total - 3) / 6
        assert sum(power * pressure for power, pressure in zip(powers, pressures)) == (4 - total) * energy
        prefactor = (total - 3) * (3 * square_sum + total**2 - 2 * total - 2) / 60
        assert pressures[0] - pressures[-1] == prefactor * (powers[0] - powers[-1])

    # Each boundary identity is polynomial of degree at most four in the sum.
    for total in (Q(1, 4), Q(1, 2), Q(1), Q(3, 2), Q(2)):
        shift = total - 1
        assert energy_polynomial(total, total**2 / 3) == 20 * total**2 * (1 - 2 * total / 3)
        assert energy_polynomial(total, total**2) == -8 * total**2 * shift * (total + 3)
        assert energy_polynomial(total, 1 + shift**2) == -4 * shift**2 * (7 + 3 * shift + 2 * shift**2)
        assert energy_polynomial(total, 2 * total - total**2) == 4 * total * shift**2 * (3 - 2 * total)
    print("Eight curvature tensors and four polynomial identities verified")


def check_marginal_mode():
    for eta in (0.05, 0.025, 0.0125):
        # Evaluate a complex mode after dropping its common phase. The
        # conformal-time derivative includes the derivative of that phase.
        v = (1 - 1j / eta) / sqrt(2)
        v_eta = (1j / eta**2) / sqrt(2) - 1j * v
        scale = eta**2 / 9
        scale_eta = 2 * eta / 9
        field = v / scale
        field_eta = (v_eta - field * scale_eta) / scale
        current = -2 * scale**2 * (field.conjugate() * field_eta).imag
        assert isclose(current, 1, rel_tol=1e-7)
        t = (eta / 3)**3
        momentum = t**2 * field_eta / scale
        assert isclose(abs(momentum)**2, 1 / 18, rel_tol=0.002)
    energy, pressures = curvature_coefficients((Q(2, 3),) * 3)
    assert pressures[0] == pressures[1] == pressures[2]
    assert energy / 8 + Q(1, 216) == -Q(1, 108)
    print(f"Three marginal modes verified. Log coefficient in units of hbar: {-1/(108*pi**2):.8g}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-charged-hadamard-mean-scaling": "cffcbad1da3e64d2225436c55a43c15ccafae233e7cdaed471d2e74712fa0518",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest
    check_geometric_tensors()
    check_marginal_mode()


if __name__ == "__main__":
    main()
