"""Replay the signs and scale separation of the outward capture estimate."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path


SOURCES = {
    "cubic": (
        "radiation-four-standing-cubic-scale",
        "9fa93e89570c1e217894659e5c70834c2febc60d97468981fe85aded55aedd19",
    ),
    "spectral": (
        "radiation-four-standing-spectral-capture",
        "6b32e4a5cfd65ee9426f8ff8eda83d7329b1f48f16e0edbeb7176b96cf317211",
    ),
    "completeness": (
        "radiation-four-standing-outer-completeness",
        "e9fcaff127b7efabe41cc79badbb903437abb1f55f316843d0c1ac3030e09ecd",
    ),
}


def check_material_derivatives():
    checked = 0
    for root, speed, drift in product(
        (F(3), F(5), F(7)), (F(2, 3), F(4, 3)), (F(0), F(1, 50))
    ):
        x = root**2
        x_power = root**3
        x_dot = speed * root**5
        negative_energy = -x_power / 40
        positive_energy = x**3 / 30
        assert (drift / x_power - F(3, 2) * negative_energy * x_dot / (x * x_power)) > 0
        assert drift / x**3 - 3 * positive_energy * x_dot / x**4 < 0
        assert -F(3, 2) * x_dot / (x * x_power) + speed < 0
        checked += 1
    return checked


def check_spectral_gaps():
    checked = 0
    for k, root, momentum, energy in product(
        (F(1, 2), F(3, 4), F(1)), (F(3), F(5)),
        (F(-3, 2), F(-1)), (F(-1, 5), F(4, 9))
    ):
        r = F(1, 64)
        x = root**2
        p = momentum * root
        h_scaled = energy * root**3
        energy_above_origin = -r * k**3 * h_scaled + r * k**2 * x * p
        lower_gap = r * k**2 * (1 - k / 5) * root**3
        assert energy_above_origin <= -lower_gap < 0
        checked += 1
    return checked


def check_exponents():
    checked = 0
    for beta in (F(7, 40), F(1, 5), F(21, 100)):
        d = F(3, 2) * beta
        mu = min(1 - d, F(2, 3) - beta)
        errors = {
            "action cutoff": F(1, 3) - d,
            "Weyl positivity": mu - d,
            "third Moyal row": 1 - F(9, 2) * beta,
            "spectral perturbation": d,
            "spectral capture": 2 * d - F(1, 2),
        }
        assert all(exponent > 0 for exponent in errors.values())
        assert 1 - d < F(5, 6)
        if beta == F(1, 5):
            assert min(errors.values()) == F(1, 30)
        checked += len(errors)
    return checked


def main():
    parser = ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    for name, (directory, _) in SOURCES.items():
        parser.add_argument(f"--{name}", type=Path, default=siblings / directory / "README.md")
    args = parser.parse_args()
    for name, (_, digest) in SOURCES.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == digest, name

    print(f"PASS {check_material_derivatives()} material derivative sign checks")
    print(f"PASS {check_spectral_gaps()} exact moving spectral gaps")
    print(f"PASS {check_exponents()} simultaneous error exponents")


if __name__ == "__main__":
    main()
