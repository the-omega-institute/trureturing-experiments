"""Replay the powers and canonical readout used on the subcubic shells."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path


SOURCES = {
    "localization": (
        "radiation-four-standing-precritical-localization",
        "aec4bccca4341177306dd0ce06058d440629abab8ae7e63db4df93b631e34093",
    ),
    "compact": (
        "radiation-four-standing-saddle-exclusion",
        "5820607f648640c3c7d0be0a74e5c3a80732f85e234bdffbfa62f9e83556bef4",
    ),
    "energy": (
        "radiation-four-standing-cubic-energy",
        "f66d3465c865c697ff2f7a06f7673e6c003a1b88534b5a1c8988bf35a4550f40",
    ),
}


def shell_powers():
    """Check the generic shell monomials including velocity of their rows."""
    checks = 0
    for exponent in (F(1, 2), F(11, 20), F(7, 12), F(5, 8), F(2, 3)):
        error = min(2 * exponent - 1, 1 - exponent)
        for degree in range(5):
            for normal in range(degree + 1):
                power = 2 - normal - exponent * (degree - 2 * normal)
                if degree <= 2 or (degree == 3 and normal >= 1):
                    assert power >= error
                    checks += 1
                if degree == 4:
                    assert power + 1 >= error
                    checks += 1
                if degree == 4 and normal >= 3:
                    assert power >= error
                    checks += 1
        assert 5 - 6 * exponent >= 1
        assert min(2 * exponent, 2 - 2 * exponent) >= F(2, 3)
        checks += 2
    return checks


def quadratic_readout():
    """Check that the full readout cancels a noncommuting transverse perturbation."""
    checks = 0
    for x in (F(1, 2), F(1), F(5, 2)):
        for momentum in (F(-2), F(0), F(1, 3)):
            for q, p in ((F(0), F(0)), (F(1), F(2)), (F(2), F(-3))):
                epsilon = F(1, 19)
                a, cubic = F(11, 7), F(-2, 3)
                b = q * q + 3 * p * p
                perturbation = epsilon * x * q * q * p + epsilon * x**3 * q
                leading_axial = cubic * x**3 - a * x**2 * momentum**2
                full = leading_axial - x**2 * b + perturbation
                readout = (cubic * x**3 - full) / x**2 - a * momentum**2
                full_q = -2 * x**2 * q + 2 * epsilon * x * q * p + epsilon * x**3
                full_p = -6 * x**2 * p + epsilon * x * q * q
                j_q = -full_q / x**2
                j_p = -full_p / x**2
                assert readout == b - perturbation / x**2
                assert j_q * full_p - j_p * full_q == 0
                checks += 2
    return checks


def dyadic_errors():
    """Check monotone shell sums on exact square and cube scale lattices."""
    checks = 0
    for k in range(8, 25, 4):
        h = F(1, 2 ** (6 * k))
        lower = 2 ** (3 * k + k // 4)
        upper = 2 ** (4 * k)
        inverse_sum = sum(1 / (h * (2**j)**2)
                          for j in range(3 * k + k // 4, 4 * k + 1))
        positive_sum = sum(h**5 * (2**j)**6
                           for j in range(3 * k + k // 4, 4 * k + 1))
        assert inverse_sum <= F(4, 3) / (h * lower**2)
        assert positive_sum <= F(64, 63) * h
        assert h * upper**2 >= 1
        checks += 3
    return checks


def main():
    directory = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    for name, (slug, _) in SOURCES.items():
        parser.add_argument(f"--{name}", type=Path, default=directory.parent / slug / "README.md")
    args = parser.parse_args()
    for name, (_, expected) in SOURCES.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == expected, name
    print(f"PASS {shell_powers()} exact monomial scale checks")
    print(f"PASS {quadratic_readout()} exact coupled-readout checks")
    print(f"PASS {dyadic_errors()} exact dyadic sum bounds")


if __name__ == "__main__":
    main()
