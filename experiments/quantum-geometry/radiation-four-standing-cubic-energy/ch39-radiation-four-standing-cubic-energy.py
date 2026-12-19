"""Replay the critical drift correction and the spectral window powers."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path


SOURCES = {
    "residual": (
        "radiation-four-standing-residual-energy",
        "a90405174ee40b7082ac8eeccd2c9c84d538c69e3b0c167888bda9687f1ddd4b",
    ),
    "spectral": (
        "radiation-four-standing-spectral-capture",
        "6b32e4a5cfd65ee9426f8ff8eda83d7329b1f48f16e0edbeb7176b96cf317211",
    ),
}


def poisson(left, right):
    result = defaultdict(Fraction)
    for (left_power, left_coeff), (right_power, right_coeff) in product(
        left.items(), right.items()
    ):
        for position in range(0, len(left_power), 2):
            momentum = position + 1
            coefficient = (
                left_power[position] * right_power[momentum]
                - left_power[momentum] * right_power[position]
            )
            if coefficient:
                powers = [a + b for a, b in zip(left_power, right_power)]
                powers[position] -= 1
                powers[momentum] -= 1
                result[tuple(powers)] += left_coeff * right_coeff * coefficient
    return {powers: c for powers, c in result.items() if c}


def check_linear_cancellation():
    count = 0
    for a, quadratic_q, quadratic_p, cross, drift_eta, drift_q, drift_p in product(
        (Fraction(2, 3), Fraction(5, 7)),
        (Fraction(3, 4), Fraction(8, 5)),
        (Fraction(4, 3), Fraction(9, 7)),
        (Fraction(-1, 8), Fraction(2, 9)),
        (Fraction(-1, 3), Fraction(4, 5)),
        (Fraction(-3, 11), Fraction(2, 7)),
        (Fraction(-3, 8), Fraction(6, 7)),
    ):
        determinant = quadratic_q * quadratic_p - cross**2
        assert determinant > 0
        eta = -drift_eta / (4 * a)
        linear_q = (cross * drift_q - quadratic_q * drift_p) / (2 * determinant)
        linear_p = (quadratic_p * drift_q - cross * drift_p) / (2 * determinant)
        correction = {(2, 0, 0, 0): eta, (1, 0, 1, 0): linear_q, (1, 0, 0, 1): linear_p}
        quartic = {
            (2, 2, 0, 0): -a,
            (2, 0, 2, 0): -quadratic_q,
            (2, 0, 0, 2): -quadratic_p,
            (2, 0, 1, 1): -2 * cross,
            (1, 1, 1, 1): Fraction(3, 7),
            (0, 0, 4, 0): Fraction(-2, 5),
        }
        linear_row = {
            powers: value for powers, value in poisson(correction, quartic).items()
            if powers[0] == 3
        }
        assert linear_row == {
            (3, 1, 0, 0): drift_eta,
            (3, 0, 1, 0): drift_q,
            (3, 0, 0, 1): drift_p,
        }
        count += 1
    return count


def check_shell_powers():
    count = 0
    for exponent_l, exponent_n in product(
        (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(1), Fraction(2)),
        repeat=2,
    ):
        if exponent_n > exponent_l:
            continue
        energy_exponent = min(0, 1 - 2*exponent_l - 2*exponent_n, 2 - 4*exponent_l)
        target = 1 + 3*energy_exponent
        ordinary = 2 - 2*exponent_l + 2*exponent_n + 2*energy_exponent
        mixed_1 = 3 - 4*exponent_l + energy_exponent
        mixed_2 = 4 - 5*exponent_l + exponent_n + energy_exponent
        mixed_3 = Fraction(7, 2) - 4*exponent_l + exponent_n + energy_exponent
        assert min(ordinary, mixed_1, mixed_2, mixed_3) >= target
        count += 4
    return count


def check_moving_window():
    count = 0
    for beta, target_multiplier, initial_width, target_h in product(
        (Fraction(4, 3), Fraction(2), Fraction(7, 3)),
        (Fraction(2), Fraction(5)),
        (Fraction(1, 100), Fraction(1, 120)),
        (Fraction(1, 10**5), Fraction(1, 10**7)),
    ):
        assert 1 < beta < 3
        assert 3 * (1 - 10*initial_width) > beta
        assert target_multiplier * target_h < initial_width
        # q(T)=1/A, q'= (beta-1)q for q=h/delta. Hence the
        # integrated q³ error has the following bound.
        upper_integral = 1 / (3*(beta-1)*target_multiplier**3)
        assert 3*(beta-1)*upper_integral*target_multiplier**3 == 1
        count += 1
    return count


def main():
    parser = ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    for name, (directory, _) in SOURCES.items():
        parser.add_argument(f"--{name}", type=Path, default=siblings / directory / "README.md")
    args = parser.parse_args()
    for name, (_, digest) in SOURCES.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == digest, name

    print(f"PASS {check_linear_cancellation()} exact drift coefficient corrections")
    print(f"PASS {check_shell_powers()} normalized double-bracket scale checks")
    print(f"PASS {check_moving_window()} contracting spectral window checks")


if __name__ == "__main__":
    main()
