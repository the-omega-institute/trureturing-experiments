"""Replay rational flight-time, stable transport and width identities."""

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
    "zero": (
        "radiation-four-standing-cubic-zero-line",
        "f628f2a2e91cb3dda52af8cfa60996d8b17a2a9669f0e08f43254d3087abdd8d",
    ),
    "outward": (
        "radiation-four-standing-quantum-outward-capture",
        "ccb21a6ac06a4461fcbcb2d7dbc68882961c186bf2e1590350855282be79ee4a",
    ),
    "normal": (
        "radiation-four-standing-cubic-normal-form",
        "1748519be96441f105700fcaf50873fddb8aba37630ebf5ca7b7dd7e3081f22f",
    ),
}


def check_flight_time():
    count = 0
    for root, scaled_time, momentum, action in product(
        (F(2), F(3)), (F(1, 2), F(2, 3)),
        (F(-3), F(-5)), (F(0), F(2, 5)),
    ):
        x = root**2
        a, c = F(5, 7), F(3, 4)
        energy = c * x**3 - a * x**2 * momentum**2 - action * x**2
        # Set the time multiplier to scaled_time³, so all rescaled coordinates are exact.
        scaled_x = scaled_time**2 * x
        scaled_p = scaled_time * momentum
        scaled_action = scaled_time**2 * action
        scaled_energy = c * scaled_x**3 - a * scaled_x**2 * scaled_p**2 - scaled_action * scaled_x**2
        assert scaled_energy == scaled_time**6 * energy
        energy_p = -2 * a * x**2 * momentum
        assert energy_p > 0
        time_x_at_fixed_energy = 1 / (2 * a * x**2 * momentum)
        assert time_x_at_fixed_energy * energy_p == -1
        # T_X at fixed E and j scales as u^(-5/3), implying T scales as u^-1.
        scaled_energy_p = -2 * a * scaled_x**2 * scaled_p
        assert scaled_energy_p == scaled_time**5 * energy_p
        count += 1
    for a, x in product((F(2, 7), F(5, 3)), (F(1, 4), F(7, 11))):
        critical_c = 1 / (9 * a * x**3)
        critical_p = -1 / (3 * a * x)
        assert critical_c * x**3 - a * (x * critical_p)**2 == 0
        assert 9 * a * critical_c * x**3 == 1
        count += 1
    return count


def check_stable_resolvent():
    count = 0
    for order, energy_power, action_powers in product(
        range(1, 4), range(5), product(range(4), repeat=3)
    ):
        contraction_rate = 2 * energy_power + F(2, 3) * sum(action_powers)
        time_weight = 1 + F(order, 3)
        integral_coefficient = 1 / (time_weight + contraction_rate)
        assert (-contraction_rate - time_weight) * integral_coefficient == -1
        count += 1
    return count


def check_strip_area():
    quantum_power = F(1)
    energy_power = F(1, 3)
    for time_power, shrinking in ((F(2, 3), False), (F(7, 10), True), (F(1, 2), False)):
        operator_power = (time_power + energy_power - quantum_power) / 2
        assert (operator_power > 0) == shrinking
    return 3


def main():
    parser = ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    for name, (directory, _) in SOURCES.items():
        parser.add_argument(f"--{name}", type=Path, default=siblings / directory / "README.md")
    args = parser.parse_args()
    for name, (_, digest) in SOURCES.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == digest, name

    print(f"PASS {check_flight_time()} flight-time and scaling identities")
    print(f"PASS {check_stable_resolvent()} finite stable homological coefficients")
    print(f"PASS {check_strip_area()} quantum strip exponents")


if __name__ == "__main__":
    main()
