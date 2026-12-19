"""Check source pins, outward cutoff signs and supercubic scale errors."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path


SOURCES = {
    "classical": (
        "radiation-four-standing-classical-capture",
        "29298b49974937821c76396c09d4ddab616bf3fd28784641786acad7c33d877f",
    ),
    "spectral": (
        "radiation-four-standing-spectral-capture",
        "6b32e4a5cfd65ee9426f8ff8eda83d7329b1f48f16e0edbeb7176b96cf317211",
    ),
    "outward": (
        "radiation-four-standing-quantum-outward-capture",
        "ccb21a6ac06a4461fcbcb2d7dbc68882961c186bf2e1590350855282be79ee4a",
    ),
    "energy": (
        "radiation-four-standing-cubic-energy",
        "f66d3465c865c697ff2f7a06f7673e6c003a1b88534b5a1c8988bf35a4550f40",
    ),
}


def check_cutoffs():
    checks = 0
    for root, speed, drift, time_ratio, signed_slope in product(
        (Fraction(5), Fraction(7)),
        (Fraction(2, 3), Fraction(5, 7)),
        (Fraction(0), Fraction(1, 5)),
        (Fraction(1, 2), Fraction(3, 4), Fraction(1)),
        (Fraction(-1), Fraction(-3, 2)),
    ):
        x = root**2
        radius_power = root**3
        reference_gap = Fraction(1, 40)
        low_energy = -x * root / (5 * reference_gap)
        low_gate = reference_gap * low_energy / radius_power
        drift_low_gate = reference_gap**2 * drift / radius_power
        drift_low_gate -= Fraction(3, 2) * reference_gap * radius_power * speed * low_gate
        assert drift_low_gate > 0

        normalized_gap = x**3 / 20
        normalized_gate = normalized_gap / x**3
        drift_high_gate = reference_gap * drift / x**3
        drift_high_gate -= 3 * reference_gap * radius_power * speed * normalized_gate
        assert drift_high_gate < 0
        assert speed - Fraction(3, 2) * speed < 0

        h = time_ratio * reference_gap
        adapted_delta = -h**3 * low_energy + h**2 * radius_power * signed_slope
        assert adapted_delta <= -Fraction(4, 5) * h**2 * radius_power
        checks += 1
    return checks


def check_errors():
    checks = 0
    for alpha in (Fraction(21, 25), Fraction(17, 20), Fraction(6, 7) - Fraction(1, 200)):
        auxiliary_parameter = 2*(1-alpha)
        spectral_gap = 2-Fraction(3, 2)*alpha
        annular_flux = 1-Fraction(3, 2)*alpha
        gaussian = annular_flux+auxiliary_parameter
        moyal = 4-4*alpha
        capture = annular_flux+Fraction(5, 2)-3*spectral_gap
        assert 0 < spectral_gap < 1
        assert gaussian == 3-Fraction(7, 2)*alpha > 0
        assert moyal > 0
        assert capture == -Fraction(5, 2)+3*alpha > 0
        assert 1-alpha < Fraction(1, 3)
        if alpha == Fraction(17, 20):
            assert min(gaussian, moyal, capture, auxiliary_parameter) == Fraction(1, 40)
        checks += 5
    return checks



def check_larger_shells():
    checks = 0
    for gap, normalized_energy, signed_momentum in product(
        (Fraction(1, 7), Fraction(1, 3)),
        (Fraction(-2), Fraction(-1, 9), Fraction(0), Fraction(3, 5)),
        (Fraction(-1), Fraction(-2)),
    ):
        assert signed_momentum <= -gap
        below = normalized_energy <= -gap / 3
        above = normalized_energy >= -gap / 3
        assert below or above
        if below:
            assert -normalized_energy >= gap / 4
        if above:
            assert -normalized_energy + signed_momentum <= -gap / 2
        checks += 1
    for lower_gate, radius_ratio, source_multiplier in product(
        (Fraction(1, 10), Fraction(1, 5)),
        (Fraction(1), Fraction(3, 2), Fraction(2)),
        (Fraction(1, 2000), Fraction(1, 1000)),
    ):
        exact_gate_value = -lower_gate / 2
        scaled_energy = exact_gate_value * radius_ratio**3
        assert -scaled_energy >= lower_gate / 4
        assert source_multiplier < lower_gate / 32
        checks += 1
    radius_power = Fraction(17, 20)
    assert (Fraction(9, 2)*radius_power - Fraction(7, 2)) == Fraction(13, 40)
    assert Fraction(3, 2)*radius_power > 1
    assert 2*radius_power - 1 == Fraction(7, 10)
    for first, last in ((2, 11), (7, 19), (13, 26)):
        for power in (2, 4):
            radii = (2**index for index in range(first, last+1))
            assert sum(radius**power for radius in radii) <= Fraction(2**power, 2**power-1)*(2**last)**power
            checks += 1
    return checks


def main():
    parser = ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    for name, (directory, _) in SOURCES.items():
        parser.add_argument(f"--{name}", type=Path, default=siblings / directory / "README.md")
    args = parser.parse_args()
    for name, (_, digest) in SOURCES.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == digest, name

    print(f"PASS {check_cutoffs()} outward cutoff and spectral-gap identities")
    print(f"PASS {check_errors()} simultaneous quantum and capture scale inequalities")
    print(f"PASS {check_larger_shells()} larger-shell detector and dyadic estimates")


if __name__ == "__main__":
    main()
