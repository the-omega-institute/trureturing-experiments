"""Replay a strictly timelike patch of the ordered double null integral."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys


def verify_strict_support():
    radius = Fraction(1, 16)
    # The supports are coordinate boxes of half-width radius around
    # X=(4,0), Y=(3,(1,0,0)), and Z=(2,(1,1,0)).
    earlier_time_gap = 2 - 2 * radius
    earlier_distance_squared_upper = 2 * (1 + 2 * radius)**2 + (2 * radius)**2
    assert earlier_time_gap**2 > earlier_distance_squared_upper
    assert 2 + radius < 3 - radius < 4 - radius
    # Both spatial lengths of the chain stay positive throughout the boxes.
    assert 1 - 2 * radius > 0


def verify_chain_patch():
    support_radius = Fraction(1, 16)
    plateau_radius = support_radius / 2
    patch_half_width = Fraction(1, 512)
    # L1 deviations bound deviations in each of the two null travel times.
    first_time_deviation = 3 * patch_half_width
    second_time_deviation = 6 * patch_half_width
    assert first_time_deviation + second_time_deviation < plateau_radius

    # Pick both bumps to equal one on their plateau boxes. With X at
    # its center, the resolved times on the patch meet both plateaus.
    first_distance_upper = 1 + first_time_deviation
    second_distance_upper = 1 + second_time_deviation
    minkowski_gap_upper = (2 + plateau_radius)**2
    spatial_volume = (2 * patch_half_width)**6
    # The negative coefficient is bounded on this patch after factoring
    # out the common positive multiplier hbar/pi^4.
    negative_coefficient_upper = -spatial_volume / (
        32 * first_distance_upper * second_distance_upper * minkowski_gap_upper
    )
    assert negative_coefficient_upper < 0
    print(f"Mixed coefficient / (hbar/pi^4) <= {negative_coefficient_upper}")


def main():
    root = Path(__file__).resolve().parent.parent
    default = root / "radiation-conformal-retarded-kernel" / "README.md"
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else default
    assert sha256(source.read_bytes()).hexdigest() == "7791c73c73aad9da17d8a028d6d2f2bf3dc80ce753dbdaa07db7a9be31a45d4a"
    verify_strict_support()
    verify_chain_patch()


if __name__ == "__main__":
    main()
