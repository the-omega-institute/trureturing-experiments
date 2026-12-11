#!/usr/bin/env python3
"""Check the scalar TV-radius extension using the accepted #3282 replay."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import comb
from pathlib import Path
import json

REPLAY_SHA256 = "2bcd051c773d581d511bbf3affcf5ef7de786294ecdaf0dc1ae78e3cfdb97b7f"
HORIZON = 279
RAW_MASS_FLOOR = Fraction(3, 125)
TERNARY_MASS = Fraction(6, 125)
RISK_LIMIT = Fraction(1, 20)
CURVATURE = 3600
PPM = 10**6
PPM_PLACES = 16


def bracket_threshold(u, v, upper_u, upper_v, curvature, limit, grid):
    """Bracket the crossing of the corrected chord on an integer radius grid."""
    width = v - u
    assert width > 0 and curvature >= 0
    slope = (upper_v - upper_u) / width
    half_curvature = Fraction(curvature, 2)
    min_derivative = slope - half_curvature * width
    if min_derivative <= 0:
        raise ValueError("corrected chord needs a positive minimum derivative")

    def margin(grid_index):
        radius = Fraction(grid_index, grid)
        upper = upper_u + slope * (radius - u)
        upper += half_curvature * (radius - u) * (v - radius)
        return limit - upper

    assert (u * grid).denominator == (v * grid).denominator == 1
    low, high = int(u * grid), int(v * grid)
    assert margin(low) > 0 and margin(high) < 0
    while high - low > 1:
        mid = (low + high) // 2
        if margin(mid) > 0:
            low = mid
        else:
            high = mid
    return low, high, margin(low), margin(high), min_derivative


def check_monotonicity_regression():
    # The endpoints straddle the target and the secant rises by 1/20.
    # The correction makes Q(3/4)=13/160 exceed Q(1)=3/40.
    try:
        bracket_threshold(
            Fraction(0), Fraction(1), Fraction(1, 40), Fraction(3, 40),
            Fraction(1, 5), RISK_LIMIT, 16,
        )
    except ValueError as error:
        assert str(error) == "corrected chord needs a positive minimum derivative"
    else:
        raise AssertionError("a positive secant admitted a decreasing chord")


def format_ppm(grid_index):
    whole, fractional = divmod(grid_index, 10**PPM_PLACES)
    return f"{whole}.{fractional:0{PPM_PLACES}d}"


def check_interpolation(replay):
    original_ppm = replay["minimum_279_ppm"][1]
    probes = {probe["ppm"]: probe for probe in replay["probes"]}
    original = probes[original_ppm]
    comparison = probes["49.25369805"]
    u, v = (Fraction(probe["radius"]) for probe in (original, comparison))
    upper_u, upper_v = (
        Fraction(probe["risk_upper_enclosure"][1], probe["scale"])
        for probe in (original, comparison)
    )
    nominal_lower = Fraction(replay["nominal_full_history_278_lower"])
    assert nominal_lower > RISK_LIMIT
    assert 0 < u < v < RAW_MASS_FLOOR < TERNARY_MASS
    assert 0 < upper_u < RISK_LIMIT < upper_v < Fraction(1, 2)

    # TV nesting bounds each table loss by upper_v. Orthogonality of the
    # ternary score pair products gives this bound on the squared curvature.
    score_variance = 2 * TERNARY_MASS / (TERNARY_MASS**2 - v**2)
    curvature_squared_bound = (
        4 * upper_v * (1 - upper_v) * comb(HORIZON, 2) * score_variance**2
    )
    assert curvature_squared_bound < CURVATURE**2

    grid = PPM * 10**PPM_PLACES
    low, high, low_margin, high_margin, min_derivative = bracket_threshold(
        u, v, upper_u, upper_v, CURVATURE, RISK_LIMIT, grid,
    )
    certified_radius = Fraction(low, grid)
    assert u < certified_radius < Fraction(high, grid) < v
    assert low_margin > Fraction(1, 10**23) and high_margin < 0
    gain_ppm = low - int(u * grid)
    return {
        "original_endpoint_ppm": original_ppm,
        "original_endpoint_margin": str(RISK_LIMIT - upper_u),
        "comparison_probe_ppm": comparison["ppm"],
        "comparison_probe_margin": str(RISK_LIMIT - upper_v),
        "raw_endpoint_radii": [str(u), str(v)],
        "outward_endpoint_upper_bounds": [str(upper_u), str(upper_v)],
        "risk_threshold": str(RISK_LIMIT),
        "curvature": CURVATURE,
        "minimum_chord_derivative": str(min_derivative),
        "chord_root_bracket_ppm": [format_ppm(low), format_ppm(high)],
        "certified_interval_ppm": ["0", format_ppm(low)],
        "certified_raw_radius": str(certified_radius),
        "extension_ppm": format_ppm(gain_ppm),
        "chord_bracket_margins": [str(low_margin), str(high_margin)],
        "nominal_278_lower": str(nominal_lower),
        "minimum_paid_hard_cap": HORIZON,
    }


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("accepted_replay", type=Path, help="archived #3282 landed-replay.out")
    args = parser.parse_args()
    data = args.accepted_replay.read_bytes()
    if sha256(data).hexdigest() != REPLAY_SHA256:
        raise SystemExit("SHA-256 mismatch for the accepted #3282 replay")
    report = check_interpolation(json.loads(data))
    check_monotonicity_regression()
    report["monotonicity_regression"] = "positive secant with negative minimum derivative rejected"
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
