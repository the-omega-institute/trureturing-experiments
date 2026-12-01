#!/usr/bin/env python3
"""Replay the constants for an RH-conditional ordinal bound on an actual zero."""

import json
from fractions import Fraction
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE = "ch39-three-chiral-vectorlike-resonance-extension"
SOURCE_HASHES = {
    f"{SOURCE}.md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    f"{SOURCE}.py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
}

CHORDS = (244, 724, 804)
P, Q = 4784992757021908, 4215473880501727
WINDOW = Fraction(3, 2 * 10**14)
TOWER_EXPONENT = 2 * 10**15
SMALL_HEIGHT = 10**18
LOG_LOG_LOWER = 13 * 10**14
LOG_LOWER = 32
S_CONSTANT = Fraction(24, 25)


def check_rotation(pi):
    for name, digest in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    source = run_path(str(HERE / f"{SOURCE}.py"))
    center, low, high = (source[key] for key in ("CENTER", "DX_LOW", "DX_HIGH"))
    shift = (low + high) / 2
    radius = (high - low) / 2
    midpoint = tuple(coordinate + shift for coordinate in center)
    assert center == (Fraction(1, 3), Fraction(1, 6))
    assert shift == Fraction(500, 10**15) and radius == Fraction(1, 10**15)
    assert (2 * radius)**2 == Fraction(4, 10**30)
    assert all(radius < coordinate < 1 - radius for coordinate in midpoint)

    angles = [(arb(1734 - d) / 1734).acos() for d in CHORDS]
    s1, s2 = [(angle - angles[0]) / (2 * pi) for angle in angles[1:]]
    ratio = s2 / s1
    for speed in (s1, s2):
        assert arb(1) / 20 < speed < arb(3) / 40
    assert gcd(P, Q) == 1
    assert abs(Q * ratio - P) < arb(1) / Q

    # One nearest lattice point, the drift of the rational grid, then the height window.
    radius_used = Fraction(3, 2 * Q) + Fraction(3, 40) * WINDOW / 2
    phase_margin = radius - radius_used
    assert phase_margin > Fraction(8, 10**17)
    block = 20 * Q + 1
    assert 0 < WINDOW < 1 and block < SMALL_HEIGHT
    return block, midpoint, phase_margin


def check_zero_count(pi):
    log_two = arb(2).log()
    assert TOWER_EXPONENT > 6 and 2**64 > SMALL_HEIGHT
    assert arb(SMALL_HEIGHT).log() > LOG_LOWER
    assert TOWER_EXPONENT * log_two + log_two.log() > LOG_LOG_LOWER
    assert log_two < 1 and 2 < 2 * pi < 7 and (2 * pi).log() < 2

    # With x = log(t), compare the main increment and both endpoint errors.
    main_lower = WINDOW * Fraction(LOG_LOWER - 2, 7 * LOG_LOWER)
    error_upper = (S_CONSTANT * (2 + Fraction(1, LOG_LOWER)) / LOG_LOG_LOWER
                   + Fraction(1, 75 * SMALL_HEIGHT))
    assert main_lower - error_upper > Fraction(1, 2 * 10**15)

    # N(t) < t log(t) for t >= SMALL_HEIGHT under the endpoint bound whenever
    # log(log(t)) >= LOG_LOG_LOWER. At t = 2U use 2 log(2U) < U.
    assert S_CONSTANT / LOG_LOG_LOWER + Fraction(1, 150 * SMALL_HEIGHT) < 1
    assert SMALL_HEIGHT > 16 and 2 * arb(32).log() < 16
    return main_lower - error_upper


def main():
    if not __debug__:
        raise RuntimeError("Replay requires active assertions")
    ctx.prec = 256
    ctx.threads = 1
    pi = arb.pi()
    block, midpoint, phase_margin = check_rotation(pi)
    count_margin = check_zero_count(pi)
    print(json.dumps({
        "box_midpoint_turns": list(map(str, midpoint)),
        "certified_positive_ordinal_strict_upper": f"2^(2^{TOWER_EXPONENT + 1})",
        "explicit_zero_gap_window": str(WINDOW),
        "height_block": block,
        "height_threshold": f"2^(2^{TOWER_EXPONENT})",
        "hitting_ordinal": None,
        "n_increment_lower_coefficient_of_log_t": str(count_margin),
        "phase_margin_turns": str(phase_margin),
        "requires": "classical Riemann hypothesis",
        "rotation_fraction": [P, Q],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
