#!/usr/bin/env python3
"""Certify both original shell clocks and the fixed-spin twists at the alias."""

import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

import flint
from flint import acb, arb, ctx


CENSUS_SHA256 = "84b1ac1e71c9ef23f7c9660b78392ae3acd81a6136af8c2de6929a02e2b20ee3"
ALIAS = 766838725799
REFERENCE = 2852211511
ETA = Fraction(1, 50)
BAND_LO = Fraction("93.34e-9")
BAND_HI = Fraction("93.49e-9")
REPRESENTATIONS = {"Q": 1, "u^c": -4, "d^c": 2, "L": -3, "e^c": 6}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    q = Fraction(value)
    return arb(q.numerator) / q.denominator


def integer(value):
    rounded = value.unique_fmpz()
    require(rounded is not None, f"ambiguous integer {value}")
    return int(rounded)


def outward(value, places=19):
    scale = 10**places
    scaled = value * scale
    bounds = integer(scaled.lower().floor()), integer(scaled.upper().ceil())
    require(bounds[0] <= bounds[1], "reversed endpoints")
    labels = []
    for n in bounds:
        whole, remainder = divmod(abs(n), scale)
        labels.append(f"{'-' if n < 0 else ''}{whole}.{remainder:0{places}d}")
    return labels


def hardy_sign(t):
    theta = acb(arb(1) / 4, t / 2).lgamma().imag - t * arb.pi().log() / 2
    z = (acb(0, theta).exp() * acb(arb(1) / 2, t).zeta()).real
    require(z > 0 or z < 0, "inconclusive Hardy Z endpoint value")
    return 1 if z > 0 else -1


def phase_data(witness, alternate=False):
    ordinal = witness["ordinal"]
    a, b, exponent = witness["dyadic_height"]
    require(b == a + 1 and exponent == -52, "unexpected height grid")
    lo, hi = (arb(n) / (1 << -exponent) for n in (a, b))
    require(lo.is_exact() and hi.is_exact(), "non-exact endpoint")
    height = lo.union(hi)

    if alternate:
        angles = [arb.atan2(arb(867**2 - k**2).sqrt(), arb(k)) for k in (745, 505, 465)]
    else:
        angles = [(1 - arb(s) / 1734).acos() for s in (244, 724, 804)]
    t244, t724, t804 = angles
    period = 2 * arb.pi()
    x_raw = (t724 - t244) * height / period
    y_raw = (t804 - t244) * height / period
    d_raw = (t724 - t804) * height / period
    x_lift = integer(x_raw.floor())
    y_lift = integer(y_raw.floor())
    d_lift = integer((d_raw + ball("0.5")).floor())
    x, y, d = x_raw - x_lift, y_raw - y_lift, d_raw - d_lift
    require(0 < x < 1 and 0 < y < 1 and abs(d) < ball("0.5"), "wrong phase branch")
    require(x_lift - y_lift == d_lift and d.overlaps(x - y), "inconsistent x-y")
    require(d.overlaps(arb(witness["difference_nanoturns"]) / 10**9), "census d disagreement")

    counts = [integer(bound.zeta_nzeros()) for bound in (lo, hi)]
    require(counts == witness["height_endpoint_counts"] == [ordinal - 1, ordinal], "zero count")
    signs = [hardy_sign(bound) for bound in (lo, hi)] if not alternate else None
    require(signs is None or signs[0] == -signs[1], "Hardy Z signs did not change")
    return {
        "ordinal": ordinal,
        "dyadic_height": [a, b, exponent],
        "height_endpoint_counts": counts,
        "hardy_Z_signs": signs,
        "lifts_subtracted": [x_lift, y_lift, d_lift],
        "phases": {"x": x, "y": y, "d": d},
    }


def chamber_checks(alias, reference):
    x, d = alias["x"], alias["d"]
    ref_x, ref_d = reference["x"], reference["d"]
    require(ball("0.5") + ball(ETA) < x < 1 - ball(ETA), "alias outside compact stable arc")
    require(ball("0.5") + ball(ETA) < ref_x < 1 - ball(ETA), "reference outside compact stable arc")
    require(x < ball("0.75") and ref_x < ball("0.75"), "wrong nearest first-clock wall")
    require(x < ref_x and d < -ball(BAND_HI) < 0 < ball(BAND_LO) < ref_d < ball(BAND_HI),
            "incorrect directed placement in the signed bands")

    wall_margin = x - ball("0.5")
    theta_lb = wall_margin * ball(Fraction(124, 125))
    require(theta_lb > ball("0.1595"), "theta separation")
    require(abs(d) > ball("1e-7"), "alias inside the published small-angle flavor window")

    return {
        "cell": ["0.5", "1"],
        "compact_cell": ["0.52", "0.98"],
        "first_clock_distances_to_cell_walls_turns": {
            "above_0.5": outward(wall_margin),
            "below_1": outward(1 - x),
        },
        "first_clock_distances_to_compact_cell_walls_turns": {
            "above_0.52": outward(wall_margin - ball(ETA)),
            "below_0.98": outward(1 - ball(ETA) - x),
        },
        "normalized_theta_minimum_lower_bound": outward(theta_lb)[0],
        "signed_margin_to_nearest_joint_band_nanoturns": outward((d + ball(BAND_HI)) * 10**9),
        "signed_margin_to_reference_positive_band_nanoturns": outward((d - ball(BAND_LO)) * 10**9),
        "alias_minus_reference_turns": {key: outward(alias[key] - reference[key]) for key in alias},
        "path": "Straight interpolation in (x,d) using the listed lifts lies in the compact first-clock cell.",
    }


def twists(phases):
    d = phases["d"]
    output = {}
    for name, q in REPRESENTATIONS.items():
        third, fourth = ball("0.5") + q*d, ball("0.5") - q*d
        require(0 < third < 1 and 0 < fourth < 1, f"flat character branch for {name}")
        output[name] = {
            "q": q,
            "character_turns": ["0", "0", outward(third), outward(fourth)],
        }
    return output


def main(path):
    source = Path(path).read_bytes()
    require(hashlib.sha256(source).hexdigest() == CENSUS_SHA256, "census SHA-256 mismatch")
    census = json.loads(source)
    matches = census["independently_replayed_hit_witnesses"]
    require([row["ordinal"] for row in matches] == [ALIAS], "unexpected additional matches")
    reference = census["reference_self_match"]
    require(reference["ordinal"] == REFERENCE, "wrong reference ordinal")

    ctx.prec, ctx.threads = 192, 1
    rows = [phase_data(row) for row in (matches[0], reference)]
    ctx.prec = 256
    independent = [phase_data(row, alternate=True) for row in (matches[0], reference)]
    for main_row, check_row in zip(rows, independent, strict=True):
        require(main_row["lifts_subtracted"] == check_row["lifts_subtracted"], "lift replay disagreement")
        for name, phase in main_row["phases"].items():
            check = check_row["phases"][name]
            require(phase.overlaps(check), "independent angular evaluation disagreement")
            main_row["phases"][name] = phase.intersection(check)

    chambers = chamber_checks(*(row["phases"] for row in rows))
    for row in rows:
        row["fixed_spin_0011_twists"] = twists(row["phases"])
        row["phases"] = {key: outward(value) for key, value in row["phases"].items()}
    print(json.dumps({
        "census_sha256": CENSUS_SHA256,
        "toolchain": {"python_flint": flint.__version__, "flint": flint.__FLINT_VERSION__},
        "verification": ["192-bit acos and Hardy Z", "256-bit atan2",
                         "whole-strip FLINT counting at both precisions"],
        "rows": rows,
        "chambers": chambers,
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main(sys.argv[1])
