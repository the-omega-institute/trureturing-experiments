"""Replay the extension of the two signed Wilson angle windows through 10**9."""

import argparse
import json
from pathlib import Path
import re
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
PREFIX = run_path(str(HERE / "ch39-two-gauge-angle-zero-prefix.py"))
DENOMINATOR = PREFIX["DENOMINATOR"]
WINDOWS = PREFIX["ABSOLUTE_WINDOWS"]
RADIUS = max(upper for _, upper in WINDOWS.values())
FIRST = 886_121
LAST = 8_861_207
HEIGHT = 10**9
COUNT = 2_846_548_032
SEGMENTS = 32


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def boundaries(segment):
    length = LAST - FIRST + 1
    return (FIRST + (segment - 1) * length // SEGMENTS,
            FIRST + segment * length // SEGMENTS - 1)


def cover_inputs():
    prefix = json.loads((HERE / "ch39-two-gauge-angle-zero-prefix.json").read_text(encoding="utf-8"))
    old = prefix["inputs"]
    require(old["inclusive_k"] == [0, FIRST - 1], "published prefix bounds")
    require(old["absolute_windows"] == {name: list(box) for name, box in WINDOWS.items()}
            and old["window_denominator_in_turns"] == DENOMINATOR, "published angle windows")
    previous = 0
    boxes = 0
    for row in prefix["segments"]:
        first, last = row["inclusive_k"]
        expected = 4 * (last - first + 1) - (2 if first == 0 else 0)
        require(first == previous and first <= last and not row["unresolved"]
                and row["excluded_windows"] == expected, "published prefix coverage")
        previous = last + 1
        boxes += expected
    require(previous == FIRST and boxes == 3_544_482, "published prefix totals")

    ctx.prec = 128
    ctx.threads = 1
    speed = PREFIX["clock"]()
    radius = arb(RADIUS) / DENOMINATOR
    require(speed > 0 and 0 < radius < arb(1) / 2
            and LAST + radius < HEIGHT * speed < LAST + 1 - radius, "upper winding bounds")
    require(FIRST - 1 + radius < old["height_cap"] * speed < FIRST - radius,
            "splice winding bounds")
    counts = []
    for sign in (-1, 1):
        count = (arb(HEIGHT) + sign * arb(2)**-40).zeta_nzeros()
        require(count.is_exact() and count.unique_fmpz() == COUNT, f"zero count on side {sign}")
        counts.append(COUNT)
    return {
        "height": HEIGHT,
        "count_probe_offset_power_of_two": -40,
        "count_below_above": counts,
        "positive_nontrivial_zeros_counted_with_multiplicity": COUNT,
        "window_denominator_in_turns": DENOMINATOR,
        "absolute_windows": {name: list(box) for name, box in WINDOWS.items()},
        "prefix_inclusive_k": [0, FIRST - 1],
        "prefix_excluded_signed_boxes": boxes,
        "extension_inclusive_k": [FIRST, LAST],
    }


def outcome(segment, first, last):
    return {
        "segment": segment,
        "inclusive_k": [first, last],
        "excluded_signed_boxes": 4 * (last - first + 1),
        "zeros": 0,
        "unresolved": 0,
        "all_signed_boxes_nonvanishing": True,
    }


def audit(certificate):
    inputs = cover_inputs()
    require(certificate["inputs"] == inputs, "public input mismatch")
    rows = certificate["extension_segments"]
    require(len(rows) == SEGMENTS, "extension segment count")
    start = FIRST
    for segment, row in enumerate(rows, 1):
        first, last = boundaries(segment)
        require(first == start and first <= last and row["outcome"] == outcome(segment, first, last),
                f"extension segment {segment} coverage and result")
        receipt = row["receipt"]
        require(receipt["hash_algorithm"] == "SHA-256"
                and re.fullmatch(r"[0-9a-f]{64}", receipt["digest"])
                and receipt["trace_encoding"], f"extension segment {segment} receipt")
        start = last + 1
    excluded = sum(row["outcome"]["excluded_signed_boxes"] for row in rows)
    require(start == LAST + 1 and excluded == 31_900_348, "extension totals")
    totals = {
        "extension_excluded_signed_boxes": excluded,
        "full_inclusive_k": [0, LAST],
        "full_excluded_signed_boxes": inputs["prefix_excluded_signed_boxes"] + excluded,
        "zeros": 0,
        "unresolved": 0,
    }
    require(totals == certificate["totals"], "full prefix totals")
    return inputs, totals


def angle_ball(lower, upper, denominator=DENOMINATOR):
    return (arb(lower) / denominator).union(arb(upper) / denominator)


def certify_range(first, last):
    PREFIX["set_context"]()
    bits = ctx.prec
    speed = PREFIX["clock"]()
    excludes_zero = PREFIX["excludes_zero"]
    wide = angle_ball(-RADIUS, RADIUS)
    signed = [(name, sign, lo, hi) for name, (a, b) in WINDOWS.items()
              for sign, lo, hi in (("-", -b, -a), ("+", a, b))]
    narrow = [(name, sign, lo, hi, angle_ball(lo, hi)) for name, sign, lo, hi in signed]

    for k in range(first, last + 1):
        if excludes_zero(k, wide, speed):
            continue
        for name, sign, lo, hi, offset in narrow:
            if excludes_zero(k, offset, speed):
                continue
            try:
                ctx.prec = 224
                accurate_speed = PREFIX["clock"]()
                # Eight closed rational intervals exactly cover the original signed box.
                pieces = (angle_ball(8 * lo + j * (hi - lo), 8 * lo + (j + 1) * (hi - lo),
                                     8 * DENOMINATOR) for j in range(8))
                require(all(excludes_zero(k, box, accurate_speed) for box in pieces),
                        f"unresolved signed box at k={k}, T={name}, sign={sign}")
            finally:
                ctx.prec = bits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--audit-only", action="store_true", help="check coverage and endpoint counts")
    mode.add_argument("--segment", type=int, choices=range(1, SEGMENTS + 1))
    parser.add_argument("--certificate", type=Path,
                        default=HERE / "ch39-two-gauge-angle-zero-billion.json")
    args = parser.parse_args()
    certificate = json.loads(args.certificate.read_text(encoding="utf-8"))
    inputs, totals = audit(certificate)
    computed = []
    if not args.audit_only:
        selected = (args.segment,) if args.segment else range(1, SEGMENTS + 1)
        for segment in selected:
            first, last = boundaries(segment)
            certify_range(first, last)
            row = outcome(segment, first, last)
            require(row == certificate["extension_segments"][segment - 1]["outcome"],
                    f"numeric replay differs in segment {segment}")
            computed.append(row)
    print(json.dumps({"inputs": inputs, "audited_totals": totals, "replayed_segments": computed},
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
