"""Audit and replay the four signed Wilson angle windows through height 2*10**9."""

import argparse
import hashlib
import json
from pathlib import Path
import re
from runpy import run_path

import flint
from flint import arb, ctx


HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE / "ch39-two-gauge-angle-zero-billion.py"))
PREVIOUS_COMMIT = "22ee7b0910449bd399448004c7a91a5818ee4309"
DENOMINATOR = PREVIOUS["DENOMINATOR"]
WINDOWS = PREVIOUS["WINDOWS"]
RADIUS = PREVIOUS["RADIUS"]
FIRST = PREVIOUS["LAST"] + 1
LAST = 17_722_414
HEIGHTS = (PREVIOUS["HEIGHT"], 2 * PREVIOUS["HEIGHT"])
COUNTS = (PREVIOUS["COUNT"], 5_913_731_665)
SEGMENTS = 32
PROBE_EXPONENT = -72
PREFIX_CERTIFICATE = HERE / "ch39-two-gauge-angle-zero-billion.json"
PREFIX_CERTIFICATE_SHA256 = "cc57c4e6aa9e411ebcf952832c46cfe1ec2f69357720dfb79fd556f6c7f7bbb3"
require = PREVIOUS["require"]


def boundaries(segment):
    length = LAST - FIRST + 1
    return (FIRST + (segment - 1) * length // SEGMENTS,
            FIRST + segment * length // SEGMENTS - 1)


def count_guard(height):
    step = arb(2)**PROBE_EXPONENT
    counts = []
    for sign in (-1, 0, 1):
        t = arb(height) + sign * step
        require(t.is_exact(), f"inexact dyadic height at {height}")
        count = t.zeta_nzeros()
        require(count.is_exact() and count.unique_fmpz() is not None,
                f"nonexact integer N at {height} ({sign:+d})")
        counts.append(int(count.unique_fmpz()))
    require(counts[0] == counts[1] == counts[2], f"zero near count cut {height}")
    return counts[1]


def cover_inputs():
    prefix_bytes = PREFIX_CERTIFICATE.read_bytes()
    require(hashlib.sha256(prefix_bytes).hexdigest() == PREFIX_CERTIFICATE_SHA256,
            "fixed previous certificate changed")
    old_inputs, old_totals = PREVIOUS["audit"](json.loads(prefix_bytes))
    require(old_totals["full_inclusive_k"] == [0, FIRST - 1]
            and old_inputs["height"] == HEIGHTS[0], "previous prefix does not join")
    ctx.prec, ctx.threads = 192, 1
    v = PREVIOUS["PREFIX"]["clock"]()
    radius = arb(RADIUS) / DENOMINATOR
    require(v > 0 and 0 < radius < arb(1) / 2, "unique winding and disjoint hulls")
    for height, final_winding in zip(HEIGHTS, (FIRST - 1, LAST), strict=True):
        require(final_winding + radius < height * v < final_winding + 1 - radius,
                f"window straddles cutoff {height}")
    counts = tuple(count_guard(height) for height in HEIGHTS)
    require(counts == COUNTS, "unexpected exact cutoff counts")
    return {
        "previous_commit": PREVIOUS_COMMIT,
        "previous_certificate_sha256": PREFIX_CERTIFICATE_SHA256,
        "previous_excluded_signed_boxes": old_totals["full_excluded_signed_boxes"],
        "height_open_left_closed_right": list(HEIGHTS),
        "count_probe_offset_power_of_two": PROBE_EXPONENT,
        "cutoff_counts_with_multiplicity": list(counts),
        "extension_ordinals_inclusive": [counts[0] + 1, counts[1]],
        "extension_zeros_counted_with_multiplicity": counts[1] - counts[0],
        "window_denominator_in_turns": DENOMINATOR,
        "absolute_windows": {name: list(box) for name, box in WINDOWS.items()},
        "extension_inclusive_k": [FIRST, LAST],
    }, v


def enclosing_counts(first, last, v):
    radius = arb(RADIUS) / DENOMINATOR
    left, right = (first - radius) / v, (last + radius) / v
    lo = left.floor().unique_fmpz()
    hi = right.ceil().unique_fmpz()
    require(lo is not None and hi is not None and lo < left and right < hi,
            "strict enclosing integer height bounds")
    counts = [count_guard(lo), count_guard(hi)]
    require(COUNTS[0] <= counts[0] < counts[1] <= COUNTS[1],
            "enclosing multiplicity counts outside height slab")
    return {
        "strict_enclosing_heights": [int(lo), int(hi)],
        "endpoint_counts_with_multiplicity": counts,
        "ordinals_inclusive": [counts[0] + 1, counts[1]],
    }


def totals(inputs):
    extension_boxes = 4 * (LAST - FIRST + 1)
    return {
        "extension_excluded_signed_boxes": extension_boxes,
        "full_inclusive_k": [0, LAST],
        "full_excluded_signed_boxes": inputs["previous_excluded_signed_boxes"] + extension_boxes,
        "full_positive_zeros_counted_with_multiplicity": COUNTS[1],
        "window_zeros": 0,
        "unresolved": [],
    }


def audit(certificate):
    inputs, v = cover_inputs()
    require(certificate["inputs"] == inputs, "certificate input mismatch")
    rows = certificate["extension_segments"]
    require(len(rows) == SEGMENTS, "wrong segment count")
    for segment, row in enumerate(rows, 1):
        first, last = boundaries(segment)
        require(row["outcome"] == PREVIOUS["outcome"](segment, first, last),
                f"segment {segment}: outcome")
        require(row["multiplicity_boundary"] == enclosing_counts(first, last, v),
                f"segment {segment}: counts")
        next_k = first
        for part in row["receipts"]:
            lo, hi = part["inclusive_k"]
            require(lo == next_k and lo <= hi <= last and part["actual_k"] == hi - lo + 1
                    and part["excluded_signed_boxes"] == 4 * part["actual_k"]
                    and part["unresolved"] == [], f"segment {segment}: receipt coverage")
            require(re.fullmatch(r"[0-9a-f]{64}", part["sha256"]) and part["digest_scope"],
                    f"segment {segment}: receipt digest")
            if part["source"] == "parent_interval_scan":
                require(part["broad_pass"] + part["split"] == part["actual_k"],
                        f"segment {segment}: wide/split accounting")
            next_k = hi + 1
        require(next_k == last + 1, f"segment {segment}: missing receipts")
    expected = totals(inputs)
    require(certificate["totals"] == expected, "prefix totals")
    return inputs, expected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--audit-only", action="store_true",
                      help="verify receipt coverage and recompute the exact endpoint counts")
    mode.add_argument("--segment", type=int, choices=range(1, SEGMENTS + 1),
                      help="replay one extension segment using Arb")
    args = parser.parse_args()
    require(flint.__version__ == "0.9.0" and flint.__FLINT_VERSION__ == "3.6.0",
            "use python-flint 0.9.0 with FLINT 3.6.0")
    certificate = json.loads(Path(__file__).with_suffix(".json").read_bytes())
    inputs, counted = audit(certificate)
    replayed = []
    if not args.audit_only:
        selected = (args.segment,) if args.segment else range(1, SEGMENTS + 1)
        for segment in selected:
            first, last = boundaries(segment)
            PREVIOUS["certify_range"](first, last)
            replayed.append(PREVIOUS["outcome"](segment, first, last))
    print(json.dumps({"inputs": inputs, "audited_totals": counted, "replayed_segments": replayed},
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
