"""Audit the Wilson-window receipts and replay the closed boxes on (4e9, 5e9]."""

import argparse
from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path
import re
from runpy import run_path

import flint
from flint import arb, ctx


HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE / "ch39-two-gauge-angle-zero-three-to-four-billion.py"))
CORE = PRIOR["CORE"]
REFERENCE = PRIOR["PREVIOUS"]
require = PRIOR["require"]
FIRST, LAST = 35_444_829, 44_306_035
HEIGHTS = (4_000_000_000, 5_000_000_000)
COUNTS = (12_268_734_529, 15_513_490_158)
SEGMENTS, BLOCK_SIZE = 30, 8192
WINDOWS = sorted(PRIOR["WINDOWS"], key=lambda row: row[2])
DENOMINATOR = PRIOR["DENOMINATOR"]
PREFIX_CERTIFICATES = (
    ("two-billion", "d769e74ed4f6eb29da9813065f3da4a2ac2e2a1a",
     "e33fe2e380ab7a268615ca69521e870655ba7af03041d151b983a0572584a429"),
    ("three-billion", "9e9bed3fea539d406020a3e185764a9261cd6012",
     "326db8568d9e7cd8fc897bc37f46617879347ba51ee58b98067e80a82172b077"),
    ("three-to-four-billion", "ef3417c2b5bd10b15e01c66dee00bbbc7bd18170",
     "d1deb489f4ce735ba1b6af4d6b6ee53fd604e285937febdb77f73821a773d9b2"),
)


def bounds(segment):
    length = LAST - FIRST + 1
    return (FIRST + (segment - 1) * length // SEGMENTS,
            FIRST + segment * length // SEGMENTS - 1)


def inputs():
    ctx.prec, ctx.threads = 192, 1
    speed = CORE["PREFIX"]["clock"]()
    radius = arb(PRIOR["RADIUS"]) / DENOMINATOR
    require(speed > 0 and 0 < radius < arb(1) / 2, "invalid clock or radius")
    require(all(left[3] < right[2] for left, right in zip(WINDOWS, WINDOWS[1:])),
            "signed windows overlap")
    for height, last_k in zip(HEIGHTS, (FIRST - 1, LAST), strict=True):
        require(last_k + radius < height * speed < last_k + 1 - radius,
                f"height cutoff meets an original window at {height}")
    counts = [REFERENCE["count_guard"](height) for height in HEIGHTS]
    require(counts == list(COUNTS), "unexpected exact multiplicity counts")
    return {
        "height_open_left_closed_right": list(HEIGHTS),
        "inclusive_k": [FIRST, LAST],
        "denominator_in_turns": DENOMINATOR,
        "signed_closed_windows": WINDOWS,
        "count_guard_power_of_two": REFERENCE["PROBE_EXPONENT"],
        "count_guard_results_below_at_above": [[count] * 3 for count in counts],
        "ordinal_interval_inclusive": [counts[0] + 1, counts[1]],
        "positive_zeros_with_multiplicity": counts[1] - counts[0],
    }


def prefix_boxes():
    certificates = []
    for label, _, digest in PREFIX_CERTIFICATES:
        raw = (HERE / f"ch39-two-gauge-angle-zero-{label}.json").read_bytes()
        require(sha256(raw).hexdigest() == digest, f"public certificate changed at {label}")
        certificates.append(json.loads(raw))
    two, three, four = certificates
    source_windows = {name: list(window) for name, window in REFERENCE["WINDOWS"].items()}
    require(two["inputs"]["absolute_windows"] == source_windows and
            two["inputs"]["window_denominator_in_turns"] == DENOMINATOR and
            two["totals"]["window_zeros"] == 0 and not two["totals"]["unresolved"],
            "two-billion reference windows")
    require(three["inputs"]["previous_commit"] == PREFIX_CERTIFICATES[0][1] and
            three["inputs"]["previous_certificate_sha256"] == PREFIX_CERTIFICATES[0][2] and
            three["totals"]["unresolved_signed_windows"] == 0 and
            three["totals"]["window_zeros_through_continuous_cutoff"] == 0,
            "two-to-three-billion prefix link")
    require(sorted(four["inputs"]["signed_windows"], key=lambda row: row[2]) == WINDOWS and
            four["inputs"]["denominator"] == DENOMINATOR and
            four["totals"]["certified_height_ranges_open_closed"] ==
            [[three["totals"]["continuous_integer_height_cutoff"], HEIGHTS[0]]] and
            four["inputs"]["endpoint_N"] ==
            [three["totals"]["continuous_positive_zeros_counted_with_multiplicity"], COUNTS[0]] and
            four["inputs"]["inclusive_k"][1] + 1 == FIRST and
            not four["totals"]["winding_ranges_without_full_exclusion"] and
            not four["totals"]["evaluated_unresolved_windows_k_sign_index"],
            "three-to-four-billion prefix link")
    return (three["totals"]["all_excluded_signed_windows_through_target"]
            + four["totals"]["excluded_signed_windows"])


def audit(certificate):
    require(certificate["inputs"] == inputs(), "stored inputs or cutoff counts differ")
    require(certificate["public_prefix_certificate_commits"] ==
            [commit for _, commit, _ in PREFIX_CERTIFICATES], "prefix certificate commits")
    execution = certificate["execution"]
    runs = execution["runners"]
    require(execution["all_workers_waited"] and not execution["interrupted"] and
            len(runs) == SEGMENTS == len({r["flight_id"] for r in runs}),
            "joined runner identities")
    for segment, row in enumerate(runs, 1):
        require(row["segment"] == segment and row["attempt"] == 1 and row["same_worktree"]
                and row["status"] == "COMPLETE" and row["runner_exit"] == row["carrier_exit"] == 0,
                f"runner receipt {segment}")
    start = max(datetime.fromisoformat(r["started_at"]) for r in runs)
    end = min(datetime.fromisoformat(r["finished_at"]) for r in runs)
    require(start < end and [start.isoformat(), end.isoformat()] == execution["intersection_utc"]
            and (end - start).total_seconds() == execution["duration_seconds"],
            "runner overlap")

    segments = certificate["segments"]
    require(len(segments) == SEGMENTS, "segment count")
    winding_count = block_count = 0
    for segment, row in enumerate(segments, 1):
        first, last = bounds(segment)
        require(row["segment"] == segment and row["inclusive_k"] == [first, last],
                f"segment {segment} bounds")
        require(all(re.fullmatch("[0-9a-f]{64}", row[key]) for key in
                    ("original_numeric_sha256", "original_source_sha256")),
                f"segment {segment} source digests")
        for expected, part in zip(range(first, last + 1, BLOCK_SIZE), row["parts"], strict=True):
            lo, hi, wide, split, checkpoint, trace = part
            require(lo == expected and hi == min(lo + BLOCK_SIZE - 1, last)
                    and wide >= 0 and split >= 0 and wide + split == hi - lo + 1,
                    f"incomplete block at k={expected}")
            require(all(re.fullmatch("[0-9a-f]{64}", value) for value in (checkpoint, trace)),
                    f"missing original digest at k={lo}")
            winding_count += wide + split
            block_count += 1
    require(winding_count == LAST - FIRST + 1, "incomplete winding coverage")
    require(certificate["real_hits"] == [] and certificate["unresolved"] == [],
            "this exclusion receipt must have no hits or unresolved boxes")
    totals = {
        "windings": winding_count,
        "blocks": block_count,
        "nonzero_boxes_per_signed_window": [winding_count] * len(WINDOWS),
        "nonzero_boxes_in_band": len(WINDOWS) * winding_count,
        "nonzero_boxes_in_public_prefix": prefix_boxes() + len(WINDOWS) * winding_count,
        "positive_zeros_in_public_prefix_with_multiplicity": COUNTS[1],
    }
    require(certificate["totals"] == totals, "stored coverage differs")
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--audit-only", action="store_true", help="check receipt coverage and cutoff counts")
    mode.add_argument("--segment", type=int, choices=range(1, SEGMENTS + 1), help="replay an assigned segment")
    mode.add_argument("--block", type=int, metavar="FIRST_K", help="replay a single recorded block")
    args = parser.parse_args()
    require(flint.__version__ == "0.9.0" and flint.__FLINT_VERSION__ == "3.6.0",
            "use python-flint 0.9.0 with FLINT 3.6.0")
    certificate = json.loads(Path(__file__).with_suffix(".json").read_bytes())
    totals = audit(certificate)
    replayed = []
    if args.block is not None:
        blocks = {row[0]: row[1] for segment in certificate["segments"] for row in segment["parts"]}
        require(args.block in blocks, "block must start at a recorded winding")
        replayed.append([args.block, blocks[args.block]])
    elif not args.audit_only:
        selected = [args.segment] if args.segment else range(1, SEGMENTS + 1)
        replayed = [list(bounds(segment)) for segment in selected]
    for first, last in replayed:
        CORE["certify_range"](first, last)
    print(json.dumps({"totals": totals, "replayed_inclusive_k": replayed}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
