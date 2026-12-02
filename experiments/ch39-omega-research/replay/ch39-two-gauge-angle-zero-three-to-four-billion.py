"""Audit and replay the four closed Wilson-angle windows on (3e9, 4e9]."""

import argparse
from datetime import datetime
import json
from pathlib import Path
import re
from runpy import run_path

import flint
from flint import arb, ctx


HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE / "ch39-two-gauge-angle-zero-two-billion.py"))
CORE = PREVIOUS["PREVIOUS"]
require = PREVIOUS["require"]
FIRST, LAST = 26_583_622, 35_444_828
HEIGHTS = (3_000_000_000, 4_000_000_000)
COUNTS = (9_064_192_826, 12_268_734_529)
SEGMENTS = 32
DENOMINATOR = PREVIOUS["DENOMINATOR"]
WINDOWS = [
    [ratio, sign, lo, hi]
    for ratio, (a, b) in PREVIOUS["WINDOWS"].items()
    for sign, lo, hi in (("-", -b, -a), ("+", a, b))
]
RADIUS = PREVIOUS["RADIUS"]


def bounds(segment):
    length = LAST - FIRST + 1
    return (FIRST + (segment - 1) * length // SEGMENTS,
            FIRST + segment * length // SEGMENTS - 1)


def inputs():
    ctx.prec, ctx.threads = 192, 1
    v = CORE["PREFIX"]["clock"]()
    radius = arb(RADIUS) / DENOMINATOR
    require(v > 0 and 0 < radius < arb(1) / 2, "invalid clock or radius")
    for height, k in zip(HEIGHTS, (FIRST - 1, LAST)):
        require(k + radius < height * v < k + 1 - radius,
                f"height cut intersects a closed winding at {height}")
    counts = tuple(PREVIOUS["count_guard"](height) for height in HEIGHTS)
    require(counts == COUNTS, "unexpected multiplicity counts at height cuts")
    return {
        "height_open_closed": list(HEIGHTS),
        "inclusive_k": [FIRST, LAST],
        "denominator": DENOMINATOR,
        "signed_windows": WINDOWS,
        "count_guard_exponent": PREVIOUS["PROBE_EXPONENT"],
        "endpoint_N": list(counts),
        "ordinal_interval_inclusive": [counts[0] + 1, counts[1]],
        "positive_zeros_with_multiplicity": counts[1] - counts[0],
    }, v


def height_ranges(unknown, v):
    # Between consecutive windings there is a unique cut convention for this
    # report: take the floor of the midpoint and verify it misses both hulls.
    radius = arb(RADIUS) / DENOMINATOR

    def cut(k):
        if k == FIRST:
            return HEIGHTS[0]
        if k == LAST + 1:
            return HEIGHTS[1]
        mid = (arb(k) - arb(1) / 2) / v
        integer = mid.floor().unique_fmpz()
        require(integer is not None, f"indeterminate height at {k}")
        h = int(integer)
        require(k - 1 + radius < h * v < k - radius, f"unsafe height cut at {k}")
        return h

    ranges = []
    next_k = FIRST
    for lo, hi in unknown + [(LAST + 1, LAST + 1)]:
        if next_k < lo:
            ranges.append([cut(next_k), cut(lo)])
        next_k = hi + 1
    return ranges


def runner_overlap(report):
    require(report["all_workers_waited"] and not report["interrupted"],
            "official CLI batch was not joined")
    receipts = report["official_cli"]
    require(len(receipts) == 30 and len({r["flight_id"] for r in receipts}) == 30,
            "official CLI flight count or identity")
    require(sorted(r["segment"] for r in receipts) ==
            [s for s in range(1, SEGMENTS + 1) if s not in (12, 15)],
            "official CLI assignments")
    for row in receipts:
        require(row["same_worktree"] and row["attempt"] == 1 and
                row["carrier_exit"] == row["runner_exit"] and
                row["status"] in ("COMPLETE", "NOT_COMPLETE"),
                f"invalid official runner receipt in segment {row['segment']}")
    start = max(datetime.fromisoformat(row["started_at"]) for row in receipts)
    end = min(datetime.fromisoformat(row["finished_at"]) for row in receipts)
    require(start < end, "official CLI receipt intervals do not overlap")
    return {"official_cli_runner_intervals": len(receipts),
            "intersection_utc": [start.isoformat(), end.isoformat()],
            "duration_seconds": int((end - start).total_seconds()),
            "scope": "runner/carrier lifecycle timestamps; no continuous CPU or certified result count"}


def totals(certificate, v):
    require(len(certificate["segments"]) == SEGMENTS, "wrong segment count")
    excluded = 0
    evaluated = 0
    unknown = []
    unresolved = []
    for segment, row in enumerate(certificate["segments"], 1):
        first, last = bounds(segment)
        require(row["segment"] == segment and row["inclusive_k"] == [first, last],
                f"segment {segment}: incorrect partition")
        next_k = first
        for part in row["parts"]:
            lo, hi = part["inclusive_k"]
            require(next_k <= lo <= hi <= last and part["evaluated"] == hi - lo + 1,
                    f"segment {segment}: overlapping or inconsistent receipt")
            if next_k < lo:
                unknown.append((next_k, lo - 1))
            require(re.fullmatch(r"[0-9a-f]{64}", part["sha256"]) and part["digest_scope"],
                    f"segment {segment}: missing digest")
            open_boxes = {tuple(box) for box in part["unresolved"]}
            for k, window in open_boxes:
                require(lo <= k <= hi and 0 <= window < len(WINDOWS),
                        f"segment {segment}: invalid unresolved box")
            require(part["excluded_windows"] == len(WINDOWS) * part["evaluated"] - len(open_boxes),
                    f"segment {segment}: inconsistent signed-box totals")
            unknown.extend((k, k) for k in sorted({k for k, _ in open_boxes}))
            unresolved.extend(sorted(open_boxes))
            evaluated += part["evaluated"]
            excluded += part["excluded_windows"]
            next_k = hi + 1
        if next_k <= last:
            unknown.append((next_k, last))

    merged = []
    for lo, hi in unknown:
        if merged and merged[-1][1] + 1 == lo:
            merged[-1][1] = hi
        else:
            merged.append([lo, hi])
    totals = {
        "evaluated_k": evaluated,
        "target_k": LAST - FIRST + 1,
        "excluded_signed_windows": excluded,
        "target_signed_windows": len(WINDOWS) * (LAST - FIRST + 1),
        "winding_ranges_without_full_exclusion": merged,
        "evaluated_unresolved_windows_k_sign_index": [list(box) for box in unresolved],
        "certified_height_ranges_open_closed": height_ranges(unknown, v),
    }
    return totals


def audit(certificate):
    definition, v = inputs()
    require(certificate["inputs"] == definition, "input mismatch")
    source = certificate["execution"]
    require(source["receipt_interval_overlap"] == runner_overlap(source), "runner overlap mismatch")
    recomputed = totals(certificate, v)
    require(certificate["totals"] == recomputed, "reported totals do not match receipts")
    return recomputed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--audit-only", action="store_true",
                      help="verify receipt coverage and replay endpoint counts")
    mode.add_argument("--segment", type=int, choices=range(1, SEGMENTS + 1),
                      help="numerically replay one complete assigned strip")
    args = parser.parse_args()
    require(flint.__version__ == "0.9.0" and flint.__FLINT_VERSION__ == "3.6.0",
            "use python-flint 0.9.0 with FLINT 3.6.0")
    certificate = json.loads(Path(__file__).with_suffix(".json").read_bytes())
    totals = audit(certificate)
    replayed = []
    if not args.audit_only:
        selected = (args.segment,) if args.segment else range(1, SEGMENTS + 1)
        for segment in selected:
            CORE["certify_range"](*bounds(segment))
            replayed.append(segment)
    print(json.dumps({"totals": totals, "replayed_segments": replayed},
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
