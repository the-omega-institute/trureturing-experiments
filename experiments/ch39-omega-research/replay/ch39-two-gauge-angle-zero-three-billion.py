"""Audit and replay the two original signed Wilson windows through zeta height 3e9."""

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
PREVIOUS_FILE = HERE / "ch39-two-gauge-angle-zero-two-billion.json"
PREVIOUS_COMMIT = "d769e74ed4f6eb29da9813065f3da4a2ac2e2a1a"
PREVIOUS_SHA256 = "e33fe2e380ab7a268615ca69521e870655ba7af03041d151b983a0572584a429"
PREVIOUS = run_path(str(PREVIOUS_FILE.with_suffix(".py")))
BILLION = PREVIOUS["PREVIOUS"]
PREFIX = BILLION["PREFIX"]
require = PREVIOUS["require"]
count_guard = PREVIOUS["count_guard"]
clock = PREFIX["clock"]
box = BILLION["angle_ball"]
excludes_zero = PREFIX["excludes_zero"]

FIRST, LAST = 17_722_415, 26_583_621
HEIGHTS = (2_000_000_000, 3_000_000_000)
COUNTS = (5_913_731_665, 9_064_192_826)
DENOMINATOR = PREVIOUS["DENOMINATOR"]
RADIUS = PREVIOUS["RADIUS"]
WINDOWS = {
    f"{name}{sign}": (lo, hi)
    for name, (a, b) in PREVIOUS["WINDOWS"].items()
    for sign, lo, hi in (("-", -b, -a), ("+", a, b))
}
WINDOW_ORDER = tuple(sorted(WINDOWS, key=WINDOWS.get))
SEGMENTS, BLOCK, DYADIC = 32, 8192, 2**72
RECOVERED = (2, 7, 11, 18, 22, 24, 30)


def bounds(segment):
    length = LAST - FIRST + 1
    return (FIRST + (segment - 1) * length // SEGMENTS,
            FIRST + segment * length // SEGMENTS - 1)


def cover_inputs():
    raw = PREVIOUS_FILE.read_bytes()
    require(sha256(raw).hexdigest() == PREVIOUS_SHA256, "previous certificate bytes")
    previous, old_totals = PREVIOUS["audit"](json.loads(raw))
    require(previous["height_open_left_closed_right"][1] == HEIGHTS[0]
            and old_totals["full_inclusive_k"] == [0, FIRST - 1]
            and old_totals["full_positive_zeros_counted_with_multiplicity"] == COUNTS[0]
            and old_totals["window_zeros"] == 0 and old_totals["unresolved"] == [],
            "previous prefix does not join")
    ctx.prec, ctx.threads = 192, 1
    v = clock()
    radius = arb(RADIUS) / DENOMINATOR
    require(v > 0 and 0 < radius < arb(1) / 2, "unique integer winding")
    for height, k in zip(HEIGHTS, (FIRST - 1, LAST), strict=True):
        require(k + radius < height * v < k + 1 - radius, f"cutoff {height} outside window gaps")
    require(tuple(map(count_guard, HEIGHTS)) == COUNTS, "target count guards")
    return {
        "previous_commit": PREVIOUS_COMMIT,
        "previous_certificate_sha256": PREVIOUS_SHA256,
        "previous_excluded_signed_windows": old_totals["full_excluded_signed_boxes"],
        "height_open_left_closed_right": list(HEIGHTS),
        "count_probe_offset_power_of_two": -72,
        "cutoff_counts_with_multiplicity": list(COUNTS),
        "extension_ordinals_inclusive": [COUNTS[0] + 1, COUNTS[1]],
        "extension_zeros_counted_with_multiplicity": COUNTS[1] - COUNTS[0],
        "window_denominator_in_turns": DENOMINATOR,
        "signed_windows_numerators": {key: list(WINDOWS[key]) for key in WINDOW_ORDER},
        "extension_inclusive_k": [FIRST, LAST],
    }, v


def separator(v, k):
    if k in (FIRST - 1, LAST):
        height = HEIGHTS[0 if k == FIRST - 1 else 1]
        bracket = (height * DYADIC - 1, height * DYADIC + 1)
    else:
        cut = (k + arb(1) / 2) / v
        bracket = (int((cut * DYADIC).lower().floor().unique_fmpz()) - 1,
                   int((cut * DYADIC).upper().ceil().unique_fmpz()) + 1)
        lo, hi = (arb(q) / DYADIC for q in bracket)
        radius = arb(RADIUS) / DENOMINATOR
        require((k + radius) / v < lo < cut < hi < (k + 1 - radius) / v,
                f"separator between windings {k} and {k + 1}")
    observed = []
    for q in bracket:
        probe = arb(q) / DYADIC
        count = probe.zeta_nzeros()
        require(probe.is_exact() and count.is_exact() and count.unique_fmpz() is not None,
                f"non-exact count at separator {k}")
        observed.append(int(count.unique_fmpz()))
    require(observed[0] == observed[1], f"zero at separator {k}")
    return {"after_k": k, "probe_numerators": list(map(str, bracket)), "N": observed[0]}


def matches_sha(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value)


def audit_part(segment, first, last, part):
    number = last - first + 1
    require(part["inclusive_k"] == [first, last] and part["evaluated"] == number
            and matches_sha(part["sha256"]) and part["digest_scope"], f"segment {segment}: range and digest")
    if part["kind"] == "directed_arb_block":
        require(number <= BLOCK and 0 <= part["wide_split"] <= number
                and part["wide_pass"] + part["wide_split"] == number
                and matches_sha(part["atomic_source_sha256"]), f"segment {segment}: block counters")
        residual = set()
        for k, label, child in part["unresolved_subboxes"]:
            require(first <= k <= last and label in WINDOWS and 0 <= child < 8,
                    f"segment {segment}: unresolved subbox coordinate")
            residual.add((k, label))
        require(len(set(map(tuple, part["unresolved_subboxes"]))) == len(part["unresolved_subboxes"]),
                f"segment {segment}: duplicate subbox")
    else:
        require(part["kind"] in ("cli", "oracle_replacement", "native") and not part["unresolved_subboxes"],
                f"segment {segment}: terminal numerical receipt")
        residual = set()
    excluded = {label: number - sum(w == label for _, w in residual) for label in WINDOWS}
    require(part["excluded_by_window"] == excluded, f"segment {segment}: per-window accounting")
    return residual


def coverage(certificate, v):
    separators = [separator(v, FIRST - 1)] + [separator(v, bounds(s)[1]) for s in range(1, SEGMENTS + 1)]
    require([separators[0]["N"], separators[-1]["N"]] == list(COUNTS), "splice counts")
    require(certificate["separators"] == separators, "recorded separator probes or counts")
    require(len(certificate["segments"]) == SEGMENTS, "segment count")
    gaps, exclusions = [], {label: 0 for label in WINDOWS}
    previous_k = FIRST - 1
    for segment, row in enumerate(certificate["segments"], 1):
        first, last = bounds(segment)
        start_count, stop_count = (item["N"] for item in separators[segment - 1:segment + 1])
        require(first == previous_k + 1 and row["segment"] == segment and row["inclusive_k"] == [first, last]
                and start_count < stop_count and row["ordinals_inclusive"] == [start_count + 1, stop_count]
                and row["signed_windows_match_public"],
                f"segment {segment}: winding or multiplicity splice")
        next_k = first
        for part in row["parts"]:
            lo, hi = part["inclusive_k"]
            require(lo == next_k and lo <= hi <= last, f"segment {segment}: gap or overlap")
            require((part["kind"] == "directed_arb_block") == (segment in RECOVERED),
                    f"segment {segment}: unexpected computation source")
            gaps.extend(audit_part(segment, lo, hi, part))
            for label, count in part["excluded_by_window"].items():
                exclusions[label] += count
            next_k = hi + 1
        require(next_k == last + 1, f"segment {segment}: missing range")
        previous_k = last
    require(previous_k == LAST, "final winding")
    first_gap = min(gaps, key=lambda item: (item[0], -WINDOWS[item[1]][1]), default=None)
    if first_gap:
        k, label = first_gap
        left = (k - arb(WINDOWS[label][1]) / DENOMINATOR) / v
        height_cut = int(left.floor().unique_fmpz())
        count_cut = count_guard(height_cut)
    else:
        height_cut, count_cut = HEIGHTS[1], COUNTS[1]
    previous = certificate["inputs"]["previous_excluded_signed_windows"]
    return {
        "extension_excluded_by_signed_window": exclusions,
        "extension_excluded_signed_windows": sum(exclusions.values()),
        "all_excluded_signed_windows_through_target": previous + sum(exclusions.values()),
        "first_unresolved_window": list(first_gap) if first_gap else None,
        "unresolved_signed_windows": len(gaps),
        "continuous_integer_height_cutoff": height_cut,
        "continuous_positive_zeros_counted_with_multiplicity": count_cut,
        "window_zeros_through_continuous_cutoff": 0,
    }


def runners(records):
    runs = records["official_cli"]
    require(records["all_workers_waited"] and not records["interrupted"] and len(runs) == 30,
            "unfinished CLI runner batch")
    require(len({r["flight_id"] for r in runs}) == 30
            and {r["segment"] for r in runs} == set(range(1, 33)) - {3, 21}, "runner identities")
    for r in runs:
        require(r["same_worktree"] and r["runner_exit"] == r["carrier_exit"] == 0
                and r["sentinel_present"] and r["terminal_status"] == "COMPLETE"
                and matches_sha(r["status_sha256"]) and matches_sha(r["envelope_sha256"]),
                f"runner {r['segment']}: terminal receipt")
    start = max(r["started_at"] for r in runs)
    stop = min(r["finished_at"] for r in runs)
    duration = (datetime.fromisoformat(stop) - datetime.fromisoformat(start)).total_seconds()
    require(matches_sha(records["report_sha256"]) and duration > 0
            and records["runner_overlap"] == [start, stop, int(duration)],
            "common CLI runner lifetime")
    replacements = records["replacements"]
    third = replacements["3"]["numeric_cli_replacement"]
    native = replacements["21"]
    require(third["terminal_status"] == "COMPLETE" and third["carrier_exit"] == 0
            and third["segment"] == 3 and third["same_worktree"] and third["sentinel_present"],
            "segment 3 replacement receipt")
    require(native["wide_pass"] + native["wide_split"] == bounds(21)[1] - bounds(21)[0] + 1
            and all(matches_sha(native[name]) for name in
                    ("original_result_sha256", "exit_event_sha256", "parent_receipt_sha256")),
            "segment 21 numerical receipt")


def audit(certificate):
    inputs, v = cover_inputs()
    require(certificate["inputs"] == inputs, "fixed inputs")
    runners(certificate["runner_evidence"])
    recovery = certificate["directed_recovery"]
    require(recovery["block_k"] == BLOCK
            and sha256(recovery["original_core_program"].encode()).hexdigest() == recovery["original_core_sha256"],
            "directed recovery provenance")
    for row in certificate["segments"]:
        source = row["original_program"]
        if source.get("embedded_python"):
            require(sha256(source["embedded_python"].encode()).hexdigest() == source["sha256"],
                    f"segment {row['segment']}: original program digest")
        if source.get("public_git_source"):
            public_kernel = HERE / "ch39-two-gauge-angle-zero-prefix.py"
            require(sha256(public_kernel.read_bytes()).hexdigest() == source["sha256"],
                    f"segment {row['segment']}: public program digest")
        for height, count in row["original_boundary_counts"].get("integer_height_and_N", []):
            require(count_guard(height) == count, f"segment {row['segment']}: original integer count")
    actual = coverage(certificate, v)
    native = certificate["runner_evidence"]["replacements"]["21"]
    require(native["endpoint_counts_with_multiplicity"] == [row["N"] for row in certificate["separators"][20:22]]
            and native["excluded_by_window"] == [bounds(21)[1] - bounds(21)[0] + 1] * 4,
            "segment 21 counts")
    require(certificate["totals"] == actual, "derived totals")
    return actual


def replay_block(first, last):
    PREFIX["set_context"]()
    bits = ctx.prec
    v = clock()
    wide = box(-RADIUS, RADIUS)
    narrow = {label: box(*WINDOWS[label]) for label in WINDOW_ORDER}
    split = 0
    transcript = sha256()
    unresolved = []
    for k in range(first, last + 1):
        if excludes_zero(k, wide, v):
            continue
        split += 1
        transcript.update(f"{k}\n".encode("ascii"))
        for label, offset in narrow.items():
            if excludes_zero(k, offset, v):
                continue
            a, b = WINDOWS[label]
            try:
                ctx.prec = 224
                precise_v = clock()
                for child in range(8):
                    sub = box(8 * a + child * (b - a), 8 * a + (child + 1) * (b - a), 8 * DENOMINATOR)
                    if not excludes_zero(k, sub, precise_v):
                        unresolved.append([k, label, child])
            finally:
                ctx.prec = bits
    return split, transcript.hexdigest(), unresolved


def verify_block(part):
    lo, hi = part["inclusive_k"]
    replayed = replay_block(lo, hi)
    recorded = part["wide_split"], part["sha256"], part["unresolved_subboxes"]
    require(replayed == recorded, f"directed block {lo}..{hi}: numerical replay disagrees")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--audit-only", action="store_true", help="recompute counts and verify receipt coverage")
    mode.add_argument("--segment", type=int, choices=range(1, SEGMENTS + 1), help="numerically replay a full segment")
    mode.add_argument("--block", type=int, metavar="FIRST_K", help="replay one directed block and verify its digest")
    args = parser.parse_args()
    require((flint.__version__, flint.__FLINT_VERSION__) == ("0.9.0", "3.6.0"), "python-flint 0.9.0 / FLINT 3.6.0")
    certificate = json.loads(Path(__file__).with_suffix(".json").read_bytes())
    totals = audit(certificate)
    replayed = []
    if not args.audit_only:
        for row in certificate["segments"]:
            segment = row["segment"]
            if args.segment is not None and args.segment != segment:
                continue
            if args.block is not None:
                parts = [part for part in row["parts"] if part["kind"] == "directed_arb_block"
                         and part["inclusive_k"][0] == args.block]
                for part in parts:
                    verify_block(part)
                    replayed.append(part["inclusive_k"])
                continue
            if segment in RECOVERED:
                for part in row["parts"]:
                    verify_block(part)
            else:
                BILLION["certify_range"](*row["inclusive_k"])
            replayed.append(row["inclusive_k"])
        require(replayed, "no directed block at the requested first winding")
    print(json.dumps({"audited_totals": totals, "replayed_inclusive_ranges": replayed},
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
