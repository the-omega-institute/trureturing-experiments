#!/usr/bin/env python3
"""Replay the two frozen natural CKM kernels after their actual calibration zeros."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import flint
from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
INPUT_COMMIT = "9ff70a2da119e9c95b06c1204c4a1255dffbf408"
FIRST_RETURN = "ch39-frozen-natural-coherent-kernel-first-return"
FIRST_RETURN_PINS = {
    ".py": "1ef10fe0d16ec437b4282b06652459f7d82e8464aed4e35d821cb0eb457c5d45",
    ".json": "188c9b591d76d0cb4a6cd422772617c03e8b6a0be9b8e5f4e249fcbe3e61e434",
}
NATURAL = "ch39-natural-coherent-two-prime-five-zeros"
HEIGHT_CAP = 10**10
ORDINAL_CAP = 32130158315
LAST_K = 88612071
SHARDS = 15
CALIBRATIONS = (9246927185, 17407131733)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def load_inputs():
    ctx.prec, ctx.threads = 192, 1
    for suffix, expected in FIRST_RETURN_PINS.items():
        require(digest(ROOT / (FIRST_RETURN + suffix)) == expected, FIRST_RETURN + suffix)
    old = run_path(str(ROOT / (FIRST_RETURN + ".py")))
    previous = json.loads((ROOT / (FIRST_RETURN + ".json")).read_bytes())
    arc_path = ROOT / (old["ARCS"] + ".json")
    require(digest(arc_path) == old["ARC_DIGEST"], arc_path.name)
    arcs = json.loads(arc_path.read_bytes())
    arc_source = ROOT / (old["ARCS"] + ".py")
    require(digest(arc_source) == arcs["source_sha256"], arc_source.name)
    arc = run_path(str(arc_source))
    natural = run_path(str(arc["source"](NATURAL + ".py")))
    prior = json.loads(arc["source"](NATURAL + ".json").read_bytes())
    pdg = natural["source"](*natural["SOURCES"][1])["matrix"]
    require(digest(ROOT / old["WORDS"]) == old["WORD_DIGEST"], old["WORDS"])
    words = run_path(str(ROOT / old["WORDS"]))
    return old, previous, arcs, arc, natural, prior, pdg, words


def isolate(zero, box, bits, words):
    ticks = zero.get("height_ticks_2pow90")
    if ticks is None:
        return None
    lower, upper = box["height_ticks_2pow90"]
    # A unit-count box already brackets the ordinal. For multiple counts,
    # test a strict bracket around the individual Arb zero enclosure.
    if box["multiplicity"] != 1:
        lower, upper = ticks[0] - 1, ticks[1] + 1
    if not lower < ticks[0] <= ticks[1] < upper:
        return None
    endpoints = [arb((tick, -bits)) for tick in (lower, upper)]
    try:
        with ctx.workprec(256):
            counts = [words["count_at"](end) for end in endpoints]
            signs = [words["hardy_sign"](end) for end in endpoints]
    except ArithmeticError:
        return None
    n = zero["ordinal"]
    if counts == [n - 1, n] and signs[0] == -signs[1]:
        return {"height_ticks_2pow90": [lower, upper], "counts": counts, "hardy_signs": signs}
    return None


def read_with_uncertainty(read_zero, grid_bounds, bits):
    def read(n, height, k, sign, model, cap, angles, boxes, speed, role):
        try:
            return read_zero(n, height, k, sign, model, cap, angles, boxes, speed, role)
        except (ArithmeticError, ValueError, ZeroDivisionError):
            return {"ordinal": n, "k": k, "d_sign": sign, "role": role,
                    "height_ticks_2pow90": grid_bounds(height, height, 2**bits),
                    "state": "unresolved", "reason": "indeterminate_readout"}
    return read


def run_segment(task):
    n0, shard = task
    old, previous, arcs, arc, natural, prior, pdg, words = load_inputs()
    case = next(row for row in old["CASES"] if row[0] == n0)
    _, _, first, _, window, gauge_scale = case
    model_arc = next(row for row in arcs["cases"] if row["ordinal"] == n0)
    previous_case = next(row for row in previous["cases"] if row["calibration_ordinal"] == n0)
    record = next(row for row in prior["ordinals"] if row["ordinal"] == n0)
    pair = model_arc["pair"]
    candidate = next(row for row in record["component_survivors"] if [row["p"], row["q"]] == pair)
    calibration, brackets = arc["refine_height"](n0, record["zero"], words["hardy_sign"])
    require([list(end) for end in brackets] == model_arc["refined_height_dyadic"], "calibration bracket")
    a, b, k00, k01, k11, frequency, _, _ = arc["reconstruct"](
        *pair, calibration, candidate, natural["eliminated_angles"], pdg)
    flavor = arc["Flavor"](a, b, k00, k01, k11, prior["angles_closed"])
    kernel = {name: list(arc["outward"](value)) for name, value in zip(
        ("K00", "Re_K01", "Im_K01", "K11", "det_K"),
        (k00, k01.real, k01.imag, k11, flavor.det), strict=True)}
    require(kernel == model_arc["fixed_kernel"] and flavor.det > 0 and k00 > 0, "fixed positive kernel")
    require(candidate["free_coordinates"] == model_arc["free_theta23_theta13"], "free coordinates")
    model = {"frequency": frequency, "rational": arc["rational"], "flavor": flavor,
             "outer": model_arc["outer_arc_rational_t"]}
    boxes = [tuple(map(arc["rational"], band)) for band in (*prior["angles_closed"], arc["RHO"])]
    low, high = map(arc["rational"], window)
    angles = {-1: (-high, -low), 1: (low, high)}
    speed = words["geometry"]()[1]
    require(0 < speed and 0 < low < high < arb("0.5"), "signed angle windows")
    bits = old["HEIGHT_BITS"]
    grid = old["grid_bounds"]
    limit = arb(HEIGHT_CAP)
    require(words["count_at"](limit) == ORDINAL_CAP, "strictly nonzero exact height cutoff and full-strip count")
    boundary = {
        "calibration_winding": first,
        "previous_k_upper_height_ticks_2pow90": grid((first - 1 + high) / speed, (first - 1 + high) / speed, 2**bits),
        "last_k": LAST_K,
        "last_k_upper_height_ticks_2pow90": grid((LAST_K + high) / speed, (LAST_K + high) / speed, 2**bits),
        "next_k_lower_height_ticks_2pow90": grid((LAST_K + 1 - high) / speed, (LAST_K + 1 - high) / speed, 2**bits),
    }
    require(old["integer"]((speed * calibration + arb("0.5")).floor()) == first, "calibration winding")
    require((first - 1 + high) / speed < calibration, "every preceding winding lies below calibration")
    require((LAST_K + high) / speed < limit < (LAST_K + 1 - high) / speed, "inclusive height and winding cutoff")

    control = old["read_zero"](n0, calibration, first, -1, model, ORDINAL_CAP, angles, boxes, speed, "calibration")
    require(json.loads(json.dumps(control)) == previous_case["published_gauge_flow_controls"][0],
            "same calibration positive control as the pinned first-return result")
    start = first + (LAST_K + 1 - first) * (shard - 1) // SHARDS
    stop = first + (LAST_K + 1 - first) * shard // SHARDS - 1
    # Use the published closed-word sieve and dyadic box coverage verbatim.
    old["certify_box"].__globals__["read_zero"] = read_with_uncertainty(old["read_zero"], grid, bits)
    segment = old["scan"](start, stop, model, ORDINAL_CAP, angles, boxes, speed, words,
                          {n0: (calibration, "calibration")})
    unresolved = [box for box in segment["unresolved"] if box["state"] == "unresolved_count"]
    for box in segment["occupied_boxes"]:
        for zero in box["zeros"]:
            n = zero["ordinal"]
            certificate = isolate(zero, box, bits, words)
            zero["zero_certificate"] = certificate
            if not n0 < n <= ORDINAL_CAP:
                zero["sample_state"] = "outside_sample_ordinals"
            elif certificate is None or zero["state"] == "unresolved":
                zero["sample_state"] = "unresolved"
                unresolved.append(zero)
            else:
                zero["sample_state"] = zero["state"]
    segment["shard"] = shard
    segment["unresolved"] = unresolved
    return {"calibration_ordinal": n0, "pair": pair, "log_gauge_scale": gauge_scale,
            "sample_ordinals_inclusive": [n0 + 1, ORDINAL_CAP],
            "abs_d_turns_closed": window, "outer_arc_rational_t": model["outer"],
            "fixed_kernel": kernel, "fixed_kernel_report_denominator": 10**17,
            "free_theta23_theta13": model_arc["free_theta23_theta13"],
            "calibration_positive_control": control, "boundary": boundary, "segment": segment,
            "angles_closed": prior["angles_closed"], "rho_closed": arcs["rho_box"]}


def merge_segments(rows):
    common = {key: value for key, value in rows[0].items() if key != "segment"}
    require(all(row == (common | {"segment": row["segment"]}) for row in rows), "consistent fixed inputs")
    segments = [row["segment"] for row in rows]
    intervals = [s["k_inclusive"] for s in segments]
    for segment, interval in zip(segments, intervals, strict=True):
        require([b["d_sign"] for b in segment["branches"]] == [-1, 1]
                and all(b["k_inclusive"] == interval for b in segment["branches"]),
                "both signs on each complete interval")
    full = (len(segments) == SHARDS and intervals[0][0] == common["boundary"]["calibration_winding"]
            and intervals[-1][1] == LAST_K
            and all(a[1] + 1 == b[0] for a, b in zip(intervals, intervals[1:])))
    require(len(segments) != SHARDS or full, "gap-free closed partition")
    zeros = [z for s in segments for b in s["occupied_boxes"] for z in b["zeros"]]
    control = common["calibration_ordinal"]
    if full:
        require(sum(z["ordinal"] == control and z["zero_certificate"] is not None for z in zeros) == 1,
                "calibration recovered with actual ordinal and full-strip multiplicity")
    hits = [z for z in zeros if z["sample_state"] == "hit"]
    unresolved = [z for s in segments for z in s["unresolved"]]
    counts = Counter()
    for segment in segments:
        for branch in segment["branches"]:
            counts.update(branch["classifications"])
    return common | {"segments": segments,
                     "signed_windings_tested": 2 * sum(hi - lo + 1 for lo, hi in intervals),
                     "candidate_box_classifications": dict(sorted(counts.items())),
                     "word_candidates": sum(counts.values()), "actual_hits": hits,
                     "distinct_occupied_ordinals": sorted({z["ordinal"] for z in zeros}),
                     "unresolved": unresolved, "full_winding_coverage": full,
                     "joint_exclusion_certified_under_critical_line_input": full and not hits and not unresolved}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ordinal", type=int, choices=CALIBRATIONS)
    parser.add_argument("--shard", type=int, choices=range(1, SHARDS + 1))
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    if args.jobs < 1 or (args.shard is not None and args.ordinal is None):
        parser.error("requires positive --jobs and --ordinal with --shard")
    tasks = [(n, i) for n in CALIBRATIONS for i in range(1, SHARDS + 1)
             if args.ordinal in (None, n) and args.shard in (None, i)]
    if args.jobs == 1:
        rows = list(map(run_segment, tasks))
    else:
        with ProcessPoolExecutor(min(args.jobs, len(tasks))) as workers:
            rows = list(workers.map(run_segment, tasks))
    cases = [merge_segments([r for r in rows if r["calibration_ordinal"] == n])
             for n in CALIBRATIONS if args.ordinal in (None, n)]
    print(json.dumps({"input_commit": INPUT_COMMIT, "source_sha256": digest(Path(__file__)),
                      "python_flint": flint.__version__, "flint": flint.__FLINT_VERSION__,
                      "setup_precision_bits": 192, "height_bits": 90,
                      "height_cap_inclusive": HEIGHT_CAP, "full_strip_count_at_cap": ORDINAL_CAP,
                      "critical_line_input": "D5/S3/Zeros/GRH.riemannHypothesis",
                      "cases": cases}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
