#!/usr/bin/env python3
"""Replay zero-based R533 branch 18 at depth 104."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import comb
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SHARED = HERE.parent / "depth-104-branches-16-17"
DEPTH101_SHA = "333fe80446c3ff325195cece5dbd08c746ee56f687f9bc3ec71403a96c6c9144"
BRANCH = 18
THRESHOLD = Fraction(196, 25)
FIELDS = (
    "original_words", "prior_closed_cell_exclusions", "prior_ratio_exclusions",
    "residual_words", "backward_through_row_18", "backward_after_row_18",
    "fixed_suffix_exclusions", "terminal_48bit_overlaps",
)


def digest(data):
    return sha256(data).hexdigest()


def slot(word):
    return int(word[:5].translate(str.maketrans("123", "012")), 3)


def partition(output, groups, profile, shared):
    lines = iter(output.decode("ascii").splitlines())
    counts, census, candidates = [], [], {}
    line = next(lines)
    for group in groups:
        key, part, marker, closed, *bins = line.split()
        assert (key, int(part), marker) == ("part", group, "cells") and slot(closed) == group
        bins = tuple(map(int, bins))
        assert len(bins) == 19 and all(n >= 0 for n in bins)
        census.append((line, bins))
        key, bid, *values = next(lines).split()
        assert (key, int(bid)) == ("branch", BRANCH) and len(values) == 10
        original, ratio, cell, residual, through, after, inlet, fixed, terminal, overlaps = map(int, values)
        assert min(map(int, values)) >= 0
        assert original == ratio + cell + residual
        assert residual == through + after + inlet + fixed + terminal + overlaps
        assert inlet == terminal == 0
        counts.append((original, cell, ratio, residual, through, after, fixed, overlaps))
        for _ in range(overlaps):
            key, bid, word, lo, hi = next(lines).split()
            assert (key, int(bid)) == ("candidate", BRANCH)
            assert word[:18] != closed and slot(word) == group and word not in candidates
            candidates[word] = (int(lo), int(hi))
        line = next(lines)
    assert line == f"complete {len(groups)}" and next(lines, None) is None
    count_bytes = "".join(" ".join(map(str, (group, *row)))+"\n"
                          for group, row in zip(groups, counts, strict=True)).encode()
    census_bytes = "".join(line+"\n" for line, _ in census).encode()
    shared["pinned"](count_bytes, profile["count_sha256"], "R538 per-group branch dispositions")
    shared["pinned"](census_bytes, profile["census_sha256"], "R534 inherited midpoint census")
    return dict(zip(FIELDS, map(sum, zip(*counts, strict=True)), strict=True)), census, candidates


def terminal_cases(chart, c, e, exact_j, scan_j, grid, coarse, expected, branch, depth101):
    assert coarse.keys() == expected.keys()
    results = []
    for word, (lo, hi) in coarse.items():
        case = expected[word]
        assert [lo, hi] == case["conditional_ratio_numerators_48"]
        assert lo <= scan_j[0] <= scan_j[1] <= hi
        free = branch["free_rows"]
        assert len(word) == 104 and set(word) <= set("123")
        assert word[free:] == branch["fixed_suffix"] and word[:free].count("3") == branch["free_row3_count"]
        assert chart.follow(word, 0) == 4
        ratio, state = chart.I.make(Fraction(3, 4)), (chart.ZERO,) * 3
        for row in word:
            gain, image, *_ = chart.row_data(row, ratio, state, c, e)
            ratio = ratio * gain
            state = tuple(chart.intersect(box, domain)
                          for box, domain in zip(image, chart.BROAD, strict=True))
        k, t, _ = state
        score = 4 * (1 + ratio).sq() * (1 - k) / ((1 + ratio.sq()) * (1 + t).sq())
        margin_r = Fraction(ratio.lo, grid) - exact_j[1]
        margin_h = THRESHOLD - Fraction(score.hi, grid)
        assert margin_r > Fraction(2089, 10**16)
        assert margin_h > Fraction(8616, 10**29)
        # The scan intersects cuts conditional on reaching J; this advance starts at the physical root.
        root_projection = depth101["on_scan_grid"](ratio)
        for box, key in ((ratio, "terminal_ratio_numerators_448"), (score, "score_numerators_448")):
            assert depth101["separation"](box.lo, box.hi, *map(int, case[key])) <= 0
        results.append({
            "word": word,
            "prefix_group": slot(word),
            "conditional_ratio_grid_48_numerators": [lo, hi],
            "unconditional_ratio_projected_to_grid_48": root_projection,
            "ratio_grid_448_numerators": [str(ratio.lo), str(ratio.hi)],
            "score_grid_448_numerators": [str(score.lo), str(score.hi)],
            "R_lower_minus_J_upper": str(margin_r),
            "196_over_25_minus_H_upper": str(margin_h),
        })
    return results


def check_cuts(branches, tight, reference, shared, depth101):
    shared["pinned"](branches, shared["APPROVED"]["branches"], "inherited branch input")
    shared["pinned"](tight, reference["cuts_sha256"], "R536 branch-18 matched cuts")
    lines = tight.splitlines()
    assert lines[:2] == [b"18 19", b"18 81"] and len(lines) == 2 + 27 * 82
    for line in lines[2:]:
        ends = tuple(map(int, line.split()))
        assert len(ends) == 8 and all(lo <= hi for lo, hi in zip(ends[::2], ends[1::2], strict=True))
    altered = lines[2].split()
    altered[0] = str(int(altered[0])-1).encode()
    lines[2] = b" ".join(altered)
    try:
        shared["pinned"](b"\n".join(lines)+b"\n", reference["cuts_sha256"], "one-quantum cut mutation")
    except ValueError:
        pass
    else:
        raise AssertionError("one-quantum cut mutation passed the pin")
    target_low, target_high = map(int, branches.splitlines()[1].split()[:2])
    separation = depth101["separation"]
    assert separation(target_low-1, target_low, target_low, target_high) == 0
    assert separation(target_low-2, target_low-1, target_low, target_high) == 1
    return target_low, target_high


def main():
    if not __debug__:
        raise RuntimeError("Evidence replay requires enabled assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gap", type=Path, help="landed #3794 report")
    parser.add_argument("finite", type=Path, help="landed #3795 report")
    parser.add_argument("--suppliers", type=Path, default=HERE.parent,
                        help="signed-endpoint directory with the landed depth-101 helper")
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--trace", type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--compact", action="store_true", help="compare optimized and UBSan scans of four prefix groups")
    modes.add_argument("--ubsan", action="store_true", help="compare optimized and UBSan scans of all 243 prefix groups")
    args = parser.parse_args()

    shared = run_path(str(SHARED / "replay.py"))
    pinned = shared["pinned"]
    gap = json.loads(pinned(args.gap.read_bytes(), shared["REPORTS"]["gap"], "gap report"))
    finite = json.loads(pinned(args.finite.read_bytes(), shared["REPORTS"]["finite"], "finite report"))
    for name, expected in shared["SUPPLIERS"].items():
        pinned((args.suppliers / name).read_bytes(), expected, name)
    depth101_path = args.suppliers / "depth-101/replay.py"
    pinned(depth101_path.read_bytes(), DEPTH101_SHA, "landed depth-101 helper")
    depth101 = run_path(str(depth101_path))
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(args.suppliers.resolve()))
    import signed_budget as chart

    grid = shared["GRID"]
    dyadic = shared["DYADIC"]
    decimal = shared["DECIMAL"]
    chart.configure_grid(grid)
    bounds, suffixes, count = shared["depth104_language"](gap, finite, chart)
    mirror = str.maketrans("12", "21")
    assert suffixes == sorted(word.translate(mirror) for word in depth101["signed_survivors"](gap, finite))
    ledger_j = tuple(Fraction(n, decimal) for n in gap["application_ratio_e105"])
    target = chart.I.make(*ledger_j)
    reference = json.loads((HERE / "reference.json").read_bytes())
    exact_j = tuple(map(Fraction, reference["exact_J"]))
    assert ledger_j[0] <= exact_j[0] <= exact_j[1] == ledger_j[1]
    ledger = gzip.decompress((SHARED / "inherited-branches.txt.gz").read_bytes())
    rows = [line.split() for line in ledger.decode("ascii").splitlines()[1::5]]
    branch = reference["branch"]
    assert rows[BRANCH][:3] == [str(branch["free_rows"]), str(branch["free_row3_count"]), branch["fixed_suffix"]]
    inherited_context = (SHARED / "inherited-context.txt").read_bytes()
    branches, tight = shared["scan_inputs"](chart, bounds, target, suffixes, count, ledger,
                                          (BRANCH,), inherited_context)
    scan_j = check_cuts(branches, tight, reference, shared, depth101)
    assert scan_j == depth101["on_scan_grid"](target)
    profile = reference["profiles"]["compact" if args.compact else "full"]
    chosen = tuple(profile["groups"]) if args.compact else ()
    groups = chosen or tuple(range(profile["groups"]))
    modes = (shared["OPTIMIZED"], shared["UBSAN"]) if args.compact or args.ubsan else (shared["OPTIMIZED"],)
    output = shared["scan_trace"](branches, tight, args.cxx, modes, chosen)
    counts, census, coarse = partition(output, groups, profile, shared)
    expected = {case["word"]: case for case in reference["terminal_cases"]}
    c = chart.I.make(1 - bounds[1], 1 - bounds[0])
    e = chart.I.make(bounds[0] / (2 - bounds[0]), bounds[1] / (2 - bounds[1]))
    cases = terminal_cases(chart, c, e, exact_j, scan_j, grid, coarse, expected, branch, depth101)
    assert counts["terminal_48bit_overlaps"] == len(cases) == 2
    result = {
        "depth": 104,
        "branch": branch,
        "physical_root": 0,
        "physical_terminal_tag": 4,
        "scope": "compact prefix groups" if args.compact else "entire zero-based R533 branch [18,19)",
        "closed_tau_bracket": list(map(str, bounds)),
        "exact_J": list(map(str, exact_j)),
        "outward_R533_J": list(map(str, ledger_j)),
        "scan_grid": dyadic,
        "scan_target_numerators": scan_j,
        "terminal_grid": str(grid),
        "strict_squared_score_threshold": str(THRESHOLD),
        "groups": list(groups) if args.compact else len(groups),
        "counts": counts,
        "terminal_cases": cases,
        "unresolved_in_scanned_groups": 0,
        "partition_sha256": digest(output),
        "cut_sha256": digest(tight),
        "compact_cut_tests": {
            "contexts": 27,
            "boxes_per_context": 82,
            "one_quantum_mutation_rejected": True,
            "closed_contact_retained_and_one_quantum_gap_separated": True,
        },
        "optimized_and_ubsan_byte_identical": len(modes) == 2,
    }
    if not args.compact:
        assert list(counts.values()) == reference["totals"]
        pending = reference["next_pending"]
        n, centers = map(int, rows[pending["id"]][:2])
        weights = [comb(n-18, centers-k) * 2**(n-18-centers+k)
                   if 0 <= centers-k <= n-18 else 0 for k in range(19)]
        assert sum(sum(bin_count * weight for bin_count, weight in zip(bins, weights, strict=True))
                   for _, bins in census) == pending["residual_words"]
        residual = shared["PRIOR_RESIDUAL"] - 4014984870 - counts["residual_words"]
        assert residual == pending["remaining_words_all_branches"]
        result["next_pending"] = pending
    if args.trace:
        args.trace.write_bytes(output)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
