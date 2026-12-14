#!/usr/bin/env python3
"""Replay the zero-based R533 depth-104 branch 19."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha1, sha256
import json
from math import comb
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SHARED = HERE.parent / "depth-104-branches-16-17"
PRIOR = HERE.parent / "depth-104-branch-18"
SUPPLIER_BLOB = "2dac8f513d5aada9c0a7a36faf30b9e9930d9a5f"
BRANCH, FREE, CENTERS, MIDPOINT = 19, 23, 10, 18
FIELDS = (
    "original", "inherited_ratio", "inherited_midpoint", "residual",
    "backward_through_row_18", "backward_after_row_18", "branch_inlet",
    "fixed_suffix", "terminal_48bit_separated", "terminal_48bit_overlaps",
)


def mass(length, centers):
    return comb(length, centers) * 2**(length-centers) if 0 <= centers <= length else 0


def parse_partition(trace, prior, groups):
    lines = iter(trace.decode("ascii").splitlines())
    midpoint_rows = [line for line in prior.decode("ascii").splitlines() if line.startswith("part ")]
    assert len(midpoint_rows) == 243
    counts = dict.fromkeys(FIELDS, 0)
    census = []
    for group in groups:
        midpoint = next(lines)
        assert midpoint == midpoint_rows[group]
        tag, index, marker, prefix, *bins = midpoint.split()
        assert (tag, int(index), marker) == ("part", group, "cells")
        assert len(prefix) == MIDPOINT and int(prefix[:5].translate(str.maketrans("123", "012")), 3) == group
        prefix_centers = prefix[:5].count("3")
        histogram = tuple(map(int, bins))
        assert len(histogram) == MIDPOINT+1
        for k, n in enumerate(histogram):
            assert 0 <= n <= mass(MIDPOINT-5, k-prefix_centers)
        residual = sum(n * mass(FREE-MIDPOINT, CENTERS-k) for k, n in enumerate(histogram))
        label, index, *numbers = next(lines).split()
        assert (label, int(index)) == ("branch", BRANCH)
        values = tuple(map(int, numbers))
        assert len(values) == len(FIELDS) and min(values) >= 0
        gross, ratio, cell, owned, early, late, inlet, fixed, terminal, overlaps = values
        assert gross == mass(FREE-5, CENTERS-prefix_centers)
        assert cell == mass(FREE-MIDPOINT, CENTERS-prefix.count("3"))
        assert owned == residual == gross-ratio-cell == early+late+inlet+fixed+terminal+overlaps
        assert inlet == terminal == overlaps == 0
        for field, value in zip(FIELDS, values, strict=True):
            counts[field] += value
        census.append(histogram)
    assert next(lines) == f"complete {len(groups)}" and next(lines, None) is None
    return counts, [sum(column) for column in zip(*census, strict=True)]


def main():
    if not __debug__:
        raise RuntimeError("Evidence replay requires enabled assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gap", type=Path, help="pinned landed #3794 report")
    parser.add_argument("finite", type=Path, help="pinned landed #3795 report")
    parser.add_argument("prior_trace", type=Path, help="pinned full native #3803 trace")
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--compact", action="store_true", help="compare optimized and UBSan scans of seven groups")
    parser.add_argument("--trace", type=Path, help="write the verified native trace")
    parser.add_argument("--inputs", type=Path, help="write verified scanner inputs to an existing directory")
    args = parser.parse_args()

    reference = json.loads((HERE / "reference.json").read_bytes())
    prior_reference = json.loads((PRIOR / "reference.json").read_bytes())
    supplier = SHARED / "replay.py"
    data = supplier.read_bytes()
    assert sha1(f"blob {len(data)}\0".encode() + data).hexdigest() == SUPPLIER_BLOB
    shared = run_path(str(supplier))
    pinned = shared["pinned"]
    assert reference["source_reports_sha256"] == shared["REPORTS"]
    assert reference["source_suppliers_sha256"] == shared["SUPPLIERS"]
    gap = json.loads(pinned(args.gap.read_bytes(), shared["REPORTS"]["gap"], "gap report"))
    finite = json.loads(pinned(args.finite.read_bytes(), shared["REPORTS"]["finite"], "finite report"))
    for name, expected in shared["SUPPLIERS"].items():
        pinned((HERE.parent / name).read_bytes(), expected, name)

    prior = pinned(args.prior_trace.read_bytes(), reference["source_partition_sha256"], "branch-18 trace")
    prior_driver = run_path(str(PRIOR / "replay.py"))
    all_groups = tuple(range(reference["prefix_groups"]))
    prior_counts, _, _ = prior_driver["partition"](prior, all_groups, prior_reference["profiles"]["full"], shared)
    assert list(prior_counts.values()) == prior_reference["totals"]

    sys.dont_write_bytecode = True
    sys.path.insert(0, str(HERE.parent))
    import signed_budget as chart

    chart.configure_grid(shared["GRID"])
    bounds, suffixes, count = shared["depth104_language"](gap, finite, chart)
    exact_j = tuple(map(Fraction, prior_reference["exact_J"]))
    ledger_j = tuple(Fraction(n, shared["DECIMAL"]) for n in gap["application_ratio_e105"])
    assert ledger_j[0] <= exact_j[0] <= exact_j[1] == ledger_j[1]
    for endpoints, field in ((bounds, "closed_tau_bracket"), (exact_j, "exact_J"), (ledger_j, "outward_R533_J")):
        assert list(map(str, endpoints)) == reference[field]
    target = chart.I.make(*ledger_j)
    ledger = gzip.decompress((SHARED / "inherited-branches.txt.gz").read_bytes())
    rows = [line.split() for line in ledger.decode("ascii").splitlines()[1::5]]
    assert rows[BRANCH] == [str(FREE), str(CENTERS), reference["fixed_suffix"], str(mass(FREE, CENTERS))]
    assert (reference["depth"], reference["zero_based_branch"], reference["free_rows"],
            reference["free_row3_count"]) == (shared["DEPTH"], BRANCH, FREE, CENTERS)
    assert (reference["physical_root"], reference["physical_terminal_tag"]) == (0, 4)
    assert reference["strict_score_threshold"] == "196/25"
    context = (SHARED / "inherited-context.txt").read_bytes()
    branches, tight = shared["scan_inputs"](chart, bounds, target, suffixes, count, ledger, (BRANCH,), context)
    assert shared["APPROVED"]["branches"] == reference["inherited_input_sha256"]
    assert shared["APPROVED"]["closed_cells"] == reference["closed_cells_sha256"]
    pinned(branches, reference["inherited_input_sha256"], "inherited scanner input")
    pinned(tight, reference["cuts_sha256"], "branch-19 cuts")
    cuts = tight.splitlines()
    assert cuts[:2] == [b"19 20", b"19 81"] and len(cuts) == 2 + 27*82
    for line in cuts[2:]:
        ends = tuple(map(int, line.split()))
        assert len(ends) == 8 and all(lo <= hi for lo, hi in zip(ends[::2], ends[1::2], strict=True))
    assert tuple(map(int, branches.splitlines()[1].split()[:2])) == shared["on_scan_grid"](target)

    groups = tuple(reference["compact_ubsan_groups"]) if args.compact else all_groups
    modes = (shared["OPTIMIZED"], shared["UBSAN"]) if args.compact else (shared["OPTIMIZED"],)
    trace = shared["scan_trace"](branches, tight, args.cxx, modes, groups if args.compact else ())
    digest_key = "compact_partition_sha256" if args.compact else "partition_sha256"
    pinned(trace, reference[digest_key], "branch-19 partition")
    counts, census = parse_partition(trace, prior, groups)
    summary = {key: reference[key] for key in (
        "depth", "physical_root", "physical_terminal_tag", "zero_based_branch", "fixed_suffix",
        "free_rows", "free_row3_count", "closed_tau_bracket", "exact_J", "outward_R533_J",
        "strict_score_threshold", "inherited_input_sha256", "closed_cells_sha256", "cuts_sha256",
        "source_partition_sha256", "source_reports_sha256",
    )}
    summary.update({
        "groups": list(groups) if args.compact else len(groups),
        "partition": counts,
        "partition_sha256": sha256(trace).hexdigest(),
        "unresolved_in_scanned_groups": counts["terminal_48bit_overlaps"],
        "optimized_and_ubsan_byte_identical": args.compact,
    })
    if not args.compact:
        pending = prior_reference["next_pending"]
        assert counts == reference["partition"]
        assert pending["id"] == BRANCH and pending["residual_words"] == counts["residual"]
        residual = 0
        for free, centers, _, _ in rows[BRANCH+1:]:
            free, centers = int(free), int(centers)
            assert free >= MIDPOINT
            residual += sum(n * mass(free-MIDPOINT, centers-k) for k, n in enumerate(census))
        assert residual == pending["remaining_words_all_branches"]-counts["residual"]
        assert residual == reference["remaining_in_R534_residual"]
        summary["new_excluded_in_R534_residual"] = counts["residual"]
        summary["remaining_in_R534_residual"] = residual
    if args.trace:
        args.trace.write_bytes(trace)
    if args.inputs:
        (args.inputs / "branches.in").write_bytes(branches)
        (args.inputs / "cuts19.in").write_bytes(tight)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
