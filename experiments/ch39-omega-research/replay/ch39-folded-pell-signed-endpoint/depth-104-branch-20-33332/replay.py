#!/usr/bin/env python3
"""Verify the approved branch-20 group-241 evidence against Experiments #3816."""
import argparse
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from math import comb
import os
from pathlib import Path
from runpy import run_path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))
from terminal import screen

EVIDENCE = HERE / "evidence"
SIGNED = Path("experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint")
NEIGHBOR = "depth-104-branch-20-33333"
SHARED = "depth-104-branches-16-17"
BRANCH, GROUP, PREFIX = 20, 241, "33332"
MIDPOINT, FREE, THREES = 18, 24, 11
BASE = "056f6100ffcb33c921b6ca8aaf58a55e7a1c6532"
SCANNER_BASE = "f1d291adc2811c703698bb77e4469271ffab729f"
NEIGHBOR_REFERENCE_HASH = "d033378d2a8e295978750667bbef53fa6ed7aa574629db96d1b5b6c670b72b94"
GROUP241_RECEIPT_HASH = "c8e8df9df9d0433234f59d203a324d31f3b3801eba6354599f454ab25c8e127d"
AUDIT_HASH = "d7a8782516ac66e49e891bef964bbc9d852a2c0701935aea83645b301600c166"
RECEIPT_HASH = "1cedf330e7639355111a40288aa8250a9424908fe11df3f1252214d816c8b58f"
FIELDS = ("gross", "inherited_ratio", "inherited_midpoint", "R534_residual",
          "backward_through_row_18", "backward_after_row_18", "branch_inlet",
          "fixed_suffix", "terminal_48bit_separated", "terminal_48bit_overlaps")


def digest(data):
    return sha256(data).hexdigest()


def pinned(path, expected, *, compressed=False):
    data = path.read_bytes()
    if compressed:
        data = decompress(data)
    if digest(data) != expected:
        raise ValueError(f"Digest mismatch for {path}")
    return data


def mass(n, k):
    return comb(n, k) * 2**(n-k) if 0 <= k <= n else 0


def replace_once(source, old, new):
    assert source.count(old) == 1, old
    return source.replace(old, new, 1)


def sources(native, pins):
    landed = pinned(native / SHARED / "scan.cpp", pins["shared_scan.cpp"])
    scanner = replace_once(
        landed, b"(tighter.from == 19 && tighter.to == 20)))",
        b"(tighter.from == 19 && tighter.to == 20) ||\n"
        b"                        (tighter.from == 20 && tighter.to == 21)))")
    audit = pinned(native / NEIGHBOR / "audit20.cpp", AUDIT_HASH)
    audit = replace_once(audit, b"group = 242", b"group = 241")
    audit = replace_once(audit, b'fixed_prefix = "33333"', b'fixed_prefix = "33332"')
    audit = replace_once(audit, b'assert(closed == "333331111111111111")',
                         b'assert(closed == "333321111111111111")')
    audit = replace_once(audit, b"for (unsigned i = 0; i <= group; ++i)\n        assert(cells >> closed);",
                         b"std::array<std::string, parts> all_closed;\n"
                         b"    for (auto& entry : all_closed)\n        assert(cells >> entry);\n"
                         b"    closed = all_closed[group];")
    return scanner, audit, landed.split(b"struct Audit {", 1)[0]


def compile_and_run(work, cxx, source, flags, extra):
    executable = work / Path(source).stem
    env = dict(os.environ, TMPDIR=str(work))
    subprocess.run([cxx, "-std=c++20", "-Wall", "-Wextra", "-Werror", "-UNDEBUG",
                    *flags, str(work / source), "-o", str(executable)], check=True, env=env)
    return subprocess.check_output(
        [executable, work / "closed-cells.txt", work / "cuts.in", *extra],
        input=(work / "branches.in").read_bytes(), env=env)


def build_inputs(native, neighbor, previous):
    pins = neighbor["sha256"]
    supplier_path = native / SHARED / "replay.py"
    pinned(supplier_path, pins["shared_replay.py"])
    supplier = run_path(str(supplier_path))
    for name, expected in supplier["SUPPLIERS"].items():
        pinned(native / name, expected)
    sys.path.insert(0, str(native))
    import signed_budget as chart

    chart.configure_grid(supplier["GRID"])
    assert previous["source_reports_sha256"] == supplier["REPORTS"]
    assert previous["source_suppliers_sha256"] == supplier["SUPPLIERS"]
    reports = {
        name: json.loads(pinned(EVIDENCE / filename, supplier["REPORTS"][name], compressed=True))
        for name, filename in (("gap", "tight-gap-3794.json.gz"),
                               ("finite", "finite-100-3795.json.gz"))
    }
    tau, tails, word_count = supplier["depth104_language"](reports["gap"], reports["finite"], chart)
    scope = neighbor["scope"]
    assert list(map(str, tau)) == scope["closed_tau_bracket"]
    exact_j = tuple(map(Q, scope["exact_J"]))
    outward_j = tuple(Q(n, supplier["DECIMAL"]) for n in reports["gap"]["application_ratio_e105"])
    assert list(map(str, outward_j)) == scope["outward_R533_J"]
    center = Q("1.00155661247005355152590421080527037820301919654065")
    pad = 1 + 2*(Q("4.627e-29") + Q("3.4e-42"))
    assert exact_j == (center / pad, center * pad)
    assert outward_j[0] <= exact_j[0] <= exact_j[1] <= outward_j[1]
    target = chart.I.make(*outward_j)
    context = (native / SHARED / "inherited-context.txt").read_bytes()
    ledger = decompress((native / SHARED / "inherited-branches.txt.gz").read_bytes())
    inputs = supplier["scan_inputs"](chart, tau, target, tails, word_count, ledger, (BRANCH,), context)
    branches, cuts = inputs
    assert digest(branches) == supplier["APPROVED"]["branches"] == previous["inherited_input_sha256"]
    assert digest(cuts) == pins["cuts20.in"]
    assert len(cuts.splitlines()) == 2 + 27 * 81
    records = [(int(n), int(k), word, int(gross)) for n, k, word, gross in
               (line.split() for line in ledger.decode("ascii").splitlines()[1::5])]
    reversals = sorted(word[::-1] for _, _, word, _ in records)
    assert len(reversals) == 7068
    assert all(not b.startswith(a) for a, b in zip(reversals, reversals[1:]))
    suffix = scope["fixed_suffix"]
    assert records[BRANCH] == (FREE, THREES, suffix, mass(FREE, THREES))
    assert len(suffix) == 80 and suffix.count("3") == 24
    assert int(PREFIX.translate(str.maketrans("123", "012")), 3) == GROUP
    assert (scope["prefix_group_zero_based"], scope["fixed_prefix"]) == (242, "33333")
    assert (scope["physical_root"], scope["physical_terminal_tag"], scope["depth"]) == (0, 4, 104)
    assert list(chart.native["SEED"]) == scope["sheet_vector"]
    assert sum(v*v for v in scope["sheet_vector"]) == scope["sheet_denominator"]
    reachable = {0}
    for _ in range(30):
        reachable = {child for tag in reachable for child in chart.native["TRANSITIONS"][tag]}
    destinations = {tag: chart.follow(suffix[-74:], tag) for tag in sorted(reachable)}
    assert set(destinations.values()) == {4}
    assert supplier["APPROVED"]["closed_cells"] == previous["closed_cells_sha256"]
    closed = pinned(native / SHARED / "closed-cells.txt", previous["closed_cells_sha256"])
    return inputs, closed, records, chart, tau, exact_j, destinations


def parse_scan(data, prior_census, closed, suffix, chart):
    part, branch, *candidates, last = data.decode("ascii").splitlines()
    assert last == "complete 1" and part == prior_census[GROUP]
    kind, label, marker, midpoint, *bins = part.split()
    assert (kind, int(label), marker) == ("part", GROUP, "cells")
    assert midpoint == closed[GROUP] and midpoint.startswith(PREFIX)
    bins = list(map(int, bins))
    weights = [mass(FREE-MIDPOINT, THREES-b) for b in range(MIDPOINT+1)]
    assert all(0 <= v <= mass(MIDPOINT-5, b-PREFIX.count("3")) - (b == midpoint.count("3"))
               for b, v in enumerate(bins))
    kind, label, *counts = branch.split()
    assert (kind, int(label)) == ("branch", BRANCH)
    tally = dict(zip(FIELDS, map(int, counts), strict=True))
    assert all(v >= 0 for v in tally.values())
    assert tally["gross"] == mass(FREE-5, THREES-PREFIX.count("3"))
    assert tally["inherited_midpoint"] == weights[midpoint.count("3")]
    assert tally["R534_residual"] == sum(a*b for a, b in zip(bins, weights, strict=True))
    assert tally["gross"] == sum(tally[field] for field in FIELDS[1:4])
    assert tally["R534_residual"] == sum(tally[field] for field in FIELDS[4:])
    assert len(candidates) == tally["terminal_48bit_overlaps"]
    unique = {}
    for line in candidates:
        key, label, word, lo, hi = line.split()
        assert (key, int(label)) == ("candidate", BRANCH)
        assert len(word) == 104 and set(word) <= set("123") and word.count("3") == 35
        assert word.startswith(PREFIX) and word.endswith(suffix)
        assert word[:MIDPOINT] != midpoint and word not in unique
        assert chart.follow(word) == 4 and int(lo) <= int(hi)
        unique[word] = [int(lo), int(hi)]
    return tally, bins, weights, unique


def check_audit(trace, tally, bins):
    rows = {key: list(map(int, values)) for key, *values in
            (line.split() for line in trace.decode("ascii").splitlines())}
    assert rows["inherited_histogram"] == bins
    assert rows["ownership"] == [tally[key] for key in FIELDS[:4]]
    assert sum(rows["inherited_ratio_by_depth"]) == tally["inherited_ratio"]
    gross = rows["new_cover_gross_by_depth"]
    owned = rows["new_cover_owned_by_depth"]
    assert len(gross) == len(owned) == 25
    assert all(0 <= s <= g for s, g in zip(owned, gross, strict=True))
    assert sum(owned[:19]) == tally["backward_through_row_18"]
    assert sum(owned[19:]) == tally["backward_after_row_18"]
    assert gross[19:] == owned[19:]
    suffix = rows["suffix_owned_by_offset"]
    assert len(suffix) == 80 and suffix == rows["suffix_gross_by_offset"]
    assert sum(suffix) == tally["fixed_suffix"]
    assert rows["suffix_failure_coordinate_masks"] == [0, sum(suffix)] + [0]*14
    assert rows["terminal"] == [0, 0, 0, 0]
    assert tally["branch_inlet"] == tally["terminal_48bit_separated"] == 0
    assert sum(gross) + sum(suffix) == tally["gross"]
    assert sum(i*n for i, n in enumerate(suffix)) == rows["work"][1]
    return rows


def main():
    if not __debug__:
        raise RuntimeError("Evidence replay requires enabled assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=HERE.parents[4],
                        help=f"Experiments source tree with the certificate from {BASE}")
    parser.add_argument("--rerun-scanner", action="store_true",
                        help="reproduce the three archived traces using GNU C++20 and UBSan")
    parser.add_argument("--cxx", default="g++")
    args = parser.parse_args()
    native = args.base.resolve() / SIGNED
    neighbor = json.loads(pinned(native / NEIGHBOR / "reference.json", NEIGHBOR_REFERENCE_HASH))
    pins = neighbor["sha256"]
    assert neighbor["landed_commit"] == SCANNER_BASE
    previous = json.loads(pinned(native / "depth-104-branch-19/reference.json",
                                 pins["branch19_reference.json"]))
    assert previous["zero_based_branch"] == 19 and previous["remaining_in_branch_19"] == 0
    (branches, cuts), closed, records, chart, tau, exact_j, destinations = build_inputs(
        native, neighbor, previous)
    scope = neighbor["scope"] | {"prefix_group_zero_based": GROUP, "fixed_prefix": PREFIX,
                                 "middle_rows": FREE-len(PREFIX), "middle_row3_count": THREES-PREFIX.count("3")}
    previous_trace = pinned(EVIDENCE / "branch18.trace", previous["source_partition_sha256"])
    old_lines = previous_trace.decode("ascii").splitlines()
    old_census = [line for line in old_lines if line.startswith("part ")]
    assert len(old_census) == 243 and old_lines[-1] == "complete 243"
    assert all(row.split()[:4] == ["part", str(i), "cells", midpoint]
               for i, (row, midpoint) in enumerate(zip(old_census, closed.decode().splitlines(), strict=True)))
    scanner, audit, kernel = sources(native, pins)
    assert digest(kernel) == pins["scanner-kernel.hpp"]
    expected_receipt = pinned(EVIDENCE / "receipt.json", GROUP241_RECEIPT_HASH)
    approved = json.loads(expected_receipt)["evidence_sha256"]
    trace_names = ("group241.optimized.trace", "group241.ubsan.trace", "group241.no-hull.ubsan.trace")
    optimized, sanitized, audit_trace = (pinned(EVIDENCE / name, approved[name]) for name in trace_names)
    assert optimized == sanitized
    if args.rerun_scanner:
        flags = ("-O2", "-fsanitize=undefined", "-fno-sanitize-recover=all")
        with TemporaryDirectory(prefix="group241-", dir=HERE) as directory:
            work = Path(directory)
            for name, data in {"branches.in": branches, "cuts.in": cuts, "closed-cells.txt": closed,
                               "scan.cpp": scanner, "audit.cpp": audit, "scanner-kernel.hpp": kernel}.items():
                (work / name).write_bytes(data)
            assert compile_and_run(work, args.cxx, "scan.cpp", ("-O3",), (str(GROUP),)) == optimized
            assert compile_and_run(work, args.cxx, "scan.cpp", flags, (str(GROUP),)) == sanitized
            assert compile_and_run(work, args.cxx, "audit.cpp", flags, ("no-hull",)) == audit_trace
    tally, bins, weights, candidates = parse_scan(
        optimized, old_census, closed.decode().splitlines(), scope["fixed_suffix"], chart)
    rows = check_audit(audit_trace, tally, bins)
    threshold = Q(scope["strict_score_threshold"])
    terminal_data = [screen(word, 4, tau, exact_j, threshold, chart) | {"ratio_e48": box}
                     for word, box in candidates.items()]
    controls = json.loads(pinned(native / "depth-104-branch-18/reference.json",
                                "5a5f4b85d55c751bf7893b2b4a32e5296fea335e1e2c3d7ad7aa7a3b8a665406"))
    assert controls["exact_J"] == scope["exact_J"]
    test_cases = []
    for case in controls["terminal_cases"]:
        word = case["word"]
        assert word.endswith(records[18][2]) and not word.endswith(scope["fixed_suffix"])
        test = screen(word, 4, tau, exact_j, threshold, chart)
        assert Q(test["exact_J_separation"]) > 0 and Q(test["threshold_minus_score_upper"]) > 0
        test_cases.append(test)
    assert len(test_cases) == 2
    terminal = {"branch20_group241_candidates": terminal_data,
                "separate_branch18_controls": test_cases}
    unresolved = sum(not result["excludes_strict_excess"] for result in terminal_data)
    newly_excluded = tally["R534_residual"] - unresolved

    aggregate = list(map(sum, zip(*(list(map(int, row.split()[4:])) for row in old_census), strict=True)))
    remain = [sum(v*mass(n-MIDPOINT, k-b) for b, v in enumerate(aggregate))
              for n, k, _, _ in records[BRANCH:]]
    prior_closed = neighbor["partition"]["R534_residual"]
    assert remain[0] == 19889705943 and sum(remain) == 705411545904169
    assert sum(remain) == previous["remaining_in_R534_residual"]
    assert prior_closed == 218012163
    files = {"scan.cpp": scanner, "audit.cpp": audit,
             "group241.optimized.trace": optimized, "group241.ubsan.trace": sanitized,
             "group241.no-hull.ubsan.trace": audit_trace,
             "terminal.json": (json.dumps(terminal, indent=2, allow_nan=False) + "\n").encode()}
    evidence_hashes = {name: digest(data) for name, data in files.items()}
    assert evidence_hashes == approved
    assert files["terminal.json"] == pinned(EVIDENCE / "terminal.json", approved["terminal.json"])
    receipt = {
        "landed_commit": SCANNER_BASE,
        "scope": scope,
        "partition": tally,
        "inherited_row18_midpoint": closed.decode().splitlines()[GROUP],
        "inherited_midpoint_has_compatible_completions": tally["inherited_midpoint"] > 0,
        "row18_histogram": bins,
        "row18_continuation_weights": weights,
        "disjoint_from_group_242": PREFIX != neighbor["scope"]["fixed_prefix"],
        "ledger_suffixes_pairwise_disjoint": len(records),
        "depth30_reachable_state_to_tag": destinations,
        "suffix_first_rejections_before_row": {
            FREE+1+i: n for i, n in enumerate(rows["suffix_owned_by_offset"]) if n},
        "words_reaching_terminal": rows["terminal"][0],
        "terminal_candidates_replayed": len(terminal_data),
        "terminal_controls_from_branch18": len(test_cases),
        "unresolved": unresolved,
        "new_R534_exclusions": newly_excluded,
        "branch20_residual_after_groups_241_and_242": remain[0] - prior_closed - newly_excluded,
        "ledger_residual_after_groups_241_and_242": sum(remain) - prior_closed - newly_excluded,
        "scanner_source_sha256": pins["shared_scan.cpp"],
        "prior_receipt_sha256": RECEIPT_HASH,
        "scanner_input_sha256": digest(branches),
        "suffix_cuts_sha256": digest(cuts),
        "optimized_and_ubsan_byte_identical": True,
        "evidence_sha256": evidence_hashes,
    }
    output = (json.dumps(receipt, indent=2, allow_nan=False) + "\n").encode()
    assert output == expected_receipt
    sys.stdout.buffer.write(output)


if __name__ == "__main__":
    main()
