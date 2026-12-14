#!/usr/bin/env python3
"""Replay the R533 depth-104 branch 20 cell with fixed prefix 33333."""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
import json
from math import comb
import os
from pathlib import Path
from runpy import run_path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
SIGNED = HERE.parent
SHARED = SIGNED / "depth-104-branches-16-17"
BRANCH, GROUP, FREE, THREES, MIDPOINT = 20, 242, 24, 11, 18
PREFIX = "33333"
REVISION = "f1d291adc2811c703698bb77e4469271ffab729f"
OPTIMIZED = ("-O3",)
UBSAN = ("-O2", "-fsanitize=undefined", "-fno-sanitize-recover=all")


def digest(data):
    return sha256(data).hexdigest()


def pinned(data, expected, name):
    actual = digest(data)
    if actual != expected:
        raise ValueError(f"{name} has SHA-256 {actual}, expected {expected}")
    return data


def mass(rows, threes):
    return comb(rows, threes) * 2 ** (rows - threes) if 0 <= threes <= rows else 0


def prepare(args, reference, previous):
    pins = reference["sha256"]
    supplier = SHARED / "replay.py"
    pinned(supplier.read_bytes(), pins["shared_replay.py"], "landed supplier")
    shared = run_path(str(supplier))
    assert previous["source_reports_sha256"] == shared["REPORTS"]
    assert previous["source_suppliers_sha256"] == shared["SUPPLIERS"]
    reports = {
        name: json.loads(pinned(getattr(args, name).read_bytes(), expected, name))
        for name, expected in shared["REPORTS"].items()
    }
    for name, expected in shared["SUPPLIERS"].items():
        pinned((SIGNED / name).read_bytes(), expected, name)
    sys.path.insert(0, str(SIGNED))
    import signed_budget as chart

    chart.configure_grid(shared["GRID"])
    bounds, suffixes, count = shared["depth104_language"](reports["gap"], reports["finite"], chart)
    outward_j = tuple(Fraction(n, shared["DECIMAL"]) for n in reports["gap"]["application_ratio_e105"])
    exact_j = tuple(map(Fraction, previous["exact_J"]))
    assert list(map(str, bounds)) == previous["closed_tau_bracket"]
    assert list(map(str, outward_j)) == previous["outward_R533_J"]
    assert outward_j[0] <= exact_j[0] <= exact_j[1] <= outward_j[1]
    for field in ("depth", "physical_root", "physical_terminal_tag", "closed_tau_bracket",
                  "exact_J", "outward_R533_J", "strict_score_threshold"):
        assert reference["scope"][field] == previous[field]
    target = chart.I.make(*outward_j)
    context = (SHARED / "inherited-context.txt").read_bytes()
    ledger = gzip.decompress((SHARED / "inherited-branches.txt.gz").read_bytes())
    pinned(context + ledger, previous["inherited_input_sha256"], "inherited scanner input")
    branches, cuts = shared["scan_inputs"](chart, bounds, target, suffixes, count, ledger,
                                            (BRANCH,), context)
    assert branches == context + ledger
    pinned(cuts, pins["cuts20.in"], "regenerated suffix cuts")
    assert len(cuts.splitlines()) == 2 + 27 * 81

    on_grid = shared["on_scan_grid"]
    lo, hi = bounds
    c = chart.I.make(1 - hi, 1 - lo)
    e = chart.I.make(lo / (2 - lo), hi / (2 - hi))
    rows = context.decode("ascii").splitlines()
    assert tuple(map(int, rows[0].split())) == (*on_grid(c), *on_grid(e))
    assert tuple(map(int, rows[1].split())) == (*on_grid(target), count)
    histories = ["".join(word) for n in range(4) for word in product("123", repeat=n)]
    k, t, h_domain = chart.BROAD
    for index, history in enumerate(histories):
        h = h_domain if history else chart.I.make(0)
        for row in history:
            _, image, *_ = chart.row_data(row, chart.ONE, (k, t, h), c, e)
            h = chart.intersect(image[2], h_domain)
        for digit, row in enumerate("123"):
            child = histories.index((history + row)[-3:])
            gain = chart.gain(row, h, c, e)
            assert gain.lo > 0
            assert tuple(map(int, rows[2 + 3 * index + digit].split())) == (child, *on_grid(gain))

    records = [(int(n), int(k), word, int(gross)) for n, k, word, gross in
               (line.split() for line in ledger.decode("ascii").splitlines()[1::5])]
    assert len(records) == 7068
    reversals = sorted(word[::-1] for _, _, word, _ in records)
    assert all(not b.startswith(a) for a, b in zip(reversals, reversals[1:]))
    assert records[19][2] == previous["fixed_suffix"]
    free, threes, suffix, gross = records[BRANCH]
    scope = reference["scope"]
    assert (free, threes, suffix, gross) == (FREE, THREES, scope["fixed_suffix"], mass(FREE, THREES))
    assert (scope["branch_id_zero_based"], scope["prefix_group_zero_based"],
            scope["fixed_prefix"]) == (BRANCH, GROUP, PREFIX)
    assert (scope["middle_rows"], scope["middle_row3_count"]) == (FREE - len(PREFIX), THREES - 5)

    transitions = chart.native["TRANSITIONS"]
    counts = Counter({scope["physical_root"]: 1})
    for _ in range(30):
        following = Counter()
        for tag, count in counts.items():
            for destination in transitions[tag]:
                following[destination] += count
        counts = following
    assert sum(counts.values()) == 3 ** 30
    destinations = {tag: chart.follow(suffix[-74:], tag) for tag in sorted(counts)}
    assert set(destinations.values()) == {scope["physical_terminal_tag"]}
    assert {str(tag): count for tag, count in counts.items()} == reference["native_DFA_depth30_state_counts_from_root0"]
    assert {str(tag): dest for tag, dest in destinations.items()} == reference["native_DFA_tail74_destination_for_each_reachable_state"]
    return branches, cuts


def previous_histogram(args, previous):
    closed = pinned((SHARED / "closed-cells.txt").read_bytes(), previous["closed_cells_sha256"],
                    "closed midpoint prefixes")
    trace = pinned(args.prior_trace.read_bytes(), previous["source_partition_sha256"], "full #3803 trace")
    lines = trace.decode("ascii").splitlines()
    cells = closed.decode("ascii").splitlines()
    parts = [line.split() for line in lines if line.startswith("part ")]
    assert lines[-1] == "complete 243" and len(parts) == len(cells) == 243
    kind, group, marker, midpoint, *bins = parts[GROUP]
    assert (kind, int(group), marker) == ("part", GROUP, "cells")
    assert midpoint == cells[GROUP] == "333331111111111111"
    histogram = list(map(int, bins))
    assert len(histogram) == MIDPOINT + 1
    assert all(0 <= count <= mass(MIDPOINT - len(PREFIX), b - PREFIX.count("3")) - (b == midpoint.count("3"))
               for b, count in enumerate(histogram))
    return histogram, midpoint, closed


def verify_trace(trace, compact_trace, histogram, midpoint, reference):
    rows = {}
    for line in trace.decode("ascii").splitlines():
        label, *counts = line.split()
        assert label not in rows
        rows[label] = list(map(int, counts))
    assert {label: len(counts) for label, counts in rows.items()} == {
        "inherited_histogram": 19, "inherited_ratio_by_depth": 19, "ownership": 4,
        "new_cover_gross_by_depth": 25, "new_cover_owned_by_depth": 25,
        "suffix_gross_by_offset": 80, "suffix_owned_by_offset": 80,
        "suffix_failure_coordinate_masks": 16, "work": 2, "terminal": 4,
    }
    assert all(n >= 0 for counts in rows.values() for n in counts)
    gross = mass(FREE - len(PREFIX), THREES - PREFIX.count("3"))
    residual = sum(n * mass(FREE - MIDPOINT, THREES - b) for b, n in enumerate(histogram))
    closed = mass(FREE - MIDPOINT, THREES - midpoint.count("3"))
    ratio = sum(rows["inherited_ratio_by_depth"])
    assert rows["inherited_histogram"] == histogram
    assert rows["ownership"] == [gross, ratio, closed, residual]
    assert gross == ratio + closed + residual
    assert rows["terminal"] == [0, 0, 0, 0]
    gross_layers, owned_layers = rows["new_cover_gross_by_depth"], rows["new_cover_owned_by_depth"]
    gross_suffix, owned_suffix = rows["suffix_gross_by_offset"], rows["suffix_owned_by_offset"]
    assert all(o <= g for o, g in zip(owned_layers + owned_suffix, gross_layers + gross_suffix, strict=True))
    assert sum(gross_layers) + sum(gross_suffix) == gross
    assert sum(owned_layers) + sum(owned_suffix) == residual
    assert rows["suffix_failure_coordinate_masks"] == [0, sum(gross_suffix)] + [0] * 14
    assert sum(i * n for i, n in enumerate(gross_suffix)) == rows["work"][1]

    partition = {
        "gross": gross,
        "old_ratio": ratio,
        "old_midpoint": closed,
        "R534_residual": residual,
        "cover_through_row_18": [sum(gross_layers[:19]), sum(owned_layers[:19])],
        "cover_after_row_18": [sum(gross_layers[19:]), sum(owned_layers[19:])],
        "fixed_suffix": [sum(gross_suffix), sum(owned_suffix)],
        "words_reaching_terminal": rows["terminal"][0],
    }
    assert partition == reference["partition"]
    suffix_failures = {str(FREE + i + 1): n for i, n in enumerate(gross_suffix) if n}
    assert suffix_failures == reference["first_suffix_failures_before_row"]
    fields, complete = compact_trace.decode("ascii").splitlines()
    assert complete == "complete 1"
    assert fields.split()[:3] == ["group", str(GROUP), PREFIX]
    assert list(map(int, fields.split()[3:])) == [
        gross, partition["cover_through_row_18"][0], partition["cover_after_row_18"][0],
        partition["fixed_suffix"][0], 0, 0, *rows["work"], 0,
    ]
    return {
        "partition": partition,
        "row18_histogram": histogram,
        "first_suffix_failures_before_row": suffix_failures,
        "free_nodes_visited": rows["work"][0],
        "fixed_suffix_steps": rows["work"][1],
    }


def run_driver(args, work, source, flags, output, inputs, *extra):
    program = work / source.removesuffix(".cpp")
    env = dict(os.environ, TMPDIR=str(work))
    subprocess.run([args.cxx, "-std=c++20", "-Wall", "-Wextra", "-Werror", "-UNDEBUG",
                    *flags, "-I", str(work), str(HERE / source), "-o", str(program)],
                   check=True, env=env)
    with (work / "branches.in").open("rb") as incoming, (work / output).open("wb") as trace:
        subprocess.run([str(program), *map(str, inputs), *extra], stdin=incoming, stdout=trace,
                       check=True, env=env)
    return (work / output).read_bytes()


def main():
    if not __debug__:
        raise RuntimeError("Evidence replay requires enabled assertions")
    sys.dont_write_bytecode = True
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gap", type=Path)
    parser.add_argument("finite", type=Path)
    parser.add_argument("prior_trace", type=Path, help="pinned full native #3803 trace")
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--evidence", type=Path, help="existing directory for verified inputs and traces")
    args = parser.parse_args()
    if args.evidence is not None and not args.evidence.is_dir():
        parser.error("--evidence must name an existing directory")
    reference = json.loads((HERE / "reference.json").read_bytes())
    pins = reference["sha256"]
    assert reference["landed_commit"] == REVISION
    previous = json.loads(pinned((SIGNED / "depth-104-branch-19/reference.json").read_bytes(),
                                 pins["branch19_reference.json"], "landed branch-19 reference"))
    assert previous["zero_based_branch"] == 19 and previous["remaining_in_branch_19"] == 0
    branches, cuts = prepare(args, reference, previous)
    histogram, midpoint, closed = previous_histogram(args, previous)
    scanner = pinned((SHARED / "scan.cpp").read_bytes(), pins["shared_scan.cpp"], "landed scanner")
    kernel, delimiter, _ = scanner.partition(b"struct Audit {")
    assert delimiter and kernel.endswith(b"\n")
    pinned(kernel, pins["scanner-kernel.hpp"], "landed scanner kernel")

    evidence = {"branches.in": branches, "cuts20.in": cuts, "scanner-kernel.hpp": kernel}
    with TemporaryDirectory(prefix="branch20-replay-", dir=Path.cwd()) as temporary:
        work = Path(temporary)
        for name, data in evidence.items():
            (work / name).write_bytes(data)
        closed_file = work / "closed-cells.txt"
        closed_file.write_bytes(closed)
        cuts_file = work / "cuts20.in"
        for output, source, flags, inputs, extra in (
            ("cell242.trace", "scan20.cpp", OPTIMIZED, (cuts_file,), ()),
            ("cell242.ubsan.trace", "scan20.cpp", UBSAN, (cuts_file,), ()),
            ("audit20.trace", "audit20.cpp", OPTIMIZED, (closed_file, cuts_file), ()),
            ("audit20-no-hull.ubsan.trace", "audit20.cpp", UBSAN, (closed_file, cuts_file), ("no-hull",)),
        ):
            evidence[output] = pinned(run_driver(args, work, source, flags, output, inputs, *extra),
                                      pins[output], output)
    assert evidence["cell242.trace"] == evidence["cell242.ubsan.trace"]
    assert evidence["audit20.trace"] == evidence["audit20-no-hull.ubsan.trace"]
    verified = verify_trace(evidence["audit20.trace"], evidence["cell242.trace"],
                            histogram, midpoint, reference)
    if args.evidence is not None:
        for name, data in evidence.items():
            (args.evidence / name).write_bytes(data)
    print(json.dumps({
        "landed_commit": REVISION,
        "scope": reference["scope"],
        **verified,
        "pinned_report_sha256": previous["source_reports_sha256"],
        "landed_branch18_trace_sha256": previous["source_partition_sha256"],
        "evidence_sha256": {name: digest(data) for name, data in evidence.items()},
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
