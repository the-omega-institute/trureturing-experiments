#!/usr/bin/env python3
"""Replay the approved native depth-104 exclusion for branches 16 and 17."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
import json
from math import comb
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROWS = "123"
DEPTH, FREE, TAIL = 104, 30, 74
BRANCHES = (16, 17)
GRID, DYADIC, DECIMAL = 2**448, 2**48, 10**105
PRIOR_RESIDUAL = 705430006275284
REPORTS = {
    "gap": "839827be782fb9acca00b8fcda316b52470c9fee778b5cf10eccbbb721eba23c",
    "finite": "c5ae40b10c05ba2fe653cc29234240148939feee8c7eca0f6c9b8e591d847d09",
}
SUPPLIERS = {
    "tight_gap.py": "3529d51c86f341f63b3c761afb03b755c0f9a0d6d1b83972c128eca70a185ec9",
    "finite-100/replay.py": "0d6ca1cd4b52ba3e14aae9632145b052eac0c69da50837611c13c706b465abb1",
    "native_census.py": "c420204800002d9f220ce73ee2891b7df5acb06a77a7d0908694266bb7d65680",
    "signed_budget.py": "1d95208e0cdf1b2bc7c0696d2f7b6f4a114b0604b554953e64adf18ca6104521",
    "../ch39-folded-pell-global-tail/interval_guide.py":
        "1540bf02e492ff2891c5358b995bc21b76b5722bb746de943263193a74cb7c5d",
    "../ch39-folded-pell-native-language.py":
        "f74f6971d261039df55f2c9f084964942fa3ee4aa513306ef15f9c60631d3f08",
}
APPROVED = {
    "branches": "d79875aefa94629a7844f2a38eddd1c0469c259b29819075d4670d947e99ab5a",
    "tight": "2afb1e94de4c78fcc3fa01aba414c42efdfc3d8f130e12e0d72a47a8e4c9317b",
    "closed_cells": "abd71550f1637d52fd5785cd313e5a38d61f171dba921e08f20f1d91c9ad5e0a",
    "partition": "f006fcf1c39aaab76c5de08765b5341b4363f3bdeb0c5836fd3b8dd87d598eac",
}
FIELDS = (
    "original_words", "prior_ratio_exclusions", "prior_closed_cell_exclusions",
    "residual_owned_words", "backward_through_row_18", "backward_after_row_18",
    "branch_inlet", "fixed_suffix", "terminal_ratio", "unresolved",
)


def pinned(data, expected, name):
    digest = sha256(data).hexdigest()
    if digest != expected:
        raise ValueError(f"{name} has SHA-256 {digest}, expected {expected}")
    return data


def on_scan_grid(box):
    return box.lo * DYADIC // GRID, -(-box.hi * DYADIC // GRID)


def depth104_language(gap, finite, chart):
    signed = finite["signed"]
    mirror = str.maketrans("12", "21")
    removed = set(signed["pruned_suffixes"])
    bounds = tuple(map(Fraction, gap["closed_eta_bracket"]))
    assert bounds == tuple(map(Fraction, finite["eta_bracket"]))
    assert gap["grid_denominator"] == finite["signed_grid"] == DECIMAL
    assert gap["application_ratio_e105"] == finite["terminal_ratio_e105"]
    assert finite["root_to_physical_terminal_tag"] == {"0": 10, "2": 4}
    assert DEPTH in finite["remaining_depths_through_120"]
    assert signed["log_E_over_D_e105"] == gap["E_over_D"]["log_gain_e105"]
    assert signed["log_E_over_D_e105"][0] > 0
    assert all(signed[name] == gap["admitted_tails"][name] for name in ("D", "E"))

    dfa = chart.native["TRANSITIONS"]
    census = __import__("native_census")
    assert dfa == census.TRANSITIONS and chart.native["ACCEPTING"] == census.ACCEPT
    assert all(census.MIRROR[dfa[tag][row]] == dfa[census.MIRROR[tag]][(1, 0, 2)[row]]
               for tag in range(len(dfa)) for row in range(3))
    physical = set()
    seen = set()
    for entry in gap["frontier"]:
        word, tag = entry["canonical"]
        reflected = word.translate(mirror)
        assert tag == 10 and len(word) == TAIL and set(word) <= set(ROWS)
        assert entry["mirror"] == [reflected, 4] and word not in seen
        seen.add(word)
        record = signed["maps"][word]
        via_d = entry["upper_over_D_e105"] - signed["log_E_over_D_e105"][0]
        direct = record["log_H_word_over_H_E_e105"][1]
        upper = Fraction(min(via_d, direct), DECIMAL)
        assert via_d == entry["upper_over_E_e105"]
        assert Fraction(via_d, DECIMAL) == Fraction(record["upper_via_D"])
        assert upper == Fraction(record["combined_upper"]) and (upper <= 0) == (word in removed)
        if upper > 0:
            physical.add(reflected)
    assert len(physical) == len(removed) == 29 and seen == signed["maps"].keys()

    def counts(root):
        result = [int(tag == root) for tag in range(len(dfa))]
        for _ in range(FREE):
            following = [0] * len(dfa)
            for transitions, count in zip(dfa, result, strict=True):
                for tag in transitions:
                    following[tag] += count
            result = following
        return result

    canonical_counts, physical_counts = counts(2), counts(0)
    assert census.MIRROR[0] == 2 and census.MIRROR[10] == 4
    for word in physical:
        # Every free 30-row prefix is owned by the physical tag-4 orientation.
        assert all(chart.follow(word, tag) == 4
                   for tag, count in enumerate(physical_counts) if count)
        assert all(chart.follow(word.translate(mirror), tag) == 10
                   for tag, count in enumerate(canonical_counts) if count)
    scope = finite["signed_ratio_depths"][str(DEPTH)]
    full = finite["ratio_only_depths"][str(DEPTH)]
    assert scope["outcome"] == "overlap"
    assert scope["tags"]["10"]["tagged_words"] == full["tags"]["10"]["tagged_words"] == 0
    count = scope["tags"]["4"]["tagged_words"]
    assert count == sum(physical_counts) * len(physical)
    assert full["tags"]["4"]["tagged_words"] == count + scope["signed_excluded_words"]
    return bounds, sorted(physical), count


def scan_inputs(chart, bounds, target, suffixes, count, ledger, selected=BRANCHES,
                inherited_context=None):
    lower, upper = bounds
    c = chart.I.make(1 - upper, 1 - lower)
    e = chart.I.make(lower / (2 - lower), upper / (2 - upper))
    contexts = ["".join(rows) for length in range(4) for rows in product(ROWS, repeat=length)]
    branches = []
    tight = []

    def emit(output, *values):
        output.append(" ".join(map(str, values)))

    if inherited_context is None:
        emit(branches, *on_scan_grid(c), *on_scan_grid(e))
        emit(branches, *on_scan_grid(target), count)
        k, t, h_domain = chart.BROAD
        for history in contexts:
            h = h_domain if history else chart.I.make(0)
            for row in history:
                _, image, *_ = chart.row_data(row, chart.ONE, (k, t, h), c, e)
                h = chart.intersect(image[2], h_domain)
            for row in ROWS:
                emit(branches, contexts.index((history + row)[-3:]),
                     *on_scan_grid(chart.gain(row, h, c, e)))

        for suffix in suffixes:
            mask = sum(1 << tag for tag in range(len(chart.native["TRANSITIONS"]))
                       if chart.follow(suffix, tag) == 4)
            emit(branches, suffix, mask)
            for history in contexts:
                ratios, _, _ = chart.matched_path(history + suffix, target, chart.BROAD, c, e, passes=7)
                emit(branches, *on_scan_grid(ratios[len(history)]))
        inherited_context = ("\n".join(branches) + "\n").encode("ascii")

    assert selected == tuple(range(selected[0], selected[-1] + 1))
    emit(tight, selected[0], selected[-1] + 1)
    ledger_lines = ledger.decode("ascii").splitlines()
    assert int(ledger_lines[0]) == 7068 and len(ledger_lines) == 1 + 5 * 7068
    words = []
    for line in ledger_lines[1::5]:
        free_text, centers_text, word, mass_text = line.split()
        free, centers, mass = map(int, (free_text, centers_text, mass_text))
        assert free + len(word) == DEPTH and set(word) <= set(ROWS)
        assert word[-TAIL:] in suffixes and centers + word.count("3") == 35
        assert mass == comb(free, centers) * 2**(free-centers)
        words.append(word)
    for branch in selected:
        word = words[branch]
        # Suffix ownership must be disjoint from all other pending branches.
        assert all(not (word.endswith(other) or other.endswith(word))
                   for index, other in enumerate(words) if index != branch)
        emit(tight, branch, len(word))
        for history in contexts[13:]:  # The last three free rows, all 27 contexts.
            ratios, states, _ = chart.matched_path(history + word, target, chart.BROAD, c, e, passes=7)
            for ratio, state in zip(ratios[3:], states[3:], strict=True):
                emit(tight, *(end for box in (ratio, *state) for end in on_scan_grid(box)))

    return inherited_context + ledger, ("\n".join(tight) + "\n").encode("ascii")


OPTIMIZED = ("-O3",)
UBSAN = ("-O2", "-fsanitize=undefined", "-fno-sanitize-recover=all")


def scan_trace(branches, tight, compiler, modes, groups=()):
    source = HERE / "scan.cpp"
    closed = HERE / "closed-cells.txt"
    pinned(closed.read_bytes(), APPROVED["closed_cells"], closed.name)
    outputs = []
    with TemporaryDirectory(prefix="depth104-", dir=Path.cwd()) as directory:
        cuts = Path(directory) / "tight.in"
        cuts.write_bytes(tight)
        executable = Path(directory) / "scan"
        flags = ["-std=c++20", "-Wall", "-Wextra", "-Werror", "-UNDEBUG"]
        env = dict(os.environ, TMPDIR=directory)
        for mode in modes:
            subprocess.run([compiler, *flags, *mode, source, "-o", executable], env=env, check=True)
            command = [executable, closed, cuts, *map(str, groups)]
            outputs.append(subprocess.check_output(command, input=branches, env=env))
    assert all(output == outputs[0] for output in outputs)
    return outputs[0]


def run_scans(branches, tight, compiler):
    output = scan_trace(branches, tight, compiler, (OPTIMIZED, UBSAN))
    return pinned(output, APPROVED["partition"], "partition trace")


def totals(output):
    numbers = {branch: [0] * len(FIELDS) for branch in BRANCHES}
    lines = output.decode("ascii").splitlines()
    assert len(lines) == 3 * 243 + 1 and lines[-1] == "complete 243"
    midpoint_cells = 0
    for part in range(243):
        header, *records = lines[3*part:3*part+3]
        key, label, cells, word, *histogram = header.split()
        assert (key, int(label), cells) == ("part", part, "cells") and len(word) == 18
        assert len(histogram) == 19
        midpoint_cells += sum(map(int, histogram))
        for branch, record in zip(BRANCHES, records, strict=True):
            key, label, *values = record.split()
            assert (key, int(label)) == ("branch", branch) and len(values) == len(FIELDS)
            numbers[branch] = [old + int(value)
                               for old, value in zip(numbers[branch], values, strict=True)]
    result = {branch: dict(zip(FIELDS, numbers[branch], strict=True)) for branch in BRANCHES}
    for row in result.values():
        assert row["original_words"] == sum(row[field] for field in FIELDS[1:4])
        assert row["residual_owned_words"] == sum(row[field] for field in FIELDS[4:])
        assert row["prior_closed_cell_exclusions"] == row["unresolved"] == 0
    assert midpoint_cells == 299553358
    return result, midpoint_cells


def main():
    if not __debug__:
        raise RuntimeError("Evidence replay requires enabled assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gap", type=Path, help="landed #3794 report")
    parser.add_argument("finite", type=Path, help="landed #3795 report")
    parser.add_argument("--suppliers", type=Path, default=HERE.parent,
                        help="landed ch39-folded-pell-signed-endpoint directory")
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--trace", type=Path, help="write the verified per-part trace")
    args = parser.parse_args()

    gap = json.loads(pinned(args.gap.read_bytes(), REPORTS["gap"], "gap report"))
    finite = json.loads(pinned(args.finite.read_bytes(), REPORTS["finite"], "finite report"))
    for name, digest in SUPPLIERS.items():
        pinned((args.suppliers / name).read_bytes(), digest, name)
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(args.suppliers.resolve()))
    import signed_budget as chart

    chart.configure_grid(GRID)
    bounds, suffixes, count = depth104_language(gap, finite, chart)
    target = chart.I.make(*(Fraction(value, DECIMAL) for value in gap["application_ratio_e105"]))
    ledger = gzip.decompress((HERE / "inherited-branches.txt.gz").read_bytes())
    branches, tight = scan_inputs(chart, bounds, target, suffixes, count, ledger)
    pinned(branches, APPROVED["branches"], "regenerated inherited branch input")
    pinned(tight, APPROVED["tight"], "regenerated selected matched cuts")
    output = run_scans(branches, tight, args.cxx)
    by_branch, midpoint_cells = totals(output)
    new = sum(row["residual_owned_words"] for row in by_branch.values())
    assert new == 4014984870
    if args.trace:
        args.trace.write_bytes(output)
    print(json.dumps({
        "depth": DEPTH,
        "physical_root": 0,
        "physical_terminal_tag": 4,
        "branches_zero_based": list(BRANCHES),
        "strict_squared_score_threshold": "196/25",
        "closed_strength_bracket": list(map(str, bounds)),
        "closed_target_J_numerators": gap["application_ratio_e105"],
        "closed_target_J_denominator": DECIMAL,
        "matched_cut_grid": GRID,
        "scan_grid": DYADIC,
        "signed_tag4_scope": count,
        "retained_physical_suffixes": len(suffixes),
        "outer_parts": 243,
        "partition_by_branch": by_branch,
        "new_excluded_words": new,
        "overlap_with_prior_exclusions": 0,
        "remaining_R534_residual_words": PRIOR_RESIDUAL - new,
        "remaining_midpoint_cells": midpoint_cells,
        "report_sha256": REPORTS,
        "supplier_sha256": SUPPLIERS,
        "reproduced_sha256": APPROVED,
        "scan_source_sha256": sha256((HERE / "scan.cpp").read_bytes()).hexdigest(),
        "optimized_and_ubsan_byte_identical": True,
    }, indent=2))


if __name__ == "__main__":
    main()
