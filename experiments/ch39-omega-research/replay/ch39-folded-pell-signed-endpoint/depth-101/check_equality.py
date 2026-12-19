#!/usr/bin/env python3
"""Check the rational inequalities and archived cover data used in the proof."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


SOURCE = Path(__file__).resolve().parents[1]
GRID = 10**105
T = Q(196, 25)


def pinned(path, digest):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == digest, path
    return json.loads(data)


def load_evidence(args):
    provenance = json.loads((SOURCE / "depth-101/provenance.json").read_bytes())
    scan = pinned(args.depth101,
                  "b8fbb934d351142a1286562aa17e86da48856c454a6f5a42eaf4eda8440ef1f0")
    gap = pinned(args.gap, provenance["inputs"]["gap"]["sha256"])
    finite = pinned(args.finite, provenance["inputs"]["finite"]["sha256"])
    three = pinned(args.three_pair,
                   "c74a75784ff12e9af872588304049eca12af416db940991d784289c0af4b84da")
    return provenance, scan, gap, finite, three


def check_early_localization(scan, three):
    sys.path.insert(0, str(SOURCE))
    early = run_path(str(SOURCE / "check.py"))
    refined = pinned(SOURCE / "refined-3783.json", early["REFINED_SHA"])
    alpha, early_upper = map(Q, refined["open_eta_bracket"])
    a, b = map(Q, scan["closed_strength_bracket"])
    assert Q(46767, 250000) < alpha < a < b < early_upper <= Q(3743, 20000)
    inputs = json.loads((SOURCE / "inputs.json").read_bytes())
    assert Q(inputs["length39_pin"]) == a
    model = early["arithmetic"]()
    inlets = early["verify_length39"](model, refined, a, inputs)
    cuts = early["signed_cuts"](model, inlets, alpha, early_upper,
                                inputs["original_r524_envelopes"])
    suffix, leaves, _ = early["partition"](cuts)
    m = Q(max(leaves.values()), 10**55)
    _, trial, _ = early["verify_scalars"](model, inlets, alpha, early_upper, m)

    # If the native score reaches T, curvature confines its log ratio to
    # within r of its guide's optimizer. This padded optimizer window lies
    # inside the range of the fixed-ratio strength inequality.
    r = Q("3e-24")
    padding = 1 + 2*r
    assert 0 < r < Q(1, 2) and Q(20, 3)*m/T < r*r
    assert Q(5, 6) < Q(801, 800)/padding < Q(100193, 100000)*padding < Q(6, 5)
    radius = r + Q("9.2e-22") + Q("1e-25")
    assert radius < Q("1e-21") < Q(1, 2)
    wide_lo, wide_hi = (Q(n, GRID) for n in three["localized_ratio_e105"])
    trial_lo, trial_hi = (Q(n, 10**80) for n in trial)
    assert wide_lo <= trial_lo/(1 + 2*Q("1e-21"))
    assert trial_hi*(1 + 2*Q("1e-21")) <= wide_hi
    return suffix, m


def check_three_pair_cover(three, gap, suffix):
    partition = three["predecessor_partition"]
    strict_leaves = {r["prepend"] for r in partition if r["disposition"] == "excluded"}
    frontier = {r["prepend"] for r in partition if r["disposition"] == "frontier"}
    assert (len(strict_leaves), len(frontier)) == (39, 172)
    assert all(r["log_gain_over_A_e105"][1] < 0 for r in partition
               if r["disposition"] == "excluded")
    check_partition(strict_leaves | frontier, "", 9)
    comparison = {r["prepend"]: r for r in three["comparison_ledger"]}
    assert comparison.keys() == frontier
    remaining = {}
    for prefix, row in comparison.items():
        upper = row.get("final_upper_e105", row["rebased_upper_e105"])
        if row["disposition"] == "open":
            remaining[prefix + suffix] = upper
        else:
            assert upper < 0
    assert remaining == {r["canonical"][0]: r["signed_log_gain_upper_e105"]
                         for r in three["tagged_pairs"]}
    assert len(remaining) == 3
    for key in ("B/A", "C/B"):
        assert three["same_ratio_log_gains_e105"][key][0] > 0

    gain = Q(max(remaining.values()), GRID)
    radius = Q("4.627e-29")
    assert gain == Q(three["maximum_signed_log_gain_upper"])
    assert Q(20, 3)*gain < radius**2
    optimizer = three["optimizer"]
    anchor_radius = Q(optimizer["log_radius_upper"])
    slope_lo, slope_hi = (Q(n, GRID) for n in optimizer["slope_e105"]["C"])
    assert -Q(3, 10)*anchor_radius < slope_lo <= slope_hi < 0
    anchor = Q(optimizer["anchor"])
    padding = 1 + 2*(radius + anchor_radius)
    assert radius + anchor_radius < Q(1, 2)
    j = gap["application_ratio_e105"]
    assert j == three["necessary_native_ratio_e105"]
    assert Q(j[0], GRID) <= anchor/padding < anchor*padding <= Q(j[1], GRID)
    assert Q(3, 4) < Q(j[0], GRID) < Q(j[1], GRID) < Q(4, 3)
    return set(remaining)


def check_partition(leaves, root, depth):
    assert all(v.endswith(root) and len(v) <= depth for v in leaves)
    assert all(not w.endswith(v) for w in leaves for v in leaves if w != v)
    assert sum(3**(depth-len(v)) for v in leaves) == 3**(depth-len(root))


def check_depth101(provenance, scan, gap, finite, roots, suffix):
    j = scan["closed_target_J_e105"]
    assert j == gap["application_ratio_e105"] == finite["terminal_ratio_e105"]
    brackets = (scan["closed_strength_bracket"], gap["closed_eta_bracket"], finite["eta_bracket"])
    assert all(tuple(map(Q, xs)) == tuple(map(Q, brackets[0])) for xs in brackets)
    assert scan["depth"] == 101 and scan["physical_root"] == 0
    assert scan["physical_terminal_tag"] == 10 and Q(scan["strict_excess_threshold"]) == T

    leaves = defaultdict(set)
    excluded_d = []
    for row in gap["cover_rows"]:
        if row["disposition"] == "split":
            continue
        word = row["suffix"]
        leaves[word[-49:]].add(word)
        if row["disposition"] == "exclude":
            excluded_d.append(row["upper_over_D_e105"])
    assert leaves.keys() == roots and len(excluded_d) == 107 and max(excluded_d) < 0
    for root in roots:
        check_partition(leaves[root], root, 74)

    ed = gap["E_over_D"]["log_gain_e105"]
    assert ed == finite["signed"]["log_E_over_D_e105"] and ed[0] > 0
    bounds, frontier = {}, set()
    for record in gap["frontier"]:
        word, tag = record["canonical"]
        assert len(word) == 74 and tag == 10
        frontier.add(word)
        finite_row = finite["signed"]["maps"][word]
        via_d = record["upper_over_D_e105"] - ed[0]
        direct = finite_row["log_H_word_over_H_E_e105"][1]
        assert via_d == record["upper_over_E_e105"]
        bounds[word] = min(via_d, direct)
        assert Q(bounds[word], GRID) == Q(finite_row["combined_upper"])
    assert set.union(*leaves.values()) - frontier == {
        row["suffix"] for row in gap["cover_rows"] if row["disposition"] == "exclude"
    }
    assert Counter((n > 0) - (n < 0) for n in bounds.values()) == {-1: 29, 1: 29}
    assert {word for word, n in bounds.items() if n > 0} == set(scan["residual_suffixes"])

    census = run_path(str(SOURCE / "native_census.py"))
    dfa, follow, mirror = census["TRANSITIONS"], census["tagged"], census["MIRROR"]
    swap = census["SWAP"]
    for state, edges in enumerate(dfa):
        for row, target in zip("123", edges, strict=True):
            assert follow(row.translate(swap), mirror[state]) == mirror[target]
    assert (mirror[0], mirror[10]) == (2, 4)
    for root, tag in [(0, 10), (2, 4)]:
        counts = Counter({root: 1})
        for _ in range(27):
            next_counts = Counter()
            for state, count in counts.items():
                for successor in dfa[state]:
                    next_counts[successor] += count
            counts = next_counts
        for words, ledger_key in [(frontier, "ratio_only_depths"),
                                  (scan["residual_suffixes"], "signed_ratio_depths")]:
            joins = sum(count for state, count in counts.items() for word in words
                        if follow(word, state) == 10)
            assert joins == finite[ledger_key]["101"]["tags"][str(tag)]["tagged_words"]
            if tag == 4:
                assert joins == 0
    assert census["preimages"](suffix, 10) == census["ODD"]
    assert all((state in census["ODD"]) != (successor in census["ODD"])
               for state, edges in enumerate(dfa) for successor in edges)

    counts = scan["scan_counters"]
    expected = finite["signed_ratio_depths"]["101"]["tags"]["10"]["tagged_words"]
    assert counts["charged"] == expected == 221_142_327_064_623
    assert counts["inlet_hits"] == 1047 and counts["terminal_hits"] == 0
    assert scan["terminal_ratio_below_J"] + scan["terminal_ratio_above_J"] == 1047
    assert scan["terminal_audit"]["terminal_overlaps"] == 0
    assert scan["terminal_audit"]["high_precision_ratio_checks"] == 1047
    min_gap = Q(counts["minimum_terminal_gap"], counts["grid"])
    assert 0 < min_gap == Q(scan["terminal_audit"]["cpp_minimum_ratio_separation"])
    assert Q(scan["terminal_audit"]["minimum_ratio_separation"]) > 0
    assert scan["ubsan_output_byte_identical"]
    assert all(scan["reproduced_sha256"][f"scan_{key}"] == provenance["original_scan"][key]
               for key in ("input", "output"))
    return max(n for n in bounds.values() if n < 0), min_gap


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gap", type=Path)
    parser.add_argument("finite", type=Path)
    parser.add_argument("depth101", type=Path)
    parser.add_argument("three_pair", type=Path)
    provenance, scan, gap, finite, three = load_evidence(parser.parse_args())
    suffix, m = check_early_localization(scan, three)
    roots = check_three_pair_cover(three, gap, suffix)
    max_negative, min_gap = check_depth101(provenance, scan, gap, finite, roots, suffix)
    print(f"Early pure-guide squared excess is at most {m}")
    print(f"E-comparison signs: 29 negative, 0 zero, 29 positive. Largest negative: {max_negative}/10^105")
    print(f"Archived residual ratio separation: {min_gap}; no tag-4 joins")


if __name__ == "__main__":
    main()
