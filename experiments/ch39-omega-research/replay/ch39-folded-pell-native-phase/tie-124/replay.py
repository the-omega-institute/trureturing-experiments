"""Port the independently audited depth-124 tie exclusions beside Book #8453's phase replay."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace


HERE = Path(__file__).resolve().parent
LANDED_COMMIT = "b9397cfe95b7e98fa2e634862763bf58c4253e15"
R536_SHA = "17ab08de9ebce4ba1d001b6dd07b61429789d72be02d27fc9cf58aa0b7f5751e"
R546_SHA = "0402cec2fdbc9eccd009ac22435db5f6c39d60c6d9405b32faf76d7502f9967a"
ENDPOINT_SHA = "846a0e08bc000a1d2d8760453a492cf18a5fc2313fc289f3b98b801fe625f3a0"
LANDED_PINS = {
    "replay.py": "0a2da5cea52c65d1f6085f40dd65ee677550c444d13fc3c893f65bcb1d1e1a8a",
    "inputs.json": "a996853af7e7af1d3f606ac59eb8aac704b81db01d796332ea209f690807e0e4",
}
SCORE_GRID = 10**100
WITNESS_PREFIX = "13" + "1"*32 + "3"*16
WITNESS_SUFFIX = "11313231132231132231132231132232311322311322311322311322311321321321231231"


def read_pinned(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch for {path}")
    return raw


def key_for_word(landed, word):
    _, z, u = landed.prefix_class(word[:50])
    return word[50:], z, u


def rebuild_ledger(landed, source, audit):
    """Crosswalk the original phase cells to the #3807 replay and subtract disjoint keys."""
    cuts, canonical_cells, summary = landed.depth_124_screen()
    original = source["depth_124"]["all_suffix_records"]
    assert set(original) == set(canonical_cells)
    for suffix, cells in canonical_cells.items():
        assert cells == original[suffix]["live_classes_zero_gaps_repeats_count"]

    live = {
        (s.translate(landed.MIRROR), z, u): n
        for s, rows in canonical_cells.items() for z, u, n in rows
    }
    assert sum(live.values()) == summary["after_class_cut"] == audit["r536_before_anchor"] == 317_140_712

    direct = landed.test_single_side_run(cuts, canonical_cells)
    assert direct["tested"] == 856 and direct["additional_excluded_after_anchor"] == 855
    assert direct["anchor"] == 1 and not direct["overlapping_terminal_words"]
    one_run = {}
    for canonical, record in direct["by_canonical_suffix"].items():
        z = 49 - (42 - canonical.count("3"))
        one_run[canonical.translate(landed.MIRROR), z, z] = record["tested"]
    assert one_run == {tuple(row["key"]): row["joins"] for row in audit["landed_one_run_keys"]}
    anchor = landed.INPUTS["anchor_physical_word"]
    assert anchor == audit["anchor_word"] and landed.follow(anchor) == 4
    assert key_for_word(landed, anchor) == tuple(audit["anchor_key"])
    assert key_for_word(landed, anchor) in one_run

    four = landed.exclude_four_runs(cuts, canonical_cells, direct)
    four_key = (four["physical_suffix"], *four["phase_class"])
    assert four_key == tuple(audit["landed_four_run_key"])
    assert four_key == key_for_word(landed, audit["landed_four_run_witness"])
    assert four["excluded_joins"] == 278_761_920 and four_key not in one_run
    landed_keys = {**one_run, four_key: four["excluded_joins"]}
    for key, count in landed_keys.items():
        assert live.pop(key) == count
    assert sum(live.values()) == audit["after_3807"] == 38_377_936

    prior_key = key_for_word(landed, audit["prior_29_29_witness"])
    assert prior_key == tuple(audit["prior_29_29_key"])
    assert live.pop(prior_key) == 3_604_680
    assert sum(live.values()) == audit["after_29_29"] == 34_773_256

    recent = {tuple(row["key"]): row["joins"] for row in audit["new_classes"]}
    assert len(recent) == 3 and sum(recent.values()) == 658_502
    for key, count in recent.items():
        assert live.pop(key) == count
    earlier = landed_keys.keys() | {prior_key} | recent.keys()
    assert len(earlier) == 29 and earlier.isdisjoint(live)
    assert len(live) == len(audit["remaining_cells"]) == 38
    assert live == {(s, z, u): n for s, z, u, n in audit["remaining_cells"]}
    assert sum(live.values()) == audit["conditional_ceiling"] == 34_114_754
    return cuts, live, earlier


def prefix_counts(edges, centers, phases):
    """Count prefixes by root-derived tag and the final center run capped at two."""
    sides = 50 - centers
    max_gaps = max(sides - 1 - z for z, _ in phases)
    max_switches = max(z - u for z, u in phases)
    states = Counter({(0, "", 0, 0, 0, 0): 1})
    for length in range(50):
        next_states = Counter()
        for (k, last_side, trailing, gaps, switches, tag), count in states.items():
            if k < centers:
                key = (k + 1, last_side, min(2, trailing + 1), gaps, switches, edges[tag][2])
                next_states[key] += count
            if length - k < sides:
                for index, side in enumerate("12"):
                    new_gaps = gaps + bool(last_side and trailing)
                    new_switches = switches + bool(last_side and not trailing and last_side != side)
                    if new_gaps <= max_gaps and new_switches <= max_switches:
                        key = (k, side, 0, new_gaps, new_switches, edges[tag][index])
                        next_states[key] += count
        states = next_states

    counts = defaultdict(Counter)
    for (k, _, trailing, gaps, switches, tag), count in states.items():
        assert k == centers
        z = sides - 1 - gaps
        counts[z, z - switches][tag, trailing] += count
    return counts


def matched_bound(arith, suffix, context, box, guide, guide_path, error):
    path = box.candidate_trace(context, suffix)
    shared = arith.trailing_word(suffix, guide)
    size = len(shared) + 1
    contrast, lower = arith.backward_contrast(shared, guide_path[-size:], path[-size:], box)
    divisor_lower = lower * 10**12 // arith.GRID
    assert divisor_lower >= 812898482373
    return {
        "shared_rows": len(shared),
        "backward_divisor_lower_e12": divisor_lower,
        "contrast_e100": (contrast + arith.Interval(-error, error)).grid_pair(SCORE_GRID),
    }


def rooted_witness(arith, landed, eta, window, cut, full):
    prefix, suffix = WITNESS_PREFIX, WITNESS_SUFFIX
    word = prefix + suffix
    key = key_for_word(landed, word)
    assert len(prefix) == 50 and len(suffix) == 74 and word.count("3") == 42
    assert key == (suffix, 31, 31) and full[key] == 19_584
    tags = [0, landed.follow(prefix), landed.follow(word)]
    assert tags == [0, 14, 4]
    box = arith.Enclosure(eta, window, cut)
    state = tuple(arith.Interval(x) for x in (Q(3, 4), 0, 0, 0))
    for row in prefix:
        state = box.step(state, row)
    inlet = state[0]
    assert cut[0] < Q(inlet.lo, arith.GRID) <= Q(inlet.hi, arith.GRID) < cut[1]
    for row in suffix:
        state = box.step(state, row)
    terminal_ratio = state[0]
    assert Q(terminal_ratio.hi, arith.GRID) < window[0]
    square = arith.score(state)
    excess = (square - Q(196, 25)).grid_pair(10**30)
    assert square.lo > 4 * arith.GRID and excess[1] < 0
    return {
        "word": word,
        "prefix": prefix,
        "physical_suffix": suffix,
        "phase": key[1:],
        "phase_size": full[key],
        "tags_0_50_124": tags,
        "row_50_ratio_e35": inlet.grid_pair(10**35),
        "old_row_50_cut_e35": [int(bound * 10**35) for bound in cut],
        "terminal_ratio_e35": terminal_ratio.grid_pair(10**35),
        "gap_below_terminal_window_lower_e35": int(
            (window[0] - Q(terminal_ratio.hi, arith.GRID)) * 10**35
        ),
        "H_minus_threshold_e30": excess,
    }


def main():
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--landed-phase", type=Path, default=HERE.parent,
                        help="directory containing the landed #3807 replay.py and inputs.json")
    args = parser.parse_args()
    phase_dir = args.landed_phase.resolve()
    for name, digest in LANDED_PINS.items():
        read_pinned(phase_dir / name, digest)
    landed = SimpleNamespace(**run_path(str(phase_dir / "replay.py")))
    arith = SimpleNamespace(**run_path(str(HERE / "matched.py")))
    original = json.loads(read_pinned(HERE / "r536-phase-word-receipt.json", R536_SHA))
    audit = json.loads(read_pinned(HERE / "r546-phase-audit.json", R546_SHA))
    endpoint = json.loads(read_pinned(HERE / "endpoint-window.json", ENDPOINT_SHA))
    assert audit["PR_3807_landed"] == LANDED_COMMIT
    assert all(audit["PR_3807_blob_sha256"][name] == digest for name, digest in LANDED_PINS.items())
    assert landed.INPUTS["sources"]["r536_receipt"]["sha256"] == R536_SHA
    for name in ("landed_chart", "landed_steering"):
        ref = landed.INPUTS["sources"][name]
        read_pinned(phase_dir.parent / ref["relative_file"], ref["sha256"])

    cuts, live, earlier = rebuild_ledger(landed, original, audit["ledger"])
    phase = landed.INPUTS
    all_uppers = [Q(row["signed_upper"]) for row in phase["suffixes"].values()]
    rejected = [bound for bound in all_uppers if bound < 0]
    assert len(all_uppers) == 58 and len(rejected) == 29 and 0 not in all_uppers
    assert max(rejected) == Q(-135800973864183049592, 10**105)
    landed.check_tags(phase["suffixes"])
    native = landed.NATIVE_DFA
    assert native.SEED == (2, 1, 1, -2) and native.CENTER_SCORE_STATES == {4, 10}
    edges = native.TRANSITIONS
    even = {0}
    for _ in range(50):
        even = {target for tag in even for target in edges[tag]}
    assert even == landed.EVEN == set(audit["ledger"]["cut_tags"])

    bell = audit["bell"]
    eta = (landed.ETA_LO, landed.ETA_HI)
    assert eta == tuple(map(Q, original["strength_bracket"]))
    assert eta == tuple(map(Q, endpoint["strength_bracket"]))
    assert eta == tuple(map(Q, bell["eta_closed_bracket"]))
    scale = endpoint["dyadic_denominator"]
    assert scale == 2**128
    window = tuple(Q(n, scale) for n in endpoint["terminal_window_numerators"])
    exact = tuple(Q(n, 10**105) for n in endpoint["necessary_window_e105"])
    outer = tuple(Q(n, phase["r529_cut_grid"]) for n in phase["r529_outer_window_grid_bounds"])
    assert outer[0] <= window[0] <= exact[0] <= exact[1] <= window[1] <= outer[1]
    assert tuple(map(Q, bell["J"])) == landed.WINDOW
    assert window[0] <= landed.WINDOW[0] < landed.WINDOW[1] <= window[1]
    side_lo = (1 - landed.E_HI * arith.B) / (1 - landed.E_LO)
    side_hi = (1 + landed.E_HI * arith.B) / (1 - landed.E_HI)
    assert 0 < landed.C_LO <= landed.C_HI < side_lo <= side_hi
    assert landed.R_SEED * landed.C_LO**41 * side_lo**83 > window[1]
    assert landed.R_SEED * landed.C_HI**43 * side_hi**81 < window[0]
    arm_floor = 16 * Q(15, 16) / ((1 + Q(101, 100)**2) * (1 + arith.B)**2)
    assert 1 <= window[0] <= window[1] <= Q(101, 100) and arm_floor > 7 > 4

    guide = bell["guide_word"]
    period, ending = "31", guide[300:]
    assert guide == period*150 + ending and len(guide) == 424 and guide.count("3") == 192
    assert landed.follow(period) == 0 and landed.follow(ending) == 4
    error = arith.weighted(guide)
    assert error == 5 * Q(5, 8)**232 * Q(17, 40)**192 < Q("5e-116")
    inlets = tuple(map(Q, bell["guide_inlet_bracket"]))
    sample = arith.Enclosure(eta, window, (Q(1), Q(2)))
    left, right = [arith.trace(guide, arith.Interval(r), sample.c, sample.e)[-1][0] for r in inlets]
    assert left.hi < sample.window.lo <= sample.window.hi < right.lo
    margins = [
        (sample.window.lo - left.hi) * SCORE_GRID // arith.GRID,
        (right.lo - sample.window.hi) * SCORE_GRID // arith.GRID,
    ]
    guide_path = arith.trace(guide, arith.Interval(*inlets), sample.c, sample.e)

    cells = defaultdict(list)
    phases = defaultdict(set)
    for (suffix, z, u), n in sorted(live.items()):
        cells[suffix].append((z, u, n))
        phases[42 - suffix.count("3")].add((z, u))
    assert len(cells) == len({s[:4] for s in cells}) == 16
    counts = {k: prefix_counts(edges, k, keys) for k, keys in phases.items()}
    full, partial, residual, results = {}, {}, {}, {}
    for suffix, rows in cells.items():
        canonical = suffix.translate(landed.MIRROR)
        cut = cuts[canonical]
        box = arith.Enclosure(eta, window, cut)
        whole = matched_bound(arith, suffix, "", box, guide, guide_path, error)
        restrict = suffix.startswith("2322")
        context = matched_bound(arith, suffix, "33", box, guide, guide_path, error) if restrict else None
        delete_whole = whole["contrast_e100"][1] < 0
        if restrict:
            assert not delete_whole and context["contrast_e100"][1] == -114914980971651
        k = 42 - suffix.count("3")
        context_rows, removed_total = [], 0
        for z, u, n in rows:
            key = suffix, z, u
            matching = counts[k][z, u]
            assert all(tag in even and landed.follow(suffix, tag) == 4 for tag, _ in matching)
            assert sum(matching.values()) == n
            removed = 0
            if delete_whole:
                full[key] = removed = n
            if restrict:
                ends_33 = sum(value for (_, trailing), value in matching.items() if trailing == 2)
                # Removing the final two centers preserves the two side-pair counts.
                assert ends_33 == landed.class_sizes(48, k - 2)[z, u]
                partial[key] = removed = ends_33
                context_rows.append((z, u, removed))
            if n > removed:
                residual[key] = n - removed
            removed_total += removed
        total = sum(n for _, _, n in rows)
        results[suffix] = {
            "phase_cells": rows,
            "prior_joins": total,
            "whole_suffix_bound": whole,
            "newly_excluded_joins": removed_total,
            "residual_upper": total - removed_total,
        }
        if restrict:
            results[suffix]["prefix_ends_33"] = {**context, "phase_counts": context_rows}

    assert full.keys().isdisjoint(partial) and earlier.isdisjoint(full.keys() | partial.keys())
    assert len(full) == 32 and len({s for s, _, _ in full}) == 14 and len(partial) == 3
    worst_upper = max(row["whole_suffix_bound"]["contrast_e100"][1] for row in results.values()
                      if row["whole_suffix_bound"]["contrast_e100"][1] < 0)
    assert worst_upper == -147893484399474256
    full_count, partial_count = sum(full.values()), sum(partial.values())
    assert (full_count, partial_count) == (27_597_506, 2_238_464)
    assert sum(residual.values()) == sum(live.values()) - full_count - partial_count == 4_278_784
    residual_by_suffix = Counter()
    for (suffix, _, _), value in residual.items():
        residual_by_suffix[suffix[:4]] += value
    assert residual_by_suffix == {"1322": 3_258_624, "2322": 1_020_160}
    witness = rooted_witness(arith, landed, eta, window, cuts[WITNESS_SUFFIX.translate(landed.MIRROR)], full)

    sample_status = Counter()
    samples = audit["ledger"]["r541_sample_keys"]
    for sample in samples:
        word = sample["word"]
        key = key_for_word(landed, word)
        assert key == tuple(sample["key"]) and landed.follow(word) == 4
        if key in earlier:
            sample_status["in_previously_charged_keys"] += 1
        elif key in full or (key in partial and word[:50].endswith("33")):
            sample_status["in_newly_charged_joins"] += 1
    assert len({sample["word"] for sample in samples}) == 8
    assert sample_status == {"in_previously_charged_keys": 4, "in_newly_charged_joins": 4}

    receipt = {
        "depth": 124,
        "eta_bracket": list(map(str, eta)),
        "terminal_window_e128_binary": endpoint["terminal_window_numerators"],
        "terminal_window_denominator": scale,
        "guide": {
            "period": period, "ending": ending, "periods_in_finite_guide": 150,
            "inlet_bracket": list(map(str, inlets)), "bracketing_gap_lowers_e100": margins,
            "weighted_transfer_upper": "5e-116", "positive_arm_lower": str(arm_floor),
        },
        "previous_conditional_ceiling": sum(live.values()),
        "whole_suffix_worst_upper_e100": worst_upper,
        "physical_suffix_results": results,
        "witness": witness,
        "independent_census": {
            "root_tag": 0,
            "reachable_row_50_tags": sorted(even),
            "physical_terminal_tag": 4,
            "other_orientation_terminal_tag": 14,
            "necessary_center_count": 42,
            "prior_removed_phase_keys": len(earlier),
            "whole_suffix_phase_keys": len(full),
            "restricted_phase_keys": len(partial),
            "whole_suffix_joins_excluded": full_count,
            "restricted_joins_excluded": partial_count,
            "newly_excluded_joins": full_count + partial_count,
            "conditional_ceiling": sum(residual.values()),
            "residual_phase_counts": [[*key, n] for key, n in sorted(residual.items())],
            "r541_sample_membership": sample_status,
        },
        "provenance": {
            "landed_commit": LANDED_COMMIT,
            "landed_phase_sha256": LANDED_PINS,
            "r536_phase_receipt_sha256": R536_SHA,
            "r546_phase_audit_sha256": R546_SHA,
            "endpoint_source_sha256": endpoint["source_sha256"],
        },
    }
    print(json.dumps(receipt, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
