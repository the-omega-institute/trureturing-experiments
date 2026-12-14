"""Cover the two phase-correct rooted endings over the inherited closed band."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb
from pathlib import Path
from runpy import run_path
import sys


TARGET = Path(__file__).resolve().parent
BASE = TARGET.parents[1]
R583 = BASE / "sshx-r583-capped-exclusion-and-rooted-frontier.UFSEfunV"
PREVIOUS = R583 / "rooted-281-282-analysis"
REPLAY = PREVIOUS / "replay_rooted_281_282.py"
RECEIPT = PREVIOUS / "rooted-281-282.json"
ATTEMPT = R583 / "native-run-root/6b201f39c3bb3aeeaddfb85c/attempt-1"
CHECKOUT = R583 / "rooted-through278-port/checkout"
DEPTHS = (283, 284)
BINS = 16
WINDOW_KEYS = ("J_plus_closed", "R571_narrow_ratio_closed")
PINS = {
    TARGET / "brief.md": "520124426d02b79d917e04f22e677f1ae1708dc8aac509fbc42b9e0e90053694",
    TARGET.parent / "goal.json": "946851607e00e593386c4c53c282baf95eadea2ef0123ff64ce6e09f8b8e5086",
    REPLAY: "9f25d50588974e99127ed93fe51c82335a4708923f2387530e00324b0c2f029d",
    RECEIPT: "3afe5e8158503328b800e4360c3b7313bc1b8681e59971eeb3c2c0620e8560c2",
    PREVIOUS / "ROOTED-BOUNDARY.md": "9708133a5915e139a122ad85148d1ec3db6c0038ebd791e48b2d892078bf9dd4",
    ATTEMPT / "result.json": "0d40f7e2fd108ae15548e9e67bf3c49661fe634394b0a8051a9e0e3418422cdd",
    ATTEMPT / "status.json": "b3e99c0820a71a71a23a4095925d5c0de8ddc62081ce71993e170a877da79d7b",
    ATTEMPT / "carrier.exit": "9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa",
    ATTEMPT / "completion.sentinel": "37a40f08d8548dba289b9b0bb35bcf63b359f6d37ee86044ebc6b6da080b9ec1",
    R583 / "batch-report.json": "835d6a36cc5227f3aa5d4110b4f481f4dc7ffda4347cbb7b988cf4e910bb8714",
    CHECKOUT / "AGENTS.md": "ae9a4dc6cfd0a2efd34cd2af38882307c99886e1da4f15da927e5a589ec9c65c",
    CHECKOUT / "experiments/ch39-omega-research/AGENTS.md": "97a829bb2862f441049b749517b9a963661b8034036c74cba672d0cd290b40f6",
}


def original_inputs():
    for path, digest in PINS.items():
        assert sha256(path.read_bytes()).hexdigest() == digest, path
    r583 = run_path(str(REPLAY))
    r582, r581, prior, scope, prefix_tags, merge, pins, gate_commit = r583["original_inputs"]()
    old, status, envelope, batch = map(prior["load"], (
        RECEIPT, ATTEMPT / "status.json", ATTEMPT / "result.json", R583 / "batch-report.json",
    ))
    conclusion = envelope["conclusion"]
    assert (ATTEMPT / "carrier.exit").read_bytes() == b"0\n"
    assert (ATTEMPT / "completion.sentinel").read_bytes() == b"complete\n"
    assert (status["status"], status["stage"], status["carrier_exit"]) == ("COMPLETE", "thinking", 0)
    assert status["work_target"] == str(PREVIOUS)
    assert status["verdict"] == conclusion["verdict"] == "propose"
    for field, name in (("result_ref", "result.json"), ("completion_sentinel_ref", "completion.sentinel")):
        assert status[field] == str(ATTEMPT / name)
    assert batch["all_workers_waited"] and not batch["interrupted"]
    worker, = (w for w in batch["workers"] if w["status_ref"] == str(ATTEMPT / "status.json"))
    assert worker["runner_exit_code"] == 0 and worker["receipt_error"] is None
    assert conclusion["verification"]["artifacts"][RECEIPT.name]["sha256"] == PINS[RECEIPT]
    assert old["original_pins"] == {str(path): digest for path, digest in pins.items()}
    assert old["scope_depths"] == [281, 282]
    assert old["merge_evidence"] == merge and old["pinned_native_gate_commit"] == gate_commit
    assert all(value == old[key] == conclusion["scope"][key] for key, value in scope.items())
    assert old["depth_totals"] == conclusion["depth_totals"]
    assert old["unresolved_classes"] == conclusion["unresolved_classes"] == []
    assert all(row["weak_hits"] == 0 and row["strictly_below_threshold"] == row["routes"]
               for row in old["depth_totals"].values())
    assert old["conditional_next_possible_nonempty_depth"] == DEPTHS[0]
    assert conclusion["conditional_consequence"]["minimum_nonempty_finite_weak_hit_depth"] == DEPTHS[0]
    return r583, r582, r581, prior, scope, prefix_tags, merge, pins | PINS, gate_commit, old["model"]


def window_comparison(ratio, window):
    if ratio[0] > window[1]:
        return "above", ratio[0] - window[1]
    if ratio[1] < window[0]:
        return "below", window[0] - ratio[1]
    return "undecided", Q(0)


def refine(ratio, coarse, bin_bound, tail, prior):
    lo, hi = ratio
    if lo == hi:
        return coarse, None
    assert 0 < lo < hi
    edges = [lo + (hi-lo)*j/BINS for j in range(BINS+1)]
    assert edges[0] == lo and edges[-1] == hi
    bounds = [bin_bound((a, b)) for a, b in zip(edges[:-1], edges[1:], strict=True)]
    return min(coarse, max(bounds)), {
        "last_rows": tail,
        "passes": prior["PASSES"],
        "exact_closed_bin_edges": list(map(str, edges)),
        "exact_bin_H_upper": list(map(str, bounds)),
        "bin_H_upper": [str(prior["ceil_scaled"](value)) for value in bounds],
    }


def certify_class(r583, r582, prior, enc, independent, c, e,
                  prefix, audit_prefix, endings, windows, length, count, tags):
    grid = prior["REPORT_GRID"]
    limit = prior["LIMIT"]
    floor, ceil = prior["floor_scaled"], prior["ceil_scaled"]

    def fixed_grid_hull(values):
        return enc.I.bounds(min(v.lo for v in values), max(v.hi for v in values))

    merged, terminal = r582["joint_terminal"](prefix, endings, enc.step, fixed_grid_hull)
    audit_merged, audit_terminal = r582["joint_terminal"](
        audit_prefix, endings, lambda box, row: independent["row_step"](box, row, c, e),
        independent["hull"],
    )
    ratio, audit_ratio = prior["pair"](terminal[0], enc.grid), audit_terminal[0]
    assert max(ratio[0], audit_ratio[0]) <= min(ratio[1], audit_ratio[1]), (length, count)
    window_checks = {}
    for key, window in zip(WINDOW_KEYS, windows, strict=True):
        side, gap = window_comparison(ratio, window)
        audit_side, audit_gap = window_comparison(audit_ratio, window)
        assert side == audit_side or "undecided" in (side, audit_side), (length, count, key)
        window_checks[key] = {
            "side": side if side == audit_side else "undecided",
            "gap_lower": str(floor(min(gap, audit_gap))),
            "exact_gap_lower": str(gap),
            "rational_endpoint_exact_gap_lower": str(audit_gap),
            "integer_interval_side": side,
            "rational_endpoint_side": audit_side,
        }

    coarse = prior["score_upper"](terminal, enc.grid)
    audit_coarse = independent["upper_envelope"](audit_terminal)
    upper, audit_upper = coarse, audit_coarse
    refinement = audit_refinement = None
    if Q(max(ceil(coarse), ceil(audit_coarse)), grid) >= limit:
        tail = endings[0][-prior["TAIL_ROWS"]:]
        upper, refinement = refine(ratio, coarse, lambda cell: prior["terminal_bin_bound"](
            enc.I(*cell), tail, enc,
        ), tail, prior)
        audit_upper, audit_refinement = refine(audit_ratio, audit_coarse, lambda cell:
            r583["rational_bin_bound"](cell, tail, c, e, independent, prior["PASSES"]), tail, prior)
    consensus_upper = Q(max(ceil(upper), ceil(audit_upper)), grid)
    gap = limit - consensus_upper
    strictly_below = gap > 0
    routes_per_ending = sum(tags.values())
    assert routes_per_ending == comb(length, count)*2**(length-count)
    return {
        "row_3_count": count,
        "routes": 2*routes_per_ending,
        "routes_per_ending": routes_per_ending,
        "prefix_tag_counts_per_ending": tags,
        "prefix_box_exact_grid_numerators": [[str(v.lo), str(v.hi)] for v in prefix],
        "box_after_first_ending_row_exact_grid_numerators": [[str(v.lo), str(v.hi)] for v in merged],
        "terminal_box_exact_grid_numerators": [[str(v.lo), str(v.hi)] for v in terminal],
        "ratio_bounds": prior["display"](ratio),
        "windows": window_checks,
        "score_status": "strictly_below" if strictly_below else "undecided",
        "H_upper": str(ceil(consensus_upper)),
        "H_gap_lower": str(floor(gap)) if strictly_below else None,
        "integer_interval": {
            "coarse_exact_H_upper": str(coarse),
            "exact_H_upper": str(upper),
            "H_upper": str(ceil(upper)),
            "terminal_ratio_refinement": refinement,
        },
        "rational_endpoint_cross_check": {
            "prefix_box_exact": [[str(lo), str(hi)] for lo, hi in audit_prefix],
            "box_after_first_ending_row_exact": [[str(lo), str(hi)] for lo, hi in audit_merged],
            "terminal_box_exact": [[str(lo), str(hi)] for lo, hi in audit_terminal],
            "ratio_bounds": prior["display"](audit_ratio),
            "coarse_exact_H_upper": str(audit_coarse),
            "exact_H_upper": str(audit_upper),
            "H_upper": str(ceil(audit_upper)),
            "terminal_ratio_refinement": audit_refinement,
        },
    }


def depth_totals(classes, length, terminal_tag):
    routes = 2*3**length
    assert [row["row_3_count"] for row in classes] == list(range(length+1))
    assert sum(row["routes"] for row in classes) == routes
    assert classes[0]["routes_per_ending"] == 2**length
    assert classes[-1]["routes_per_ending"] == 1
    window_totals = {}
    for key in WINDOW_KEYS:
        by_side = Counter()
        for row in classes:
            by_side[row["windows"][key]["side"]] += row["routes"]
        assert sum(by_side.values()) == routes
        window_totals[key] = {
            "route_counts": dict(by_side),
            "gap_lower": str(min(int(row["windows"][key]["gap_lower"]) for row in classes)),
        }
    strict = sum(row["routes"] for row in classes if row["score_status"] == "strictly_below")
    closest = max(classes, key=lambda row: int(row["H_upper"]))
    return {
        "routes": routes,
        "classes": len(classes),
        "terminal_tag": terminal_tag,
        "windows": window_totals,
        "strictly_below_threshold": strict,
        "score_undecided_routes": routes - strict,
        "weak_hits": 0 if strict == routes else None,
        "refined_classes": sum(row["integer_interval"]["terminal_ratio_refinement"] is not None
                               or row["rational_endpoint_cross_check"]["terminal_ratio_refinement"] is not None
                               for row in classes),
        "closest_score_class_row_3_count": closest["row_3_count"],
        "H_upper": closest["H_upper"],
        "H_gap_lower": closest["H_gap_lower"],
        "integer_interval_H_upper": str(max(int(row["integer_interval"]["H_upper"]) for row in classes)),
        "rational_endpoint_cross_check_H_upper": str(max(
            int(row["rational_endpoint_cross_check"]["H_upper"]) for row in classes
        )),
    }


def direct_control(prefix, ending, tag, eta, native, pauli, arithmetic, prior, row_class, windows):
    """Check a full-band trajectory via the Pauli recurrence."""
    word = prefix + ending
    assert native["follow"](word) == tag
    x, a, b, z = pauli["pauli_state"](arithmetic, word, eta, native["SEED_COORDINATES"])
    grid = pauli["PAULI_GRID"]
    twice_x = arithmetic["Interval"].point(2)*x
    ratio = prior["pair"]((a+b)/twice_x, grid)
    side_checks = {}
    for key, window in zip(WINDOW_KEYS, windows, strict=True):
        side, gap = window_comparison(ratio, window)
        class_side = row_class["windows"][key]["side"]
        assert class_side == side or "undecided" in (class_side, side)
        side_checks[key] = {"side": side, "exact_gap_lower": str(gap)}
    bell, extra = twice_x+a+b, x+z
    assert min(bell.lo, extra.lo) > 0
    bell_sq, extra_sq = bell*bell, extra*extra
    score = (Q(max(bell_sq.lo, extra_sq.lo), grid), Q(max(bell_sq.hi, extra_sq.hi), grid))
    upper = Q(int(row_class["H_upper"]), prior["REPORT_GRID"])
    assert score[0] <= upper
    chart_lo, chart_hi = [Q(int(v), prior["REPORT_GRID"]) for v in row_class["ratio_bounds"]]
    assert max(chart_lo, ratio[0]) <= min(chart_hi, ratio[1])
    return {
        "physical_word": word, "physical_prefix": prefix, "terminal_tag": tag,
        "ratio_bounds": prior["display"](ratio), "windows": side_checks,
        "H_envelope_bounds": prior["display"](score), "H_compare_upper": str(score[1]),
        "direct_upper_below_threshold": score[1] < prior["LIMIT"],
        "chart_contains_direct_ratio": chart_lo <= ratio[0] <= ratio[1] <= chart_hi,
    }


def verify():
    if sys.flags.optimize:
        raise RuntimeError("Run without -O so certificate assertions are enabled")
    r583, r582, r581, prior, scope, compatible_tags, merge, pins, gate_commit, model = original_inputs()
    chart, native, pauli, arithmetic, independent = map(lambda path: run_path(str(path)), (
        prior["MATCHED"], prior["NATIVE"], prior["R573"] / "verify_rooted.py",
        prior["PAULI"], r581["INDEPENDENT"],
    ))
    initial, tags, successors, positive, negative, forms, seed, _ = independent["native_subsets"]()
    native_checks = prior["native_quotient"](native)
    assert native["SEED"] == tuple(scope["seed"]) and native["CENTER_SCORE_STATES"] == {4, 10}
    root = tuple(map(Q, scope["root_chart"]))
    assert root == independent["pauli_chart"](seed)
    eta = tuple(map(Q, scope["eta_closed"]))
    c, e, invariant = independent["band_guards"](eta)
    assert c == tuple(map(Q, scope["retention_c_closed"]))
    point_controls = independent["point_controls"](eta, seed)
    arithmetic["Interval"].point.__globals__["GRID"] = pauli["PAULI_GRID"]
    windows = [tuple(map(Q, scope[key])) for key in WINDOW_KEYS]
    assert windows[0][0] < windows[1][0] < windows[1][1] < windows[0][1]
    enc = chart["Enclosure"](eta, windows[0], windows[0])
    root_box = tuple(enc.I(v) for v in root)
    for row in "123":
        assert chart["step"](root, row, Q(1), Q(0)) == root
    assert prior["score_upper"](root_box, enc.grid) == prior["LIMIT"] == Q(scope["squared_threshold"])
    assert 2*seed[0]+seed[1]+seed[2] == Q(14, 5)

    boxes = {0: root_box}
    counts = Counter({(0, scope["root_tag"]): 1})
    audit_boxes = {0: tuple(map(independent["point"], root))}
    subset_counts = Counter({(0, initial): 1})
    groups, totals, unresolved = [], {}, []
    prefix_updates = ending_updates = 0
    suffix_length = scope["suffix_length"]
    normalized = scope["normalized_endings"]
    assert [word[:3] for word in normalized] == ["131", "231"]
    assert all(len(word) == suffix_length == 257 and word.count("3") == 88 for word in normalized)
    assert normalized[0][1:] == normalized[1][1:]
    for length in range(1, max(DEPTHS)-suffix_length+1):
        prefix_updates += 3*len(boxes)
        boxes, counts = prior["prefix_layer"](boxes, counts, enc, native["TRANSITIONS"])
        audit_boxes, subset_counts = independent["advance_prefix"](
            audit_boxes, subset_counts, c, e, successors,
        )
        depth = length+suffix_length
        if depth not in DEPTHS:
            continue
        assert sorted(boxes) == sorted(audit_boxes) == list(range(length+1))
        odd = bool(depth % 2)
        terminal_tag = 10 if odd else 4
        endings = [word.translate(prior["MIRROR"]) if odd else word for word in normalized]
        prefix_tags = sorted({tag for _, tag in counts})
        assert prefix_tags == compatible_tags["odd" if odd else "even"]
        audit_counts = Counter()
        for (count, subset), number in subset_counts.items():
            audit_counts[count, tags[subset]] += number
        assert audit_counts == counts
        prefix_sets = {subset for _, subset in subset_counts}
        frames = []
        for ending in endings:
            assert {native["follow"](ending, tag) for tag in prefix_tags} == {terminal_tag}
            frames.append(independent["check_ending_frames"](
                ending, prefix_sets, tags, successors, positive, negative, forms, depth,
            ))
        assert frames[0] == frames[1] and frames[0]["correct_tag"] == terminal_tag
        assert frames[0]["terminal_frame_subsets"] == 1

        classes = []
        for count in range(length+1):
            tag_counts = {tag: number for (k, tag), number in sorted(counts.items()) if k == count}
            row_class = certify_class(
                r583, r582, prior, enc, independent, c, e, boxes[count], audit_boxes[count],
                endings, windows, length, count, tag_counts,
            )
            classes.append(row_class)
            undecided_checks = [key for key, record in row_class["windows"].items()
                                if record["side"] == "undecided"]
            if row_class["score_status"] == "undecided":
                undecided_checks.append("score")
            if undecided_checks:
                unresolved.append({
                    "depth": depth, "row_3_count": count, "routes": row_class["routes"],
                    "undecided_checks": undecided_checks,
                })
        ending_updates += len(classes)*(suffix_length+1)
        totals[depth] = depth_totals(classes, length, terminal_tag)
        controls = []
        for ending in endings:
            for count in (0, 8, 9, 10, length):
                prefix = "3"*count + ("12"*length)[:length-count]
                assert len(prefix) == length and prefix.count("3") == count
                controls.append(direct_control(prefix, ending, terminal_tag, eta, native, pauli,
                                               arithmetic, prior, classes[count], windows))
        groups.append({
            "depth": depth, "prefix_length": length, "physical_endings": endings,
            "reachable_prefix_tags": prefix_tags, "native_frame_checks_per_ending": frames,
            "classes": classes, "pauli_controls": controls,
        })
    assert tuple(totals) == DEPTHS
    next_depth = next((d for d in DEPTHS if totals[d]["score_undecided_routes"]), DEPTHS[-1]+1)
    return {
        "issue": 8453, "scope_depths": DEPTHS, **scope,
        "model": model,
        "report_grid": prior["REPORT_GRID"], "arithmetic_grid": str(enc.grid),
        "rational_endpoint_cross_check_grid": str(independent["GRID"]),
        "pauli_control_grid": str(pauli["PAULI_GRID"]),
        "chart_updates_per_method": {"prefix": prefix_updates, "joint_ending": ending_updates},
        "refinement": {"bins": BINS, "passes": prior["PASSES"], "tail_length": prior["TAIL_ROWS"]},
        "native_checks": native_checks, "exact_point_controls": point_controls,
        "full_retention_absolute_score": "14/5", "empty_word_absolute_score": "14/5",
        "shape_guards": invariant, "groups": groups, "depth_totals": totals,
        "unresolved_classes": unresolved,
        "conditional_next_possible_nonempty_depth": next_depth,
        "pinned_native_gate_commit": gate_commit,
        "merge_evidence": merge,
        "original_pins": {str(path): digest for path, digest in sorted(pins.items())},
    }


if __name__ == "__main__":
    print(json.dumps(verify(), sort_keys=True, indent=2, allow_nan=False))
