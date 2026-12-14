"""Certify the rooted 281–282 cylinders with two outward interval calculations."""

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
R582 = BASE / "sshx-r582-sextic-and-degree-drops.2k1l6016"
PREVIOUS = R582 / "rooted-279-280-analysis"
ATTEMPT = R582 / "native-run-root/6b201b8e5fc27ee1e7c7bbba/attempt-1"
REPLAY = PREVIOUS / "replay_rooted_279_280.py"
RECEIPT = PREVIOUS / "rooted-279-280.json"
LOWER_PHASE = BASE / "8453-sextic-lower-edge-root.nTa19irO/proof.md"
DEPTHS = (281, 282)
BINS = 4
PINS = {
    TARGET / "brief.md": "cdde1108eeeb1cedc21750968942da43197c14fb46c042a5b89c33253c7b5eb5",
    TARGET.parent / "goal.json": "32a5e28fafd631ba8148923e62482839b04e3cd147857e4c7e1dbedc9912cdc1",
    REPLAY: "38967d1364ba02f3c4e8105d3cc2591bf0a93fa105f85db5df7ec0122c3d445f",
    RECEIPT: "508587234b72c55aff237b5cace2866a5499fa6b108be7a62b4c9327cd9013fa",
    ATTEMPT / "result.json": "d3a3650d990f73a6e09c676d72fc71288e8d595cbb96422ed5eed8845c173b4d",
    ATTEMPT / "status.json": "9f7d84af9e392cce32d2d97d3f174caf8f3fdf011a8bf735015058bcf57c9783",
    ATTEMPT / "carrier.exit": "9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa",
    ATTEMPT / "completion.sentinel": "37a40f08d8548dba289b9b0bb35bcf63b359f6d37ee86044ebc6b6da080b9ec1",
    R582 / "batch-report.json": "5f749bc84a3beed9f719bf473e0b7e5f38db2778398ba6fd27703bc1c61f5a24",
    LOWER_PHASE: "9121e8ed98d6067200100ef92e8bce791f04511a3aae2d044002db119b161905",
}


def original_inputs():
    for path, digest in PINS.items():
        assert sha256(path.read_bytes()).hexdigest() == digest, path
    r582 = run_path(str(REPLAY))
    r581, prior, scope, prefix_tags, merge, pins, gate_commit = r582["original_inputs"]()
    old, status, envelope, batch = map(prior["load"], (
        RECEIPT, ATTEMPT / "status.json", ATTEMPT / "result.json", R582 / "batch-report.json",
    ))
    conclusion = envelope["conclusion"]
    assert (ATTEMPT / "carrier.exit").read_bytes() == b"0\n"
    assert (ATTEMPT / "completion.sentinel").read_bytes() == b"complete\n"
    assert (status["status"], status["stage"], status["carrier_exit"]) == ("COMPLETE", "thinking", 0)
    assert (status["result_ref"], status["completion_sentinel_ref"]) == tuple(
        str(ATTEMPT / name) for name in ("result.json", "completion.sentinel")
    )
    assert status["verdict"] == conclusion["verdict"] == "propose"
    assert batch["all_workers_waited"] and not batch["interrupted"]
    worker, = (w for w in batch["workers"] if w["status_ref"] == str(ATTEMPT / "status.json"))
    assert worker["runner_exit_code"] == 0 and worker["receipt_error"] is None
    assert conclusion["verification"]["artifacts"][RECEIPT.name]["sha256"] == PINS[RECEIPT]
    assert old["scope_depths"] == [279, 280]
    assert old["depth_totals"] == conclusion["depth_totals"]
    assert old["conditional_next_possible_nonempty_depth"] == DEPTHS[0]
    assert conclusion["conditional_consequence"]["minimum_nonempty_finite_weak_hit_depth"] == DEPTHS[0]
    assert all(row["weak_hits"] == 0 and row["strictly_below_threshold"] == row["routes"]
               for row in old["depth_totals"].values())
    assert all(value == old[key] == conclusion["scope"][key] for key, value in scope.items())
    assert old["merge_evidence"] == merge
    return r582, r581, prior, scope, prefix_tags, merge, pins | PINS, gate_commit


def rational_bin_bound(terminal_ratio, tail, c, e, independent, passes):
    """Propagate exact rational inverse gains and outward forward shapes."""
    shapes = [independent["SHAPE"]] * (len(tail) + 1)
    ratios = [terminal_ratio] * (len(tail) + 1)
    for _ in range(passes):
        for index in reversed(range(len(tail))):
            row = tail[index]
            if row == "3":
                gain_lo, gain_hi = c
            else:
                sign = 1 if row == "1" else -1
                h_lo, h_hi = sorted(sign * h for h in shapes[index][2])
                e_lo, e_hi = e
                assert min(h_lo, h_hi) > -1 and 0 < e_lo <= e_hi < 1
                gain_lo = (1 + e_lo*h_lo)/(1-e_lo)
                gain_hi = (1 + e_hi*h_hi)/(1-e_hi)
            assert 0 < gain_lo <= gain_hi
            lo, hi = ratios[index + 1]
            ratios[index] = lo/gain_hi, hi/gain_lo
        for index, row in enumerate(tail):
            shapes[index + 1] = independent["row_step"]((ratios[index], *shapes[index]), row, c, e)[1:]
    return independent["upper_envelope"]((terminal_ratio, *shapes[-1]))


def refine(ratio, upper, bound, prior):
    if upper < prior["LIMIT"]:
        return upper, None
    lo, hi = ratio
    assert 0 < lo < hi
    edges = [lo + (hi-lo)*j/BINS for j in range(BINS+1)]
    bounds = [bound((a, b)) for a, b in zip(edges[:-1], edges[1:], strict=True)]
    assert edges[0] == lo and edges[-1] == hi
    return min(upper, max(bounds)), {
        "exact_closed_bin_edges": list(map(str, edges)),
        "exact_bin_H_upper": list(map(str, bounds)),
        "bin_H_upper": [str(prior["ceil_scaled"](value)) for value in bounds],
    }


def certify_class(r582, prior, enc, independent, c, e, prefix, audit_prefix,
                  endings, windows, length, count, tags):
    grid = prior["REPORT_GRID"]
    floor, ceil = prior["floor_scaled"], prior["ceil_scaled"]
    merged, terminal = r582["joint_terminal"](
        prefix, endings, enc.step,
        lambda values: enc.I.bounds(min(v.lo for v in values), max(v.hi for v in values)),
    )
    _, audit_terminal = r582["joint_terminal"](
        audit_prefix, endings, lambda box, row: independent["row_step"](box, row, c, e),
        independent["hull"],
    )
    ratio, audit_ratio = prior["pair"](terminal[0], enc.grid), audit_terminal[0]
    side = "above" if count <= 8 else "below"
    distances = [prior["window_distance"](ratio, window) for window in windows]
    audit_distances = [prior["window_distance"](audit_ratio, window) for window in windows]
    assert all(direction == side and gap > 0 for direction, gap in distances + audit_distances)
    tail = endings[0][-prior["TAIL_ROWS"]:]
    coarse = prior["score_upper"](terminal, enc.grid)
    audit_coarse = independent["upper_envelope"](audit_terminal)
    upper, refinement = refine(
        ratio, coarse, lambda cell: prior["terminal_bin_bound"](enc.I(*cell), tail, enc), prior,
    )
    audit_upper, audit_refinement = refine(
        audit_ratio, audit_coarse,
        lambda cell: rational_bin_bound(cell, tail, c, e, independent, prior["PASSES"]), prior,
    )
    assert (refinement is not None) == (audit_refinement is not None) == (length == 24 and count == 8)
    assert Q(max(ceil(upper), ceil(audit_upper)), grid) < prior["LIMIT"], (length, count)
    routes_per_ending = sum(tags.values())
    assert routes_per_ending == comb(length, count)*2**(length-count)
    return {
        "row_3_count": count,
        "routes": 2*routes_per_ending,
        "routes_per_ending": routes_per_ending,
        "prefix_tag_counts_per_ending": tags,
        "prefix_box": [v.grid_pair(grid) for v in prefix],
        "box_after_first_ending_row": [v.grid_pair(grid) for v in merged],
        "terminal_box_exact_grid_numerators": [[str(v.lo), str(v.hi)] for v in terminal],
        "ratio_bounds": prior["display"](ratio),
        "ratio_side": side,
        "J_plus_gap_lower": str(floor(distances[0][1])),
        "R571_window_gap_lower": str(floor(distances[1][1])),
        "coarse_H_upper": str(ceil(coarse)),
        "H_upper": str(ceil(upper)),
        "H_gap_lower": str(floor(prior["LIMIT"]-Q(ceil(upper), grid))),
        "terminal_ratio_refinement": refinement,
        "rational_endpoint_cross_check": {
            "terminal_box_exact": [[str(lo), str(hi)] for lo, hi in audit_terminal],
            "ratio_bounds": prior["display"](audit_ratio),
            "J_plus_gap_lower": str(floor(audit_distances[0][1])),
            "R571_window_gap_lower": str(floor(audit_distances[1][1])),
            "coarse_H_upper": str(ceil(audit_coarse)),
            "H_upper": str(ceil(audit_upper)),
            "terminal_ratio_refinement": audit_refinement,
        },
    }


def depth_totals(classes, length, terminal_tag):
    by_side = Counter()
    for row in classes:
        by_side[row["ratio_side"]] += row["routes"]
    routes = 2*3**length
    assert sum(by_side.values()) == routes
    assert classes[0]["routes_per_ending"] == 2**length
    assert classes[-1]["routes_per_ending"] == 1
    totals = {
        "routes": routes, "classes": len(classes), "terminal_tag": terminal_tag,
        "ratio_side_counts": dict(by_side), "J_plus_intersections": 0,
        "R571_window_intersections": 0, "strictly_below_threshold": routes,
        "weak_hits": 0, "unclassified_routes": 0,
        "refined_classes": sum(row["terminal_ratio_refinement"] is not None for row in classes),
        "closest_score_class_row_3_count": max(classes, key=lambda row: int(row["H_upper"]))["row_3_count"],
        "rational_endpoint_cross_check_H_upper": str(max(
            int(row["rational_endpoint_cross_check"]["H_upper"]) for row in classes
        )),
    }
    for key, extremum in (("J_plus_gap_lower", min), ("R571_window_gap_lower", min),
                          ("H_gap_lower", min), ("H_upper", max)):
        totals[key] = str(extremum(int(row[key]) for row in classes))
    return totals


def verify():
    if sys.flags.optimize:
        raise RuntimeError("Run without -O so certificate assertions are enabled")
    r582, r581, prior, scope, compatible_tags, merge, pins, gate_commit = original_inputs()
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
    windows = [tuple(map(Q, scope[key])) for key in ("J_plus_closed", "R571_narrow_ratio_closed")]
    assert windows[0][0] < windows[1][0] < windows[1][1] < windows[0][1]
    enc = chart["Enclosure"](eta, windows[0], windows[0])
    root_box = tuple(enc.I(v) for v in root)
    for row in "123":
        assert chart["step"](root, row, Q(1), Q(0)) == root
    assert prior["score_upper"](root_box, enc.grid) == prior["LIMIT"]
    assert 2*seed[0]+seed[1]+seed[2] == Q(14, 5)

    boxes = {0: root_box}
    counts = Counter({(0, scope["root_tag"]): 1})
    audit_boxes = {0: tuple(map(independent["point"], root))}
    subset_counts = Counter({(0, initial): 1})
    groups, totals = [], {}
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

        classes = []
        for count in range(length+1):
            tag_counts = {tag: number for (k, tag), number in sorted(counts.items()) if k == count}
            classes.append(certify_class(
                r582, prior, enc, independent, c, e, boxes[count], audit_boxes[count],
                endings, windows, length, count, tag_counts,
            ))
        ending_updates += len(classes)*(suffix_length+1)
        totals[depth] = depth_totals(classes, length, terminal_tag)

        controls = []
        for ending in endings:
            for count in (0, 7, 8, 9, length):
                prefix = "3"*count + ("12"*length)[:length-count]
                assert len(prefix) == length and prefix.count("3") == count
                controls.append(r582["pauli_control"](
                    prefix, ending, terminal_tag, eta, native, pauli, arithmetic, prior,
                    classes[count], int(totals[depth]["H_upper"]), windows,
                ))
        groups.append({
            "depth": depth, "prefix_length": length, "physical_endings": endings,
            "reachable_prefix_tags": prefix_tags, "native_frame_checks_per_ending": frames,
            "classes": classes, "pauli_controls": controls,
            "refinement_last_rows": endings[0][-prior["TAIL_ROWS"]:] if totals[depth]["refined_classes"] else None,
        })
    assert tuple(totals) == DEPTHS and [v["refined_classes"] for v in totals.values()] == [1, 0]
    return {
        "issue": 8453, "scope_depths": DEPTHS, **scope,
        "model": {
            "reader": "ZZ+ZX+XZ-XX", "row_alphabet": ["1", "2", "3"],
            "shared_retention": "One c=1-eta is used for the whole chronological word.",
            "row_step": "Pinch, then square and normalize by the trace.",
            "coverage_unit": "Chronological row words with either inherited phase-correct ending.",
        },
        "report_grid": prior["REPORT_GRID"], "arithmetic_grid": str(enc.grid),
        "rational_endpoint_cross_check_grid": str(independent["GRID"]),
        "pauli_control_grid": str(pauli["PAULI_GRID"]),
        "chart_updates_per_method": {
            "prefix": prefix_updates, "joint_ending": ending_updates,
            "refinement_forward": BINS*prior["PASSES"]*prior["TAIL_ROWS"],
        },
        "refinement": {"bins": BINS, "passes": prior["PASSES"], "tail_length": prior["TAIL_ROWS"]},
        "native_checks": native_checks, "exact_point_controls": point_controls,
        "full_retention_absolute_score": "14/5", "empty_word_absolute_score": "14/5",
        "shape_guards": invariant, "groups": groups, "depth_totals": totals,
        "unresolved_classes": [],
        "conditional_next_possible_nonempty_depth": DEPTHS[-1]+1,
        "pinned_native_gate_commit": gate_commit,
        "merge_evidence": merge,
        "root_lower_phase_proof": {"path": str(LOWER_PHASE), "role": "Separate asymptotic claim"},
        "original_pins": {str(path): digest for path, digest in sorted(pins.items())},
    }


if __name__ == "__main__":
    print(json.dumps(verify(), sort_keys=True, indent=2, allow_nan=False))
