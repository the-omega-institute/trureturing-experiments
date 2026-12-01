#!/usr/bin/env python3
"""Certify and score the public, stratified 24-row Gram-parity holdout."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
import json
import os
from pathlib import Path
from statistics import median
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import flint
from flint import acb, arb, ctx
import numpy


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
REPLAY = "experiments/ch39-omega-research/replay"
STEM = "ch39-gram-parity-33554433"
FREEZE = "dcd1e120dbd960892ec9dc5982e8c496801f965c"
SCORER = "449387cddddd8cf00e9705a3a97506bbb698f028"
SCORER_NAME = "ch39-ranked-saddle-8388609-reveal.py"
SCORER_HASH = "0d4ccda072142dccd968e21c55a0cb9967f9578a03637e7975d2781318bf8d3c"
FROZEN_HASHES = {
    "json": "a6c1dbdba8800077515d1299ce29f266c20af3c4986025bbde43922b916870e5",
    "md": "7a4def59513d3e5c329efa5adf4157fa33c1c99a8a1b4cea43a1734223ab8a10",
    "py": "22409f21c48f4da92aa9b9fb82bc1000f5d283fe086d16f7ec49347451a9e246",
}
FROZEN_BYTES = 2242074
GUARD_SCALE = 2**64
BITS = (7, 40)
WORDS = tuple(f"word_2^-{bits}" for bits in BITS)
LABELS = ("gauge", "F1", "F1_is_3", "joint")
GROUPS = ("flagged", "unflagged")
RH = {
    "declaration": "D5/S3/Zeros/GRH.riemannHypothesis",
    "statement_id": "sha256:60694d5bbe85cd01f919041e52f62fab328cf47e9944541cef125df02fef5182",
    "trureturing_commit": "9a55199d10c44245480ca1bb7c7110aa9a7e70bb",
    "role": "Frozen critical-line theorem for the surrounding spectral interpretation. "
            "Here absolute rank and simplicity follow from whole-strip endpoint counts "
            "and Hardy signs, without an RH-based indexing assumption.",
}


def canonical(record):
    return json.dumps(record, sort_keys=True, ensure_ascii=True, allow_nan=False,
                      separators=(",", ":")).encode("ascii") + b"\n"


def load_inputs(directory):
    sources = {}
    env = dict(os.environ, GIT_NO_LAZY_FETCH="1", GIT_OPTIONAL_LOCKS="0")

    def pinned(commit, name, expected):
        data = check_output(["git", "show", f"{commit}:{REPLAY}/{name}"], cwd=REPO, env=env)
        if sha256(data).hexdigest() != expected:
            raise ValueError(f"fixed SHA-256 mismatch for {name}")
        sources[name] = {"commit": commit, "sha256": expected}
        return data

    def load_module(name, data):
        path = str(HERE / name)
        module = {"__file__": path, "__name__": "_pinned_replay"}
        exec(compile(data, path, "exec"), module)
        return module

    blobs = {suffix: pinned(FREEZE, f"{STEM}-frozen.{suffix}", expected)
             for suffix, expected in FROZEN_HASHES.items()}
    prior = load_module(SCORER_NAME, pinned(SCORER, SCORER_NAME, SCORER_HASH))
    forecast = json.loads(blobs["json"])
    assert len(blobs["json"]) == FROZEN_BYTES and canonical(forecast) == blobs["json"]
    assert forecast["format"] == f"{STEM}-frozen/v1" and forecast["stage"] == "forecast"
    frozen = load_module(f"{STEM}-frozen.py", blobs["py"])
    assert forecast["score_plan"] == frozen["score_plan"]()
    flint.acb = frozen["FiniteAcb"]
    try:
        fixed, saddle, _, native, model_sources = frozen["load_sources"](directory)
    finally:
        flint.acb = acb
    assert model_sources == forecast["source_sha256"]
    assert fixed["BUNDLE_HASH"] == forecast["native_bundle_sha256"]
    return forecast, fixed, saddle, native, prior, frozen["FiniteAcb"], sources | model_sources


def verify_frozen_rows(forecast, fixed, prior):
    rule = forecast["selection_rule"]
    rows = forecast["rows"]
    assert forecast["score_plan"]["fixed_denominators"] == {"all": 24, **dict.fromkeys(GROUPS, 12)}
    assert Counter(r["group"] for r in rows) == dict.fromkeys(GROUPS, 12)
    ranks = [row["n"] for row in rows]
    assert all(b - a >= rule["minimum_target_distance_inclusive"] for a, b in pairwise(ranks))
    ledger = [r for r in forecast["selection"] if r["selection_status"] == "selected"]
    assert [r["n"] for r in ledger] == rule["selected_in_hash_order"]
    for row, selected in zip(rows, sorted(ledger, key=lambda r: r["n"]), strict=True):
        n, anchor, window, corrected = (row[k] for k in ("n", "anchor", "window", "corrected"))
        m, upper = (n + offset for offset in rule["lower_and_upper_gram_offsets"])
        assert selected["n"] == n == row["nominal_rank"]
        assert selected["hash"] == row["selection_hash"] == sha256(
            f'{rule["hash_prefix_ascii"]}{n}'.encode("ascii")).hexdigest()
        assert selected["hash_position"] == row["hash_position"] and selected["anchor"] == anchor
        assert window["lower_gram_index"] == anchor["m"] == m and window["upper_gram_index"] == upper
        assert window["nominal_count_at_lower_gram"] == anchor["nominal_count"] == m + 1
        assert anchor["expected_sign"] == (-1)**(m % 2)
        lo, hi = anchor["model_value_interval_ticks_2^-96"]
        assert lo <= hi
        assert anchor["model_sign"] == (1 if lo > 0 else -1 if hi < 0 else None)
        assert anchor["flag"] == (anchor["model_sign"] != anchor["expected_sign"])
        assert row["group"] == ("flagged" if anchor["flag"] else "unflagged")
        cells = window["cells"]
        assert anchor["guard_ticks_2^-64"] == cells[0]["gram_guards_ticks_2^-64"][0]
        cumulative, ranked_root = m + 1, None
        for gram, cell in enumerate(cells, m):
            assert cell["gram_left_index"] == gram and cell["gram_right_index"] == gram + 1
            rank_state = cell["rank_state"]
            if rank_state is None:
                break
            roots = cell["roots"]
            assert len(roots) == cell["root_count"]
            after = cumulative + len(roots)
            assert (rank_state["before"], rank_state["after"]) == (cumulative, after)
            if cumulative < n <= after:
                ordinal = n - cumulative
                ranked_root = roots[ordinal - 1]["bracket_ticks_2^-64"]
                assert (corrected["gram_left_index"], corrected["gram_right_index"],
                        corrected["root_ordinal_in_cell"]) == (gram, gram + 1, ordinal)
            cumulative = after
        assert corrected["bracket_ticks_2^-64"] == ranked_root
        if ranked_root is not None:
            bracket = prior["points"](ranked_root, GUARD_SCALE)
            for key, bits in zip(WORDS, BITS, strict=True):
                assert corrected[key] == fixed["round_interval"](bracket, bits, prior["integer"])
        prior["validate_labels"](row["native"])
        word = corrected["word_2^-40"]
        if word is not None:
            witness = forecast["native_readouts_by_word_2^-40"][str(word)]
            prior["validate_labels"](witness)
            assert all(row["native"][field] == witness[field] for field in LABELS)


def certify_anchor(row, phase, prior):
    anchor = row["anchor"]
    proof = prior["anchor_diagnostic"]({
        "anchor": {"gram_index": anchor["m"], "nominal_count": anchor["nominal_count"]},
        "cells": row["window"]["cells"],
    }, phase)
    ends = proof["endpoint_ticks_2^-64"]
    assert ends == anchor["guard_ticks_2^-64"]
    left, right = prior["points"](ends, GUARD_SCALE)
    m = anchor["m"]
    assert left < right
    proof["theta_minus_m_pi_endpoint_ticks_1e-30"] = [
        prior["ticks"](phase.theta(t) - m * phase.pi, 10**30) for t in (left, right)]
    proof["theta_derivative_guard_ticks_1e-30"] = prior["ticks"](phase.speed(left.union(right)), 10**30)
    count = proof["true_count"]
    signs = proof["endpoint_hardy_signs"]
    actual_sign = signs[0] if count is not None and signs[0] == signs[1] else None
    if actual_sign is not None:
        assert actual_sign == (-1)**((count + 1) % 2)
        assert (actual_sign != anchor["expected_sign"]) == bool(proof["true_minus_nominal"] % 2)
    agreement = None if actual_sign is None else actual_sign == anchor["model_sign"]
    return {**proof, "actual_hardy_sign": actual_sign, "finite_model_hardy_sign_agrees": agreement,
            "hardy_sign_reason": None if actual_sign is not None else "strict_equal_signs_not_certified"}


def intervals_and_errors(row):
    truth, corrected = row["truth"], row["corrected"]
    errors = {key: None if None in (corrected[key], truth[key]) else corrected[key] - truth[key]
              for key in WORDS}
    absolute = {key: None if error is None else abs(error) for key, error in errors.items()}
    model = corrected["bracket_ticks_2^-64"]
    actual = truth["certificate"]["endpoint_ticks_2^-64"] if truth["index_reason"] is None else None
    root_difference = None if model is None or actual is None else [
        model[0] - actual[1], model[1] - actual[0]]
    return {"signed_word_errors_predicted_minus_true": errors, "absolute_word_errors": absolute,
            "signed_model_root_minus_true_ordinate_ticks_2^-64": root_difference}


def compare(rows, truth_field, prediction_field, field, ratio):
    classes = {key: [] for key in ("matches", "misses", "prediction_only_missing",
                                  "truth_only_missing", "both_missing")}
    for row in rows:
        truth, prediction = row[truth_field][field], row[prediction_field][field]
        if prediction is None:
            key = "both_missing" if truth is None else "prediction_only_missing"
        elif truth is None:
            key = "truth_only_missing"
        else:
            key = "matches" if truth == prediction else "misses"
        classes[key].append(row["n"])
    counts = {key: len(indices) for key, indices in classes.items()}
    paired = counts["matches"] + counts["misses"]
    planned = len(rows)
    return {
        "planned": planned, "counts": counts, "indices": classes, "paired": paired,
        "prediction_coverage": ratio(paired + counts["truth_only_missing"], planned),
        "truth_coverage": ratio(paired + counts["prediction_only_missing"], planned),
        "paired_coverage": ratio(paired, planned),
        "matches_over_planned": ratio(counts["matches"], planned),
        "matches_over_paired": ratio(counts["matches"], paired),
    }


def exact_median(values):
    if not values:
        return None
    # Work in exact arithmetic even for an even-sized sample.
    return str(median([Fraction(value) for value in values]))


def even_severity(rows):
    even = [row for row in rows if row["parity_truth"] == "even"]
    histogram = Counter(row["anchor_truth"]["true_minus_nominal"] for row in even)
    magnitudes = [abs(delta) for delta in histogram.elements()]
    result = {
        "signed_displacement_histogram": histogram,
        "absolute_displacement_counts": {
            "0": magnitudes.count(0), "2": magnitudes.count(2), "4": magnitudes.count(4),
            ">=6": sum(value >= 6 for value in magnitudes),
        },
        "even_count": len(even), "median_absolute_displacement": exact_median(magnitudes),
        "max_absolute_displacement": max(magnitudes, default=None),
    }
    for stratum, zero in (("zero", True), ("nonzero_even", False)):
        subset = [row for row in even if (row["anchor_truth"]["true_minus_nominal"] == 0) == zero]
        per_word = {}
        for key in WORDS:
            available = [row["absolute_word_errors"][key] for row in subset
                         if row["absolute_word_errors"][key] is not None]
            per_word[key] = {
                "paired": len(available), "unavailable": len(subset) - len(available),
                "median_absolute_ticks": exact_median(available), "max_absolute_ticks": max(available, default=None),
                "miss_indices": [row["n"] for row in subset if row["absolute_word_errors"][key] not in (None, 0)],
            }
        result[stratum] = {"indices": [row["n"] for row in subset], "severity": per_word}
    result["nonzero_even_rows"] = [
        {"n": row["n"], "delta": row["anchor_truth"]["true_minus_nominal"],
         "absolute_delta": abs(row["anchor_truth"]["true_minus_nominal"]),
         "signed_word_errors": row["signed_word_errors_predicted_minus_true"],
         "absolute_word_errors": row["absolute_word_errors"]}
        for row in even if row["anchor_truth"]["true_minus_nominal"] != 0
    ]
    return result


def score(rows, ratio):
    planned = len(rows)
    parity = {state: [r["n"] for r in rows if r["parity_truth"] == state]
              for state in ("odd", "even", None)}
    odd = len(parity["odd"])
    resolved = planned - len(parity[None])
    sign_comparisons = {state: [r["n"] for r in rows if r["parity_agrees"] is state]
                        for state in (True, False, None)}
    physical = {}
    for label in LABELS:
        scores = compare(rows, "truth", "native", label, ratio)
        states = sorted({r[side][label] for r in rows for side in ("truth", "native")} - {None})
        if label != "F1":
            states = [0, 1]
        states.append(None)
        cases = {(t, p): [] for t in states for p in states}
        for row in rows:
            cases[row["truth"][label], row["native"][label]].append(row["n"])
        matrix = [[cases[t, p] for p in states] for t in states]
        scores.update({"truth_row_and_prediction_column_order": states,
                       "confusion_matrix": [[len(cell) for cell in line] for line in matrix],
                       "confusion_indices": matrix})
        if label != "F1":
            tn, fp, fn, tp, abstain = (len(cases[pair])
                                      for pair in ((0, 0), (0, 1), (1, 0), (1, 1), (1, None)))
            scores.update({
                "false_positive_indices": cases[0, 1], "false_negative_indices": cases[1, 0],
                "false_positive_rate": ratio(fp, tn + fp),
                "false_negative_rate": ratio(fn, tp + fn), "recall": ratio(tp, tp + fn),
                "false_negative_rate_including_abstentions": ratio(fn + abstain, tp + fn + abstain),
                "truth_positive_prediction_abstention_indices": cases[1, None],
            })
        physical[label] = scores
    return {
        "planned": planned, "indices": [r["n"] for r in rows],
        "absolute_ranks_certified": ratio(sum(r["truth"]["index_reason"] is None for r in rows), planned),
        "actual_hardy_and_parity_agreement": {key: sign_comparisons[state] for key, state in
                                              (("agree", True), ("disagree", False), ("unresolved", None))},
        "parity_truth_indices": {str(key) if key else "unresolved": value for key, value in parity.items()},
        "parity_truth_counts": [odd, len(parity["even"]), planned - resolved],
        "parity_agreement_over_planned": ratio(len(sign_comparisons[True]), planned),
        "parity_agreement_over_certified": ratio(len(sign_comparisons[True]), resolved),
        "odd_over_planned": ratio(odd, planned), "odd_over_certified": ratio(odd, resolved),
        "height_words": {key: compare(rows, "truth", "corrected", key, ratio) for key in WORDS},
        "even_displacement": even_severity(rows), "native": physical,
    }


def parity_comparison(scores, ratio):
    flagged = scores["flagged"]["parity_truth_counts"]
    unflagged = scores["unflagged"]["parity_truth_counts"]
    f, u = flagged[0], unflagged[0]
    rf, ru = sum(flagged[:2]), sum(unflagged[:2])
    difference = ratio(f * ru - u * rf, rf * ru)
    return {
        "row_order": GROUPS, "column_order": ["odd", "even", "unresolved"],
        "counts": [flagged, unflagged], "resolved_odd_rate_difference_flagged_minus_unflagged": difference,
        "directional_support": None if not rf or not ru else f * ru > u * rf,
        "rate_difference_bounds_over_planned": {
            "lower": ratio(f - u - unflagged[2], 12), "upper": ratio(f + flagged[2] - u, 12),
        },
    }


def reveal(directory):
    ctx.prec, ctx.threads = 160, 1
    forecast, fixed, saddle, native, prior, finite_acb, sources = load_inputs(directory)
    verify_frozen_rows(forecast, fixed, prior)
    phase = saddle["Phase"]()

    reference = prior["certify_zero"](35, acb.zeta_zero(35), phase, fixed)
    assert reference["index_reason"] is None
    smaller = prior["points"](reference["certificate"]["endpoint_ticks_2^-64"], GUARD_SCALE)
    larger = prior["points"](forecast["native_model"]["reference_guard_ticks_2^-24"], 2**24)
    assert larger[0] < smaller[0] < smaller[1] < larger[1]

    rows = []
    for prediction in forecast["rows"]:
        n = prediction["n"]
        truth = prior["certify_zero"](n, acb.zeta_zero(n), phase, fixed)
        anchor = certify_anchor(prediction, phase, prior)
        delta = anchor["true_minus_nominal"]
        parity = None if delta is None else "odd" if delta % 2 else "even"
        agreement = None if parity is None else prediction["anchor"]["flag"] == (parity == "odd")
        if anchor["finite_model_hardy_sign_agrees"] is not None:
            assert agreement == anchor["finite_model_hardy_sign_agrees"]
        row = {k: v for k, v in prediction.items() if k != "window"}
        row.update({"truth": truth, "anchor_truth": anchor, "parity_truth": parity, "parity_agrees": agreement})
        row.update(intervals_and_errors(row))
        rows.append(row)

    ranks = sum(row["truth"]["index_reason"] is None for row in rows)
    print(f"Certified {ranks}/{len(rows)} absolute ordinates and evaluated all lower Gram endpoints.",
          file=sys.stderr, flush=True)
    # Empty witness words force independent interval inertia at the actual cells.
    adapters = [{"truth": r["truth"], "predictions": {"ranked": {"word_2^-40": None}}} for r in rows]
    flint.acb = finite_acb
    try:
        setup_error = prior["certify_labels"](adapters, fixed, native, directory, forecast)
    finally:
        flint.acb = acb
    for row in rows:
        row["native_label_changes_predicted_to_true"] = {
            key: [row["native"][key], row["truth"][key]] for key in LABELS
            if None not in (row["native"][key], row["truth"][key]) and row["native"][key] != row["truth"][key]
        }

    ratio = prior["ratio"]
    scores = {"all": score(rows, ratio)}
    for name in GROUPS:
        scores[name] = score([r for r in rows if r["group"] == name], ratio)
    return {
        "format": f"{STEM}-reveal/v1", "stage": "reveal",
        "forecast_commit": FREEZE, "forecast_sha256": FROZEN_HASHES["json"], "forecast_bytes": FROZEN_BYTES,
        "frozen_inputs": sources, "native_bundle_sha256": forecast["native_bundle_sha256"],
        "score_plan": forecast["score_plan"], "selection_rule": forecast["selection_rule"],
        "native_model": {**forecast["native_model"], "truth_target": "closed nearest-2^-40 true word cell",
                         "truth_magnetic_evidence": "fresh interval inertia at each actual word center"},
        "reference_35_certificate": reference, "native_setup_error": setup_error,
        "rh": RH, "scope": "Descriptive comparison on the preselected 12+12 rows. Chapter 39 questions remain open.",
        "parity_comparison": parity_comparison(scores, ratio), "scores": scores, "rows": rows,
        "runtime": {"python": sys.version.split()[0], "python_flint": flint.__version__,
                    "flint": flint.__FLINT_VERSION__, "numpy": numpy.__version__,
                    "arb_precision_bits": 160, "native_magnetic_precision_bits": 128, "threads": 1},
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, default=REPO / ".cache",
                        help="scratch directory (default: .cache in the public checkout)")
    args = parser.parse_args()
    args.scratch.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.scratch, prefix=f"{STEM}-reveal-") as temporary:
        record = reveal(Path(temporary))
    sys.stdout.buffer.write(canonical(record))


if __name__ == "__main__":
    main()
