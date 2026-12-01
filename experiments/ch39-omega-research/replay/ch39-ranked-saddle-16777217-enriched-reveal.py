#!/usr/bin/env python3
"""Certify and score the frozen 24-row enriched ranked-saddle forecast."""

from argparse import ArgumentParser
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
os.environ["GIT_NO_LAZY_FETCH"] = "1"
sys.dont_write_bytecode = True

import flint
from flint import acb, arb, ctx
import numpy


HERE = Path(__file__).resolve().parent
REPLAY = "experiments/ch39-omega-research/replay"
STEM = "ch39-ranked-saddle-16777217-enriched"
FREEZE = "5dbf91f0ee138d12579682dc3aa74ed8686e006c"
PREVIOUS = "b732f22f423c7f68e697c595461a5a52688a2437"
PREVIOUS_SCORE = "ch39-ranked-saddle-8388609-reveal.py"
PREVIOUS_HASH = "0d4ccda072142dccd968e21c55a0cb9967f9578a03637e7975d2781318bf8d3c"
FORECAST_HASHES = {
    "json": "115f584eff385af681a993bcc49f6f56c5fbf323b12dc251b035f4587c8205ff",
    "md": "2e1b504b6f219e99cc0d3e59684b720c881d143542fe4b185ff51122efcd13d9",
    "py": "e61825b519d68448412cafabc9fb6750d9c61e44c7290f3593a45f7a6a9299a0",
}
MODES = ("smooth", "corrected")
WORDS = ("word_2^-40", "word_2^-7")
BINARY = ("gauge", "F1_is_3", "joint")
PHYSICAL = ("gauge", "F1", "F1_is_3", "joint")
STATES = (0, 1, None)
WORD_SCALE = 2**40
PRECISION = 160
NAMED_PREDICTIONS = {16802803: (1, 3, 1), 16801540: (1, 2, 0)}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def canonical(record):
    return json.dumps(record, sort_keys=True, ensure_ascii=True, allow_nan=False,
                      separators=(",", ":")).encode("ascii") + b"\n"


def pinned(commit, name, expected):
    data = check_output(["git", "show", f"{commit}:{REPLAY}/{name}"], cwd=HERE)
    if digest(data) != expected:
        raise ValueError(f"frozen SHA-256 mismatch: {name}")
    return data


def load_module(data, name):
    path = str(HERE / name)
    module = {"__file__": path, "__name__": "_pinned_replay"}
    exec(compile(data, path, "exec"), module)
    return module


def load_inputs(directory):
    blobs, manifest = {}, {}
    for suffix, expected in FORECAST_HASHES.items():
        name = f"{STEM}-forecast.{suffix}"
        blobs[suffix] = pinned(FREEZE, name, expected)
        manifest[name] = {"commit": FREEZE, "sha256": expected}
    forecast = json.loads(blobs["json"])
    assert canonical(forecast) == blobs["json"]
    assert forecast["format"] == f"{STEM}-forecast/v1" and forecast["stage"] == "forecast"
    frozen = load_module(blobs["py"], f"{STEM}-forecast.py")
    fixed, saddle, native, sources = frozen["load_sources"](directory)
    assert sources == forecast["source_sha256"]
    assert frozen["PIN"] == forecast["model_commit"]
    assert fixed["BUNDLE_HASH"] == forecast["native_bundle_sha256"]

    prior = load_module(pinned(PREVIOUS, PREVIOUS_SCORE, PREVIOUS_HASH), PREVIOUS_SCORE)
    manifest[PREVIOUS_SCORE] = {"commit": PREVIOUS, "sha256": PREVIOUS_HASH}
    return forecast, fixed, saddle, native, prior, {**manifest, **sources}


def groups(forecast, rows):
    yield "selected", forecast["summary"]["selected"], rows
    for name in ("enriched", "control"):
        yield name, forecast["summary"][name], [r for r in rows if r["group"] == name]
    for prototype in forecast["prototypes"]:
        n = prototype["n"]
        yield f"prototype/{n}", forecast["summary"]["by_source_prototype"][str(n)], [
            r for r in rows if r["prototype"] == n]


def verify_selection(forecast):
    rows = forecast["rows"]
    expected = {}
    for center in forecast["centers"]:
        c = center["center"]
        for choice in center["choices"]:
            n = choice["n"]
            if n is not None:
                assert n not in expected
                expected[n] = ("enriched", center["prototype"], f"center/{c}", choice["slot"])
    for control in forecast["controls_in_hash_order"]:
        n = control["n"]
        assert n not in expected
        expected[n] = ("control", None, f"control/{n}", None)

    assert len(rows) == len(expected) and [r["n"] for r in rows] == sorted(expected)
    for row in rows:
        assert (row["group"], row["prototype"], row["window"], row.get("slot")) == expected[row["n"]]
    for _, summary, members in groups(forecast, rows):
        assert [row["n"] for row in members] == summary["selected_indices"]
        assert len(members) == summary["selected_count"]


def anchor_word_diagnostic(row, window, shift, fixed):
    """Compare the original true index with the root a shifted anchor would label."""
    nominal_rank = row["n"] - shift
    for cell in window["cells"]:
        ranks = cell["rank_state"]
        if ranks is None:
            break
        if ranks["before"] < nominal_rank <= ranks["after"]:
            height = fixed["root_height"](cell, nominal_rank - ranks["before"])
            errors = {}
            for key in WORDS:
                word, observed = height[key], row["truth"][key]
                errors[key] = None if word is None or observed is None else word - observed
            return {"nominal_rank": nominal_rank, "frozen_height": height, "signed_word_errors": errors}
    return {"nominal_rank": nominal_rank, "frozen_height": None, "signed_word_errors": None}


def count_at_lower_grams(forecast, rows, phase, fixed, prior):
    audit = {}
    for key, window in forecast["windows"].items():
        diagnostic = prior["anchor_diagnostic"]({
            "anchor": {"gram_index": window["lower_gram_index"],
                       "nominal_count": window["nominal_count_at_lower_gram"]},
            "cells": window["cells"],
        }, phase)
        shift = diagnostic["true_minus_nominal"]
        assert diagnostic["nominal_count_used_by_forecast"] == diagnostic["gram_index"] + 1
        members = [row for row in rows if row["window"] == key]
        diagnostic["selected_indices"] = [row["n"] for row in members]
        audit[key] = diagnostic
        for row in members:
            n = row["n"]
            gram = row["corrected"]["gram_left_index"]
            row["anchor_diagnostic"] = {
                "true_minus_nominal": shift,
                "shifted_rank_by_anchor_only": None if shift is None or gram is None else n + shift,
                "frozen_root_at_same_index_after_anchor_shift": (
                    anchor_word_diagnostic(row, window, shift, fixed) if shift else None),
            }
    return audit


def certify_reference(forecast, phase, fixed, prior):
    reference = prior["certify_zero"](35, acb.zeta_zero(35), phase, fixed)
    assert reference["index_reason"] is None
    lo, hi = prior["points"](reference["certificate"]["endpoint_ticks_2^-64"], 2**64)
    a, b = prior["points"](forecast["native_model"]["reference_guard_ticks_2^-24"], 2**24)
    assert a < lo < hi < b
    return reference


def certify_native(rows, forecast, fixed, native, directory, prior):
    # The previous reveal accepts ranked predictions as Schur-gap witnesses.
    # Pass the frozen corrected words in that role and evaluate gauge afresh.
    witnesses = forecast["native_readouts_by_word_2^-40"]
    for row in rows:
        labels = row["native"]
        prior["validate_labels"](labels)
        word = row["corrected"][WORDS[0]]
        if word is not None:
            witness = witnesses[str(word)]
            prior["validate_labels"](witness)
            assert all(witness[field] == labels[field] for field in PHYSICAL)
    # Recompute inertia at the actual height for both predeclared examples.
    adapters = []
    for row in rows:
        witness = row["corrected"] if row["n"] not in NAMED_PREDICTIONS else {WORDS[0]: None}
        adapters.append({"truth": row["truth"], "predictions": {"ranked": witness}})
    return prior["certify_labels"](adapters, fixed, native, directory, forecast)


def coverage(rows, field, prediction, slots, ratio):
    predicted = [r["n"] for r in rows if r[prediction][field] is not None]
    decided = [r["n"] for r in rows if r["truth"][field] is not None]
    paired = sorted(set(predicted) & set(decided))
    return {
        "prediction_available": ratio(len(predicted), slots),
        "prediction_available_indices": predicted,
        "truth_decided": ratio(len(decided), slots),
        "truth_decided_indices": decided,
        "paired_count": len(paired),
        "paired_indices": paired,
    }


def word_score(rows, field, modes, ratio):
    paired = [r for r in rows if r["truth"][field] is not None
              and all(r[m][field] is not None for m in modes)]
    count = len(paired)
    methods = {}
    for mode in modes:
        equal, unequal = [], []
        sum_abs = 0
        for row in paired:
            difference = row[mode][field] - row["truth"][field]
            (equal if difference == 0 else unequal).append(row["n"])
            sum_abs += abs(difference)
        method = {"equal": ratio(len(equal), count), "unequal": ratio(len(unequal), count),
                  "equal_indices": equal, "unequal_indices": unequal}
        if field == WORDS[0]:
            method["MAE_height"] = ratio(sum_abs, WORD_SCALE*count)
        methods[mode] = method
    return {"paired_count": count, "paired_indices": [r["n"] for r in paired], "methods": methods}


def confusion(rows, field, truth_states, prediction_states):
    cases = {(t, p): [] for t in truth_states for p in prediction_states}
    for row in rows:
        cases[row["truth"][field], row["native"][field]].append(row["n"])
    return {
        "truth_row_order": truth_states,
        "prediction_column_order": prediction_states,
        "matrix_rows_truth_columns_prediction": [
            [len(cases[t, p]) for p in prediction_states] for t in truth_states],
        "indices_rows_truth_columns_prediction": [
            [cases[t, p] for p in prediction_states] for t in truth_states],
    }, cases


def binary_score(rows, field, ratio):
    result, cases = confusion(rows, field, STATES, STATES)
    tn, fp, fn, tp, abstained_positive = (
        len(cases[pair]) for pair in ((0, 0), (0, 1), (1, 0), (1, 1), (1, None)))
    all_positive = tp + fn + abstained_positive
    result.update({
        "false_positive_rate": ratio(fp, tn + fp),
        "false_negative_rate": ratio(fn, tp + fn),
        "recall": ratio(tp, tp + fn),
        "recall_counting_abstentions_as_misses": ratio(tp, all_positive),
        "false_negative_rate_counting_abstentions_as_misses": ratio(fn + abstained_positive, all_positive),
        "truth_positive_prediction_abstention_count": abstained_positive,
        "truth_positive_prediction_abstention_rate": ratio(abstained_positive, all_positive),
        "truth_positive_prediction_abstention_indices": cases[1, None],
        "prediction_abstention_rate_over_selected": ratio(sum(len(cases[t, None]) for t in STATES), len(rows)),
        "truth_unresolved_rate_over_selected": ratio(sum(len(cases[None, p]) for p in STATES), len(rows)),
        "prediction_abstention_indices": sorted(n for t in STATES for n in cases[t, None]),
        "truth_unresolved_indices": sorted(n for p in STATES for n in cases[None, p]),
        "both_decided_count": tn + fp + fn + tp,
    })
    return result


def integer_score(rows, ratio):
    paired = [r for r in rows if r["truth"]["F1"] is not None and r["native"]["F1"] is not None]
    values = sorted({r[side]["F1"] for r in paired for side in ("truth", "native")})
    result, cases = confusion(paired, "F1", values, values)
    equal = sum(len(cases[v, v]) for v in values)
    result.update({"paired_count": len(paired), "equal": ratio(equal, len(paired)),
                   "unequal": ratio(len(paired) - equal, len(paired))})
    return result


def positive_yield(rows, field, ratio):
    positive = [r["n"] for r in rows if r["truth"][field] == 1]
    decided = sum(r["truth"][field] is not None for r in rows)
    return {"indices": positive, "over_truth_decided": ratio(len(positive), decided),
            "over_selected": ratio(len(positive), len(rows))}


def score_group(rows, slots, prior):
    ratio = prior["ratio"]
    word_scores = {
        field: {"common": word_score(rows, field, MODES, ratio),
                "individual": {m: word_score(rows, field, (m,), ratio) for m in MODES}}
        for field in WORDS
    }
    gauge_positive = [r for r in rows if r["truth"]["gauge"] == 1]
    return {
        "planned_slots": slots,
        "selected_count": len(rows),
        "empty_slots": slots - len(rows),
        "selected_indices": [r["n"] for r in rows],
        "coverage": {
            **{m: {k: coverage(rows, k, m, slots, ratio) for k in WORDS} for m in MODES},
            "native": {k: coverage(rows, k, "native", slots, ratio) for k in PHYSICAL},
        },
        "height": word_scores,
        "physical": {**{k: binary_score(rows, k, ratio) for k in BINARY},
                     "F1": integer_score(rows, ratio)},
        "truth_positive_frequency": {k: positive_yield(rows, k, ratio) for k in BINARY},
        "F1_is_3_given_certified_gauge_positive": positive_yield(gauge_positive, "F1_is_3", ratio),
    }


def named_predictions(rows):
    by_index = {r["n"]: r for r in rows}
    checks = {}
    for n, predicted in NAMED_PREDICTIONS.items():
        row = by_index[n]
        fields = ("gauge", "F1", "joint")
        assert tuple(row["native"][field] for field in fields) == predicted
        observed = tuple(row["truth"][field] for field in fields)
        verdict = "confirmed" if observed == predicted else (
            "refuted" if any(t is not None and t != p for t, p in zip(observed, predicted, strict=True))
            else "unresolved")
        checks[str(n)] = {"field_order": fields, "prediction": predicted,
                          "truth": observed, "verdict": verdict}
    return checks


def reveal(directory):
    ctx.prec, ctx.threads = PRECISION, 1
    forecast, fixed, saddle, native, prior, sources = load_inputs(directory)
    verify_selection(forecast)
    phase = saddle["Phase"]()
    reference = certify_reference(forecast, phase, fixed, prior)
    rows = []
    for prediction in forecast["rows"]:
        n = prediction["n"]
        truth = prior["certify_zero"](n, acb.zeta_zero(n), phase, fixed)
        errors = {}
        for mode in MODES:
            word, observed = prediction[mode][WORDS[0]], truth[WORDS[0]]
            errors[mode] = None if word is None or observed is None else word - observed
        rows.append({**prediction, "truth": truth, "signed_word_error_2^-40": errors})
    anchors = count_at_lower_grams(forecast, rows, phase, fixed, prior)
    print(f"Certified {sum(r['truth']['index_reason'] is None for r in rows)}/{len(rows)} "
          f"absolute indices and audited {len(anchors)} lower Gram guards.",
          file=sys.stderr, flush=True)
    setup_error = certify_native(rows, forecast, fixed, native, directory, prior)
    return {
        "format": f"{STEM}-reveal/v1", "stage": "reveal",
        "forecast_commit": FREEZE, "forecast_sha256": FORECAST_HASHES["json"],
        "frozen_inputs": sources, "native_bundle_sha256": forecast["native_bundle_sha256"],
        "score_protocol": forecast["score_protocol"], "pool_selection": forecast["pool_selection"],
        "historical_prototypes": forecast["prototypes"],
        "center_choices": [{"center": c["center"], "prototype": c["prototype"],
                            "choices": c["choices"]} for c in forecast["centers"]],
        "controls_in_hash_order": forecast["controls_in_hash_order"],
        "native_model": {**forecast["native_model"],
                         "height_cell": "closed nearest-2^-40 cell around certified true word"},
        "reference_35_certificate": reference, "native_setup_error": setup_error,
        "lower_gram_anchor_diagnostics": anchors,
        "rows": rows, "named_prediction_checks": named_predictions(rows),
        "scores": {key: score_group(group, summary["planned_slots"], prior)
                   for key, summary, group in groups(forecast, rows)},
        "runtime": {"python": sys.version.split()[0], "python_flint": flint.__version__,
                    "flint": flint.__FLINT_VERSION__, "numpy": numpy.__version__,
                    "arb_precision_bits": PRECISION, "native_magnetic_precision_bits": 128,
                    "threads": 1},
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, required=True, help="existing project cache directory")
    args = parser.parse_args()
    with TemporaryDirectory(dir=args.scratch, prefix=STEM+"-reveal-") as temporary:
        record = reveal(Path(temporary))
    sys.stdout.buffer.write(canonical(record))


if __name__ == "__main__":
    main()
