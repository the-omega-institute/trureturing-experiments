#!/usr/bin/env python3
"""Certify and score the 64 rows of the published ranked-saddle forecast."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path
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
REPLAY = "experiments/ch39-omega-research/replay"
STEM = "ch39-ranked-saddle-8388609"
FORECAST_COMMIT = "c6a154dc0e811cb96ff833e53374ec6ee3d9639b"
FORECAST_SHA256 = "ad9ff650b5402ec2d5ef581cb036dd3b4bc13a0fcf12c2138d7ed18a6a6dbdac"
FORECAST_HASHES = {
    "json": FORECAST_SHA256,
    "md": "86aad51c59173ab5acec39fd6dd12aa37a584c3bfc617d5a1426d86d99775129",
    "py": "9a0abc5211f76150fb2ce67f577e1f84e0e14781a7894c238481946fade93894",
}
NATIVE_COMMIT = "c87e57d4752641f4005363a57d79e4c9b43e84d0"
TARGET = range(8388609, 8388673)
MODES = ("smooth", "per_cell", "ranked")
NATIVE_MODES = ("per_cell", "ranked")
LABELS = ("gauge", "F1_is_3", "joint")
TRUTH_FIELDS = ("word_2^-40", "word_2^-7", "gauge", "F1", "F1_is_3", "joint")
WORD_SCALE, GUARD_SCALE, DECIMAL_SCALE = 2**40, 2**64, 10**12
PRECISION = 160


def load_forecast():
    blobs = {}
    for extension, expected in FORECAST_HASHES.items():
        name = f"{STEM}-forecast.{extension}"
        blob = check_output(["git", "show", f"{FORECAST_COMMIT}:{REPLAY}/{name}"], cwd=HERE)
        if sha256(blob).hexdigest() != expected:
            raise ValueError(f"pinned bytes do not match SHA-256 for {name}")
        blobs[extension] = blob
    forecast = json.loads(blobs["json"])
    assert forecast["format"] == f"{STEM}-forecast/v1"
    assert [row["n"] for row in forecast["rows"]] == list(TARGET)
    assert forecast["source_commit"] == NATIVE_COMMIT
    path = HERE / f"{STEM}-forecast.py"
    frozen = {"__file__": str(path), "__name__": "_pinned_forecast"}
    exec(compile(blobs["py"], str(path), "exec"), frozen)
    assert frozen["PIN"] == NATIVE_COMMIT
    assert forecast["source_sha256"] == {
        frozen["SADDLE_SOURCE"]: frozen["SADDLE_HASH"],
        frozen["READOUT_SOURCE"]: frozen["READOUT_HASH"],
        "native_bundle": frozen["BUNDLE_HASH"],
    }
    return forecast, frozen


def integer(value):
    result = value.unique_fmpz()
    return None if result is None else int(result)


def ticks(value, scale):
    scaled = value * scale
    lower, upper = integer(scaled.lower().floor()), integer(scaled.upper().ceil())
    assert lower is not None and upper is not None
    return [lower, upper]


def points(ends, scale):
    return tuple(arb(end) / scale for end in ends)


def hardy(height, phase):
    value = acb(0, phase.theta(height)).exp() * acb(arb(1)/2, height).zeta()
    assert value.imag.contains(0)
    return value.real


def sign(value):
    return 1 if value > 0 else -1 if value < 0 else None


def endpoint_evidence(ends, phase):
    left, right = points(ends, GUARD_SCALE)
    values = [hardy(t, phase) for t in (left, right)]
    return {
        "endpoint_ticks_2^-64": ends,
        "endpoint_strip_counts": [integer(t.zeta_nzeros()) for t in (left, right)],
        "endpoint_hardy_signs": [sign(value) for value in values],
        "endpoint_hardy_Z_ticks_1e-30": [ticks(value, 10**30) for value in values],
    }


def certify_zero(n, zero, phase, frozen):
    record = {"index_reason": "indexed_arb_zero_unresolved", "certificate": None}
    if zero.real == arb(1)/2 and zero.imag.is_finite():
        lo, hi = ticks(zero.imag, GUARD_SCALE)
        ends = [lo - 1, hi + 1]
        left, right = points(ends, GUARD_SCALE)
        assert left < zero.imag < right
        certificate = endpoint_evidence(ends, phase)
        record["certificate"] = certificate
        a, b = certificate["endpoint_hardy_signs"]
        if certificate["endpoint_strip_counts"] != [n-1, n]:
            record["index_reason"] = "endpoint_strip_count_unresolved"
        elif a is None or b is None or a == b:
            record["index_reason"] = "endpoint_hardy_sign_change_unresolved"
        else:
            record["index_reason"] = None

    for bits in (40, 7):
        key = f"word_2^-{bits}"
        word = None
        if record["index_reason"] is None:
            word = frozen["round_interval"]((left, right), bits, integer)
        record[key] = word
        record[key + "_reason"] = None if word is not None else (
            record["index_reason"] or "direct_rounding_unresolved")
    return record


def anchor_diagnostic(forecast, phase):
    nominal = forecast["anchor"]["nominal_count"]
    j = forecast["anchor"]["gram_index"]
    assert forecast["cells"][0]["gram_left_index"] == j
    ends = forecast["cells"][0]["gram_guards_ticks_2^-64"][0]
    left, right = points(ends, GUARD_SCALE)
    theta_left, theta_right = phase.theta(left) - j*phase.pi, phase.theta(right) - j*phase.pi
    speed = phase.speed(left.union(right))
    evidence = endpoint_evidence(ends, phase)
    counts = evidence["endpoint_strip_counts"]
    gram_ok = theta_left < 0 < theta_right and speed > 0
    count = counts[0] if gram_ok and counts[0] is not None and counts[0] == counts[1] else None
    return {
        "gram_index": j, "nominal_count_used_by_forecast": nominal,
        "true_count": count, "true_minus_nominal": None if count is None else count - nominal,
        "reason": None if count is not None else "gram_guard_or_equal_endpoint_counts_unresolved",
        "theta_minus_j_pi_endpoint_signs": [sign(theta_left), sign(theta_right)],
        "theta_derivative_positive": bool(speed > 0), **evidence,
    }


def validate_labels(labels):
    gauge, index, binary, joint = (labels[k] for k in ("gauge", "F1", "F1_is_3", "joint"))
    assert gauge in (0, 1, None) and (index is None or type(index) is int)
    assert binary == (None if index is None else int(index == 3))
    assert joint == (0 if 0 in (gauge, binary) else 1 if gauge == binary == 1 else None)
    if gauge is not None and "gauge_evidence" in labels:
        assert labels["gauge_evidence"]["kind"] == {0: "separated", 1: "inward"}[gauge]
    if index is not None and "magnetic_evidence" in labels:
        proof = labels["magnetic_evidence"]
        assert proof["status"] == "invertible" and proof["I"] == index
        assert proof["schur_ticks"] > proof["cell_schur_motion_upper_e12"]


def frozen_magnetic_on_true_cell(readout, cell, word, witness_word, certificate, degree):
    """Extend the published Schur gap from its certified center to the true cell."""
    with ctx.workprec(128):
        witness = arb(witness_word) / WORD_SCALE
        motion = degree * max(abs(slope * (cell - witness)).upper() for slope in readout.slopes)
        gap = arb(certificate["schur_ticks"]) / DECIMAL_SCALE - motion
        if not gap > 0:
            return None
        # Native Woodbury bound, with the Schur gap reduced by the whole-cell motion.
        full_gap = 1 / (10 + 100 * (20 + 400/gap))
        return certificate["negative"] - 518, {
            **certificate, "method": "frozen_schur_gap_continuation",
            "witness_word_2^-40": witness_word, "actual_word_2^-40": word,
            "degree_bound": degree,
            "cell_schur_motion_upper_e12": ticks(motion, DECIMAL_SCALE)[1],
            "cell_schur_gap_lower_e12": ticks(gap, DECIMAL_SCALE)[0],
            "cell_wilson_gap_lower_e12": ticks(full_gap, DECIMAL_SCALE)[0],
        }


def certify_labels(rows, frozen, native, directory, forecast):
    model = forecast["native_model"]
    expected_model = {
        "reference_index": 35, "reference_guard_ticks_2^-24": [1876945321, 1876945322],
        "feedback": 1, "gauge_window": [["-9/20", "-2/5"], ["12 log(10)", "13 log(10)"]],
        "wilson_mass": "139/40", "wilson_charge": 1, "clock_winding": 1,
    }
    assert all(model[k] == v for k, v in expected_model.items())
    assert tuple(model["reference_guard_ticks_2^-24"]) == native["REFERENCE_ENDS"]
    witnesses = {}
    certificates = forecast["native_readouts_by_word_2^-40"]
    for row in rows:
        word = row["truth"]["word_2^-40"]
        witness_word = row["predictions"]["ranked"]["word_2^-40"]
        witness = certificates.get(str(witness_word))
        if word is not None and witness is not None and witness["F1"] is not None:
            validate_labels(witness)
            witnesses.setdefault(word, (witness_word, witness["magnetic_evidence"]))

    class Readouts(native["Readouts"]):
        def __init__(self, sources):
            super().__init__(sources)
            magnetic = self.load("fifth-root-index-torus")
            paths, _ = magnetic["closed"]["paths"]()
            degrees = Counter()
            for (site, axis), (p, q) in paths.items():
                degrees[site] += abs(p) + abs(q)
                degrees[magnetic["shift"](site, magnetic["STEPS"][axis])] += abs(p) + abs(q)
            self.degree = max(degrees.values())
            assert self.degree == 18

        def magnetic_label(self, center, cell):
            word = integer(center * WORD_SCALE)
            if word in witnesses:
                proved = frozen_magnetic_on_true_cell(self, cell, word, *witnesses[word], self.degree)
                if proved is not None:
                    return proved
            return super().magnetic_label(center, cell)

    try:
        readout = Readouts(directory)
    except frozen["NATIVE_UNRESOLVED"] as error:
        readout = None
        setup_error = frozen["error_evidence"](error)
    else:
        setup_error = None
    library, preparation_error = {}, None
    for row in rows:
        truth = row["truth"]
        word = truth["word_2^-40"]
        cell_ticks = None
        if word is None or readout is None:
            reason = truth["word_2^-40_reason"] if word is None else "native_setup_unresolved"
            labels = {key: None for key in (*LABELS, "F1")}
            labels.update({key + "_reason": reason for key in ("gauge", "F1", "joint")})
        else:
            cell_ticks = [2*word-1, 2*word+1]
            left, right = points(cell_ticks, 2*WORD_SCALE)
            a, b = points(truth["certificate"]["endpoint_ticks_2^-64"], GUARD_SCALE)
            assert left < a < b < right
            if word not in library:
                labels, preparation_error = frozen["read_labels"](readout, word, preparation_error)
                validate_labels(labels)
                library[word] = labels
            labels = library[word]
        truth.update(labels)
        truth["height_cell_ticks_2^-41"] = cell_ticks
        truth["F1_is_3_reason"] = truth["F1_reason"]
    return setup_error


def ratio(numerator, denominator):
    return {
        "numerator": numerator, "denominator": denominator,
        "exact": str(Fraction(numerator, denominator)) if denominator else None,
    }


def actual_threshold(prediction, truth):
    a, b = points(truth["certificate"]["endpoint_ticks_2^-64"], GUARD_SCALE)
    center = arb(prediction) / WORD_SCALE
    threshold = arb(1)/10
    lower, upper = a - center, b - center
    if lower > threshold or upper < -threshold:
        return "greater"
    if lower >= -threshold and upper <= threshold:
        return "at_most"
    return "unresolved"


def height_results(rows, mode):
    differences = {row["n"]: row["predictions"][mode]["word_2^-40"] - row["truth"]["word_2^-40"]
                   for row in rows}
    magnitudes = [abs(d) for d in differences.values()]
    count = len(rows)
    sum_abs, sum_sq = sum(magnitudes), sum(d*d for d in magnitudes)
    squared_scale = count * WORD_SCALE**2
    rmse = (arb(sum_sq)/squared_scale).sqrt() if count else None
    over = [n for n, d in differences.items() if 10*abs(d) > WORD_SCALE]
    states = {row["n"]: actual_threshold(row["predictions"][mode]["word_2^-40"], row["truth"])
              for row in rows}
    actual = {state: [n for n, value in states.items() if value == state]
              for state in ("greater", "at_most", "unresolved")}
    return {
        "sum_signed_d": sum(differences.values()), "sum_abs_d": sum_abs, "sum_d_squared": sum_sq,
        "max_abs_d": max(magnitudes, default=None),
        "MAE_height": ratio(sum_abs, count*WORD_SCALE),
        "RMSE_squared_height": ratio(sum_sq, squared_scale),
        "RMSE_height_ticks_1e-12": None if rmse is None else ticks(rmse, DECIMAL_SCALE),
        "word_error_gt_0.1": ratio(len(over), count), "word_error_gt_0.1_indices": over,
        "actual_height_threshold": {
            state: {"indices": ns, "rate_over_scored": ratio(len(ns), count)}
            for state, ns in actual.items()
        },
    }


def available(rows, modes, key):
    return [r for r in rows if r["truth"][key] is not None
            and all(r["predictions"][mode][key] is not None for mode in modes)]


def height_group(rows, modes):
    scored = available(rows, modes, "word_2^-40")
    return {"modes": modes, "indices": [r["n"] for r in scored], "denominator": len(scored),
            "methods": {mode: height_results(scored, mode) for mode in modes}}


def coarse_group(rows, modes):
    key = "word_2^-7"
    scored = available(rows, modes, key)
    methods = {}
    for mode in modes:
        wrong = [r["n"] for r in scored if r["predictions"][mode][key] != r["truth"][key]]
        methods[mode] = {"mismatch": ratio(len(wrong), len(scored)), "mismatch_indices": wrong}
    return {"modes": modes, "indices": [r["n"] for r in scored], "denominator": len(scored),
            "methods": methods}


def binary_score(rows, mode, field):
    states = (0, 1, None)
    cases = Counter((r["predictions"][mode][field], r["truth"][field]) for r in rows)
    tn, fn, fp, tp = (cases[0, 0], cases[0, 1], cases[1, 0], cases[1, 1])
    missed_abstentions = cases[None, 1]
    truth_positive = fn + tp + missed_abstentions
    return {
        "matrix_order": states,
        "matrix_rows_prediction_columns_truth": [[cases[p, t] for t in states] for p in states],
        "false_negative": ratio(fn, tp + fn),
        "false_positive": ratio(fp, tn + fp),
        "prediction_abstention": ratio(sum(cases[None, t] for t in states), len(rows)),
        "truth_positive_prediction_abstention": ratio(missed_abstentions, truth_positive),
        "truth_positive_prediction_abstention_indices": [
            r["n"] for r in rows if r["predictions"][mode][field] is None and r["truth"][field] == 1],
        "false_negative_including_abstention": ratio(fn + missed_abstentions, truth_positive),
        "truth_unresolved": ratio(sum(cases[p, None] for p in states), len(rows)),
        "both_decided": ratio(tn + fn + fp + tp, len(rows)),
    }


def missing_fields(rows, mode, fields):
    result = {}
    for field in fields:
        missing = {}
        reason_field = ("F1_reason" if field == "F1_is_3" else field + "_reason")
        for row in rows:
            data = row["truth"] if mode is None else row["predictions"][mode]
            if data[field] is None:
                assert data[reason_field]
                missing.setdefault(data[reason_field], []).append(row["n"])
        result[field] = {
            "missing": ratio(sum(map(len, missing.values())), len(rows)),
            "indices_by_reason": missing,
        }
    return result


def score(rows):
    assert [row["n"] for row in rows] == list(TARGET)
    height = {"all_three": height_group(rows, MODES)}
    height["pairs"] = {"+".join(pair): height_group(rows, pair) for pair in combinations(MODES, 2)}
    height["individual"] = {mode: height_group(rows, (mode,)) for mode in MODES}
    coarse = {"all_three": coarse_group(rows, MODES)}
    coarse["individual"] = {mode: coarse_group(rows, (mode,)) for mode in MODES}
    return {
        "target_denominator": len(rows), "height": height, "coarse_words": coarse,
        "height_prediction_coverage": {
            mode: ratio(sum(r["predictions"][mode]["word_2^-40"] is not None for r in rows), len(rows))
            for mode in MODES},
        "labels": {mode: {field: binary_score(rows, mode, field) for field in LABELS}
                   for mode in NATIVE_MODES},
        "truth_missing": missing_fields(rows, None, TRUTH_FIELDS),
        "prediction_missing": {
            mode: missing_fields(rows, mode, TRUTH_FIELDS if mode in NATIVE_MODES else TRUTH_FIELDS[:2])
            for mode in MODES},
        "fields_outside_prediction_design": {"smooth": list(TRUTH_FIELDS[2:])},
    }


def reveal(directory, forecast, frozen):
    ctx.prec, ctx.threads = PRECISION, 1
    saddle, native = frozen["load_sources"](directory)
    phase = saddle["Phase"]()
    anchor = anchor_diagnostic(forecast, phase)
    zeros = acb.zeta_zeros(TARGET.start, len(TARGET))
    rows = []
    for row, zero in zip(forecast["rows"], zeros, strict=True):
        for mode in NATIVE_MODES:
            validate_labels(row["predictions"][mode])
        n = row["n"]
        truth = certify_zero(n, zero, phase, frozen)
        errors = {}
        for mode in MODES:
            word, observed = row["predictions"][mode]["word_2^-40"], truth["word_2^-40"]
            errors[mode] = None if word is None or observed is None else word - observed
        rows.append({**row, "truth": truth, "signed_word_error_2^-40": errors})

    reference = certify_zero(35, acb.zeta_zero(35), phase, frozen)
    ref_ends = forecast["native_model"]["reference_guard_ticks_2^-24"]
    a, b = points(reference["certificate"]["endpoint_ticks_2^-64"], GUARD_SCALE)
    left, right = points(ref_ends, 2**24)
    assert reference["index_reason"] is None and left < a < b < right
    print(f"Certified height indices: {sum(r['truth']['index_reason'] is None for r in rows)}/{len(rows)}; "
          f"lower Gram count: {anchor['true_count']}; starting frozen native readouts",
          file=sys.stderr, flush=True)
    setup_error = certify_labels(rows, frozen, native, directory, forecast)
    return {
        "format": f"{STEM}-reveal/v1", "forecast_commit": FORECAST_COMMIT,
        "forecast_sha256": FORECAST_SHA256, "forecast_file_sha256_by_extension": FORECAST_HASHES,
        "target": [TARGET.start, TARGET.stop-1], "score_protocol": forecast["score_protocol"],
        "readout_source_commit": NATIVE_COMMIT, "source_sha256": forecast["source_sha256"],
        "native_model": forecast["native_model"], "native_setup_error": setup_error,
        "reference_35_certificate": reference,
        "forecast_rank_first_break": forecast["rank_first_break"],
        "lower_gram_anchor_diagnostic": anchor, "rounding": forecast["rounding"],
        "runtime": {"python": sys.version.split()[0], "python_flint": flint.__version__,
                    "flint": flint.__FLINT_VERSION__, "numpy": numpy.__version__,
                    "arb_precision_bits": PRECISION, "native_magnetic_precision_bits": 128, "threads": 1},
        "rows": rows, "scores": score(rows),
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, required=True, help="existing worktree scratch directory")
    args = parser.parse_args()
    forecast, frozen = load_forecast()
    with TemporaryDirectory(dir=args.scratch, prefix=STEM+"-reveal-") as temp:
        record = reveal(Path(temp), forecast, frozen)
    output = json.dumps(record, sort_keys=True, ensure_ascii=True, allow_nan=False, separators=(",", ":"))
    sys.stdout.buffer.write(output.encode("ascii") + b"\n")


if __name__ == "__main__":
    main()
