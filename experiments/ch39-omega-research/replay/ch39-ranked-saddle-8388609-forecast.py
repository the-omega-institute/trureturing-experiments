"""Replay the fixed 64-index forecast with pinned analytic and native model code."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

from flint import arb, ctx
from numpy.linalg import LinAlgError


FORMAT = "ch39-ranked-saddle-8388609-forecast"
HERE = Path(__file__).resolve().parent
REPLAY = "experiments/ch39-omega-research/replay"
PIN = "c87e57d4752641f4005363a57d79e4c9b43e84d0"
SADDLE_SOURCE = "ch39-first-saddle-corrected-gram-heights.py"
SADDLE_HASH = "7d40c23e7eb749d1987f160fbfba82508e0c1ac19dc0945731b306176037bf60"
READOUT_SOURCE = "ch39-raw-mirror-enriched-4194305-forecast.py"
READOUT_HASH = "c69ebf5fc58bde0087a5aaea44fbbb773c1272e120a0bed6e065da05fdeddfcb"
BUNDLE_HASH = "989efb6e4f17c22319f5d5aba16c29bb705200549c639d4aa939b0bc539564c6"
LOWER_GRAM, UPPER_GRAM = 8388600, 8388680
NOMINAL_COUNT = LOWER_GRAM + 1
TARGET = range(8388609, 8388673)
MODELS = ("smooth", "per_cell", "ranked")
PRECISION = 160
GUARD, WORD = 2**64, 2**40
NATIVE_UNRESOLVED = (ArithmeticError, AssertionError, ValueError, LinAlgError)


def load_sources(directory):
    def stage(name, expected=None):
        data = check_output(["git", "show", f"{PIN}:{REPLAY}/{name}"], cwd=HERE)
        digest = sha256(data)
        if expected is not None and digest.hexdigest() != expected:
            raise ValueError(f"frozen SHA-256 mismatch: {name}")
        (directory / name).write_bytes(data)
        return digest.digest()

    stage(SADDLE_SOURCE, SADDLE_HASH)
    stage(READOUT_SOURCE, READOUT_HASH)
    native = run_path(str(directory / READOUT_SOURCE))
    bundle = sha256()
    for suffix in native["PINNED_READOUT_SOURCES"]:
        name = f"ch39-{suffix}.py"
        bundle.update(name.encode("ascii") + b"\0" + stage(name))
    if bundle.hexdigest() != BUNDLE_HASH:
        raise ValueError("frozen native source bundle SHA-256 mismatch")
    return run_path(str(directory / SADDLE_SOURCE)), native


def round_interval(interval, fraction_bits, integer):
    scale = 2**fraction_bits
    lower, upper = interval
    candidate = integer((lower * scale + arb(1)/2).floor())
    if lower * (2 * scale) > 2 * candidate - 1 and upper * (2 * scale) < 2 * candidate + 1:
        return candidate
    return None


def isolate_cell(saddle, model, outer, inner):
    """Cover the outer guards, retaining each certified interior simple root."""
    sign, ticks = saddle["sign"], saddle["ticks"]
    stack = [(*outer, 0)]
    brackets, issues = [], set()
    leaves = 0
    while stack:
        left, right, depth = stack.pop()
        mid = (left + right) / 2
        enclosure = left.union(right)
        try:
            slope = model.slope(left, right)
        except saddle["Unresolved"] as error:
            if depth == 16:
                issues.add(str(error))
                continue
        else:
            a, b = sign(model.value(left)), sign(model.value(right))
            if sign(slope) and a and b:
                leaves += 1
                if a != b:
                    brackets.append((left, right, b))
                continue
            if sign(model.value(mid) + (enclosure - mid) * slope):
                leaves += 1
                continue
            if depth == 16:
                issues.add("root_count_sign_or_monotonicity")
                continue
        stack.extend(((mid, right, depth + 1), (left, mid, depth + 1)))

    roots = []
    for bracket in brackets:
        try:
            root, _ = saddle["refine_root"](model, bracket, inner, True)
        except saddle["Unresolved"] as error:
            issues.add(str(error))
            continue
        lo, hi = root["bracket_ticks_2^-64"]
        # Confirm the endpoints actually recorded after outward rounding.
        left, right = arb(lo)/GUARD, arb(hi)/GUARD
        direction = root["direction"]
        if not (inner[0] < left < right < inner[1]):
            issues.add("gram_endpoint_root")
            continue
        if (sign(model.value(left)) != -direction or sign(model.value(right)) != direction
                or sign(model.slope(left, right)) != direction):
            issues.add("emitted_root_bracket_unresolved")
            continue
        root["word_2^-40"] = round_interval((left, right), 40, saddle["integer"])
        root["word_2^-7"] = round_interval((left, right), 7, saddle["integer"])
        root["word_2^-40_reason"] = None if root["word_2^-40"] is not None else "rounding_unresolved"
        root["word_2^-7_reason"] = None if root["word_2^-7"] is not None else "rounding_unresolved"
        roots.append(root)
    roots.sort(key=lambda root: root["bracket_ticks_2^-64"])
    if any(a["bracket_ticks_2^-64"][1] >= b["bracket_ticks_2^-64"][0]
           for a, b in zip(roots, roots[1:])):
        issues.add("root_brackets_not_strictly_ordered")
    signs = [sign(model.value(point)) for point in outer]
    signed = {"up": sum(root["direction"] == 1 for root in roots),
              "down": sum(root["direction"] == -1 for root in roots)}
    if not issues and (0 in signs or 2 * (signed["up"] - signed["down"]) != signs[1] - signs[0]):
        issues.add("signed_root_count_check")
    return {
        "issues": sorted(issues), "root_count": len(roots) if not issues else None,
        "certified_bracket_direction_counts": signed,
        "outer_endpoint_signs": signs, "partition_leaves": leaves, "roots": roots,
        "sorted_words_2^-40": sorted(root["word_2^-40"] for root in roots
                                    if root["word_2^-40"] is not None),
    }


def gram_cells(saddle, phase):
    guards, issues = {}, {}
    for j in range(LOWER_GRAM, UPPER_GRAM + 1):
        try:
            guards[j] = phase.gram_guard(j)
        except saddle["Unresolved"] as error:
            issues[j] = str(error)

    models = {}
    cells = []
    for j in range(LOWER_GRAM, UPPER_GRAM):
        cell = {"gram_left_index": j, "gram_right_index": j + 1,
                "issues": [], "root_count": None, "roots": [], "sorted_words_2^-40": []}
        cell["gram_guards_ticks_2^-64"] = [
            [saddle["integer"](x * GUARD) for x in guards[k]] if k in guards else None
            for k in (j, j + 1)
        ]
        cells.append(cell)
        if j in issues or j + 1 in issues:
            cell["issues"] = sorted({issues[k] for k in (j, j + 1) if k in issues})
            continue
        a, b = guards[j]
        c, d = guards[j + 1]
        if not a < b < c < d or not phase.speed(a.union(d)) > 0:
            cell["issues"] = ["gram_order_or_monotonicity"]
            continue
        cutoffs = [(t / phase.two_pi).sqrt().floor().unique_fmpz() for t in (a, b, c, d)]
        cell["cutoffs_at_guard_ticks"] = [None if k is None else int(k) for k in cutoffs]
        if cutoffs[1] is not None and cutoffs[2] is not None and cutoffs[1] != cutoffs[2]:
            cell["issues"] = ["cutoff_change_in_gram_box"]
            continue
        if cutoffs[0] is None or cutoffs[0] != cutoffs[3]:
            cell["issues"] = ["cutoff_at_gram_boundary_unresolved"]
            continue
        cutoff = int(cutoffs[0])
        if cutoff not in models:
            models[cutoff] = saddle["Model"](phase, cutoff, corrected=True)
        cell.update(isolate_cell(saddle, models[cutoff], (a, d), (b, c)))
    return cells


def null_height(reason):
    return {"word_2^-40": None, "word_2^-7": None,
            "word_2^-40_reason": reason, "word_2^-7_reason": reason}


def root_height(cell, ordinal):
    root = cell["roots"][ordinal - 1]
    return {**{k: v for k, v in root.items() if k.startswith("word_")},
            "gram_left_index": cell["gram_left_index"], "root_ordinal_in_cell": ordinal}


def rank_cells(cells):
    ranks, count, first_break = {}, NOMINAL_COUNT, None
    for cell in cells:
        size = cell["root_count"]
        if size is None and first_break is None:
            first_break = {"gram_left_index": cell["gram_left_index"], "after_nominal_rank": count,
                           "issues": cell["issues"]}
        if first_break is not None:
            cell["rank_state"] = None
            continue
        # These are model ranks using the nominal anchor and cell counts.
        cell["rank_state"] = {"before": count, "after": count + size}
        for ordinal in range(1, size + 1):
            ranks[count + ordinal] = root_height(cell, ordinal)
        count += size
    return ranks, first_break


def height_rows(saddle, native, phase, cells):
    ranks, first_break = rank_cells(cells)
    rows = []
    for n in TARGET:
        cell = cells[n - 2 - LOWER_GRAM]
        size = cell["root_count"]
        if size == 1:
            per_cell = root_height(cell, 1)
        else:
            reason = {0: "zero_roots", None: "cell_root_count_unresolved"}.get(size, "multiple_roots")
            per_cell = {**null_height(reason), "gram_left_index": n - 2}
        if n in ranks:
            ranked = ranks[n]
        elif first_break:
            ranked = {**null_height("cumulative_rank_unresolved"), "first_break": first_break}
        else:
            ranked = null_height("rank_beyond_upper_padding")

        try:
            height = native["midpoint"](n, phase.pi, phase.log_pi)
        except (ArithmeticError, AssertionError):
            smooth = null_height("smooth_midpoint_unresolved")
        else:
            smooth = {}
            for bits in (40, 7):
                word = round_interval((height.lower(), height.upper()), bits, saddle["integer"])
                smooth[f"word_2^-{bits}"] = word
                smooth[f"word_2^-{bits}_reason"] = None if word is not None else "rounding_unresolved"
        rows.append({"n": n, "predictions": {"smooth": smooth, "per_cell": per_cell, "ranked": ranked}})
    return rows, first_break


def error_evidence(error):
    return {"error_type": type(error).__name__, "detail": str(error)}


def read_labels(readout, word, preparation_error):
    center = arb(word) / WORD
    cell = center + arb(0, arb(1) / (2 * WORD))
    gauge = index = None
    try:
        spectra = readout.spectra(cell)
        table, _ = readout.raw["threshold_table"](readout.gauge, readout.reference, spectra)
        gauge, gauge_evidence = readout.gauge_label(table)
    except NATIVE_UNRESOLVED as error:
        gauge_evidence = {"kind": "enclosure_unresolved", **error_evidence(error)}
    if preparation_error is not None:
        magnetic_evidence = preparation_error
    else:
        try:
            index, magnetic_evidence = readout.magnetic_label(center, cell)
        except NATIVE_UNRESOLVED as error:
            magnetic_evidence = {"status": "enclosure_unresolved", **error_evidence(error)}
            if readout.magnetic_data is None:
                preparation_error = {**magnetic_evidence, "status": "preparation_unresolved"}
                magnetic_evidence = preparation_error
    f1_is_3 = None if index is None else int(index == 3)
    joint = 0 if 0 in (gauge, f1_is_3) else 1 if gauge == f1_is_3 == 1 else None
    return {
        "gauge": gauge, "F1": index, "F1_is_3": f1_is_3, "joint": joint,
        "gauge_reason": gauge_evidence["kind"] if gauge is None else None,
        "F1_reason": magnetic_evidence["status"] if index is None else None,
        "joint_reason": ("native_component_unresolved" if joint is None else None),
        "gauge_evidence": gauge_evidence, "magnetic_evidence": magnetic_evidence,
    }, preparation_error


def label_words(native, directory, rows):
    words = sorted({row["predictions"][mode]["word_2^-40"]
                    for row in rows for mode in ("per_cell", "ranked")
                    if row["predictions"][mode]["word_2^-40"] is not None})
    labels = {}
    if not words:
        return labels
    readout = native["Readouts"](directory)
    assert native["REFERENCE_ENDS"] == (1876945321, 1876945322)
    preparation_error = None
    for word in words:
        labels[str(word)], preparation_error = read_labels(readout, word, preparation_error)
    return labels


def attach_labels(rows, labels):
    for row in rows:
        for mode in ("per_cell", "ranked"):
            forecast = row["predictions"][mode]
            word = forecast["word_2^-40"]
            if word is None:
                reason = forecast["word_2^-40_reason"]
                forecast.update({key: None for key in ("gauge", "F1", "F1_is_3", "joint")})
                forecast.update({key: reason for key in ("gauge_reason", "F1_reason", "joint_reason")})
                continue
            record = labels[str(word)]
            forecast.update({key: value for key, value in record.items() if not key.endswith("_evidence")})


def summary(cells, rows, labels):
    result = {
        "cells_by_root_count": Counter(str(cell["root_count"]) for cell in cells),
        "certified_brackets": sum(len(cell["roots"]) for cell in cells),
        "native_unique_words": len(labels),
        "predictions": {},
    }
    for mode in MODELS:
        forecasts = [row["predictions"][mode] for row in rows]
        counts = {"height": sum(forecast["word_2^-40"] is not None for forecast in forecasts),
                  "word_2^-7": sum(forecast["word_2^-7"] is not None for forecast in forecasts)}
        if mode != "smooth":
            for field in ("gauge", "F1_is_3", "joint"):
                values = Counter(forecast[field] for forecast in forecasts)
                counts[field] = {"positive": values[1], "negative": values[0], "null": values[None]}
        result["predictions"][mode] = counts
    return result


def forecast(directory):
    ctx.prec, ctx.threads = PRECISION, 1
    saddle, native = load_sources(directory)
    phase = saddle["Phase"]()
    cells = gram_cells(saddle, phase)
    rows, first_break = height_rows(saddle, native, phase, cells)
    print(f"{len(cells)} Gram cells and {len(rows)} rows computed; starting native readout",
          file=sys.stderr, flush=True)
    labels = label_words(native, directory, rows)
    attach_labels(rows, labels)
    return {
        "format": FORMAT + "/v1", "stage": "forecast", "target": [TARGET.start, TARGET.stop - 1],
        "source_commit": PIN,
        "source_sha256": {SADDLE_SOURCE: SADDLE_HASH, READOUT_SOURCE: READOUT_HASH,
                          "native_bundle": BUNDLE_HASH},
        "provenance": {
            "model_selection": "the pinned first-saddle model has public retrospective evidence",
            "new_sample": "fixed contiguous indices; no target or padding truth used",
        },
        "anchor": {"gram_index": LOWER_GRAM, "nominal_count": NOMINAL_COUNT,
                   "count_status": "nominal_gram_index_only"},
        "upper_gram_index": UPPER_GRAM,
        "rank_first_break": first_break,
        "rounding": {"height_fraction_bits": 40, "coarse_fraction_bits": 7,
                     "bracket_fraction_bits": 64, "rule": "nearest_half_up_with_strict_cell"},
        "native_model": {"reference_index": 35,
                         "reference_guard_ticks_2^-24": [1876945321, 1876945322],
                         "reference_role": "fixed_public_model_input",
                         "feedback": 1, "gauge_window": [["-9/20", "-2/5"], ["12 log(10)", "13 log(10)"]],
                         "wilson_mass": "139/40", "wilson_charge": 1, "clock_winding": 1,
                         "scope": "closed 2^-40 height cell at feedback 1 throughout the declared gauge window"},
        "bounds": {"arb_precision_bits": PRECISION, "threads": 1, "gram_partition_depth": 16,
                   "root_refinement_rounds": 80, "native_gauge_image_attempts": 12},
        "score_protocol": "ch39-ranked-saddle-8388609-forecast.md#预登记评分",
        "summary": summary(cells, rows, labels),
        "cells": cells, "rows": rows, "native_readouts_by_word_2^-40": labels,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, required=True, help="existing project cache directory")
    args = parser.parse_args()
    with TemporaryDirectory(dir=args.scratch, prefix=FORMAT + "-") as temp:
        record = forecast(Path(temp))
    output = json.dumps(record, sort_keys=True, ensure_ascii=True, allow_nan=False, separators=(",", ":"))
    sys.stdout.buffer.write(output.encode("ascii") + b"\n")


if __name__ == "__main__":
    main()
