"""Freeze a blind, prototype-enriched holdout for the fixed finite saddle model."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from hashlib import sha256
from heapq import nsmallest
import json
import os
from pathlib import Path
from runpy import run_path
from struct import Struct
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

from flint import arb, ctx


FORMAT = "ch39-ranked-saddle-16777217-enriched-forecast"
HERE = Path(__file__).resolve().parent
REPLAY = "experiments/ch39-omega-research/replay"
PIN = "c6a154dc0e811cb96ff833e53374ec6ee3d9639b"
REFERENCE_FORECAST = "ch39-ranked-saddle-8388609-forecast.py"
REFERENCE_FORECAST_HASH = "9a0abc5211f76150fb2ce67f577e1f84e0e14781a7894c238481946fade93894"
PROTOTYPE_PIN = "9b0fe5ddf6388e86805415db2d6674058e20fb7f"
PROTOTYPE_SOURCE = "ch39-three-index-finite-height-to-joint-readout.md"
PROTOTYPE_HASH = "914312f71d70aa63865136ee1ecbd574b33aa80f5315dd3f1824921d6fe18890"
PROTOTYPE_WORDS = {99596: 82079084616055210, 4194321: 2459232038261786927}
POOL = range(16777217, 16809985)
POOL_ROW = Struct(">IQII")
TURN, WORD, GUARD = 2**32, 2**40, 2**64
BITS = (40, 7)
MARGIN_SCALE = 10**12
CONTROL_PREFIX = "ch39-enriched-control-v2:"
NATIVE_FIELDS = ("gauge", "F1", "F1_is_3", "joint")


def load_sources(directory):
    source_hashes = {}

    def pinned_bytes(commit, name, expected=None):
        data = check_output(["git", "show", f"{commit}:{REPLAY}/{name}"], cwd=HERE)
        digest = sha256(data)
        if expected is not None and digest.hexdigest() != expected:
            raise ValueError(f"frozen SHA-256 mismatch: {name}")
        source_hashes[name] = {"commit": commit, "sha256": digest.hexdigest()}
        return data, digest.digest()

    def stage(name, expected=None):
        data, digest = pinned_bytes(PIN, name, expected)
        (directory / name).write_bytes(data)
        return digest

    prototype_source, _ = pinned_bytes(PROTOTYPE_PIN, PROTOTYPE_SOURCE, PROTOTYPE_HASH)
    for n, word in PROTOTYPE_WORDS.items():
        rows = [line.split(b"|") for line in prototype_source.splitlines()
                if line.startswith(f"| {n:,} |".encode("ascii"))]
        assert sum(len(fields) > 5 and fields[5].strip() == str(word).encode("ascii")
                   for fields in rows) == 1

    stage(REFERENCE_FORECAST, REFERENCE_FORECAST_HASH)
    fixed = run_path(str(directory / REFERENCE_FORECAST))
    stage(fixed["SADDLE_SOURCE"], fixed["SADDLE_HASH"])
    stage(fixed["READOUT_SOURCE"], fixed["READOUT_HASH"])
    native = run_path(str(directory / fixed["READOUT_SOURCE"]))
    bundle = sha256()
    for suffix in native["PINNED_READOUT_SOURCES"]:
        name = f"ch39-{suffix}.py"
        bundle.update(name.encode("ascii") + b"\0" + stage(name))
    assert bundle.hexdigest() == fixed["BUNDLE_HASH"]
    saddle = run_path(str(directory / fixed["SADDLE_SOURCE"]))
    return fixed, saddle, native, source_hashes


def make_turns(native, phase):
    rates = tuple(TURN * slope / phase.two_pi for slope in native["angular_slopes"]())

    def turns(word):
        values = [native["round_half_up"](rate * word / WORD) for rate in rates]
        return [tick % TURN for tick, _ in values], min(margin for _, margin in values)

    return turns


def distance(a, b):
    return sum(min((x - y) % TURN, (y - x) % TURN)**2 for x, y in zip(a, b, strict=True))


def pool_input(saddle, native, phase, turns):
    rows = {}
    digest = sha256()
    height_margin, turn_margin = arb(1), arb(1)
    for n in POOL:
        height = native["midpoint"](n, phase.pi, phase.log_pi)
        word, margin = native["round_half_up"](height * WORD)
        height_margin = min(height_margin, margin)
        ticks, margin = turns(word)
        turn_margin = min(turn_margin, margin)
        digest.update(POOL_ROW.pack(n, word, *ticks))
        rows[n] = word, ticks, height
    lower_margins = [saddle["integer"]((v * MARGIN_SCALE).floor())
                     for v in (height_margin, turn_margin)]
    return rows, digest.hexdigest(), lower_margins


def select_sites(pool, prototypes):
    centers = []
    for source in (*prototypes, *prototypes, *prototypes, *prototypes):
        ticks = prototypes[source]["turn_ticks_2^-32"]
        squared, center = min(
            (distance(pool[n][1], ticks), n)
            for n in range(POOL.start + 12, POOL.stop - 12)
            if all(abs(n - prev["center"]) > 32 for prev in centers)
        )
        centers.append({"center": center, "prototype": source, "smooth_distance_ticks_squared": squared})

    controls = nsmallest(8, (
        (sha256(f"{CONTROL_PREFIX}{n}".encode("ascii")).hexdigest(), n)
        for n in POOL if all(abs(n - item["center"]) > 12 for item in centers)
    ))
    return centers, controls


def make_cells(fixed, saddle, phase):
    models = {}

    @cache
    def certify(j):
        cell = {"gram_left_index": j, "gram_right_index": j + 1, "issues": [],
                "root_count": None, "roots": [], "sorted_words_2^-40": []}
        guards, issues = [], set()
        for k in (j, j + 1):
            try:
                guards.append(phase.gram_guard(k))
            except saddle["Unresolved"] as error:
                guards.append(None)
                issues.add(str(error))
        cell["gram_guards_ticks_2^-64"] = [
            [saddle["integer"](x * GUARD) for x in guard] if guard else None
            for guard in guards
        ]
        if issues:
            cell["issues"] = sorted(issues)
            return cell

        (a, b), (c, d) = guards
        if not a < b < c < d or not phase.speed(a.union(d)) > 0:
            cell["issues"] = ["gram_order_or_monotonicity"]
            return cell
        cutoffs = [(t / phase.two_pi).sqrt().floor().unique_fmpz() for t in (a, b, c, d)]
        cell["cutoffs_at_guard_ticks"] = [None if k is None else int(k) for k in cutoffs]
        if cutoffs[1] is not None and cutoffs[2] is not None and cutoffs[1] != cutoffs[2]:
            cell["issues"] = ["cutoff_change_in_gram_box"]
        elif cutoffs[0] is None or cutoffs[0] != cutoffs[3]:
            cell["issues"] = ["cutoff_at_gram_boundary_unresolved"]
        else:
            cutoff = int(cutoffs[0])
            if cutoff not in models:
                models[cutoff] = saddle["Model"](phase, cutoff, corrected=True)
            cell.update(fixed["isolate_cell"](saddle, models[cutoff], (a, d), (b, c)))
        return cell

    return certify


def rank_window(fixed, cell_at, lower, upper):
    count = lower + 1
    ranks, cells = {}, []
    first_break = None
    for j in range(lower, upper):
        cell = dict(cell_at(j))
        size = cell["root_count"]
        if size is None and first_break is None:
            first_break = {"gram_left_index": j, "after_nominal_rank": count, "issues": cell["issues"]}
        if first_break is None:
            cell["rank_state"] = {"before": count, "after": count + size}
            for ordinal in range(1, size + 1):
                ranks[count + ordinal] = fixed["root_height"](cell, ordinal)
            count += size
        else:
            cell["rank_state"] = None
        cells.append(cell)
    proof = {"lower_gram_index": lower, "upper_gram_index": upper,
             "nominal_count_at_lower_gram": lower + 1,
             "nominal_count_at_upper_gram": count if first_break is None else None,
             "first_break": first_break, "cells": cells}
    return ranks, proof


def prediction(fixed, saddle, pool, ranks, proof, n):
    word, ticks, height = pool[n]
    coarse = fixed["round_interval"]((height.lower(), height.upper()), 7, saddle["integer"])
    smooth = {
        "word_2^-40": word, "word_2^-40_reason": None, "turn_ticks_2^-32": ticks,
        "word_2^-7": coarse, "word_2^-7_reason": None if coarse is not None else "rounding_unresolved",
        "enclosure_ticks_2^-128": saddle["ticks"](height, 2**128),
    }
    if n in ranks:
        corrected = dict(ranks[n])
    elif proof["first_break"]:
        corrected = {**fixed["null_height"]("cumulative_rank_unresolved"),
                     "first_break": proof["first_break"]}
    else:
        corrected = fixed["null_height"]("rank_beyond_upper_padding")
    return {"n": n, "smooth": smooth, "corrected": corrected}


def enrich(fixed, saddle, turns, pool, cell_at, centers, prototypes):
    rows, windows = [], {}
    for entry in centers:
        center, source = entry["center"], entry["prototype"]
        source_ticks = prototypes[source]["turn_ticks_2^-32"]
        ranks, proof = rank_window(fixed, cell_at, center - 10, center + 8)
        windows[f"center/{center}"] = proof
        eligible, candidates = [], []
        for n in range(center - 5, center + 6):
            row = prediction(fixed, saddle, pool, ranks, proof, n)
            corrected = row["corrected"]
            word = corrected["word_2^-40"]
            candidate = {"n": n, "corrected": corrected, "distance_ticks_squared": None}
            if word is not None:
                ticks, _ = turns(word)
                corrected["turn_ticks_2^-32"] = ticks
                candidate["distance_ticks_squared"] = distance(ticks, source_ticks)
                eligible.append((candidate["distance_ticks_squared"], n, row))
            candidates.append(candidate)

        choices = sorted(eligible)[:2]
        entry["inner_candidates"] = candidates
        entry["eligible_count"] = len(eligible)
        entry["choices"] = [
            {"slot": i, "n": n, "distance_ticks_squared": squared, "reason": None}
            for i, (squared, n, _) in enumerate(choices, 1)
        ]
        for i in range(len(choices) + 1, 3):
            entry["choices"].append({"slot": i, "n": None, "distance_ticks_squared": None,
                                     "reason": "fewer_than_two_ranked_heights_with_certified_40_bit_words"})
        for i, (squared, n, row) in enumerate(choices, 1):
            rows.append({**row, "group": "enriched", "center": center, "slot": i,
                         "prototype": source, "distance_ticks_squared": squared,
                         "sample_reason": "nearest_corrected_turns_in_center_inner_set",
                         "window": f"center/{center}"})
    return rows, windows


def attach_native(fixed, native, directory, rows):
    assert native["REFERENCE_ENDS"] == (1876945321, 1876945322)
    words = sorted({row["corrected"]["word_2^-40"] for row in rows} - {None})
    labels = {}
    if words:
        readout = native["Readouts"](directory)
        preparation_error = None
        for word in words:
            labels[str(word)], preparation_error = fixed["read_labels"](readout, word, preparation_error)
    for row in rows:
        corrected = row["corrected"]
        word = corrected["word_2^-40"]
        if word is None:
            reason = corrected["word_2^-40_reason"]
            row["native"] = {**dict.fromkeys(NATIVE_FIELDS),
                             **dict.fromkeys(("gauge_reason", "F1_reason", "joint_reason"), reason)}
        else:
            row["native"] = {k: v for k, v in labels[str(word)].items() if not k.endswith("_evidence")}
    return labels


def group_summary(rows, slots):
    height = {model: {f"word_2^-{bits}_available": sum(row[model][f"word_2^-{bits}"] is not None
                                                     for row in rows)
                      for bits in BITS}
              for model in ("corrected", "smooth")}
    native = {}
    for field in ("gauge", "F1_is_3", "joint"):
        counts = Counter(row["native"][field] for row in rows)
        native[field] = {"positive": counts[1], "negative": counts[0],
                         "null": counts[None], "decided": counts[0] + counts[1]}
    return {"planned_slots": slots, "missing_slots": slots - len(rows),
            "selected_indices": [row["n"] for row in rows], "selected_count": len(rows),
            "height": height, "native": native,
            "F1_counts": dict(Counter(str(row["native"]["F1"]) for row in rows))}


def forecast(directory):
    fixed, saddle, native, sources = load_sources(directory)
    ctx.prec, ctx.threads = fixed["PRECISION"], 1
    phase = saddle["Phase"]()
    turns = make_turns(native, phase)
    prototypes = {}
    for n, word in PROTOTYPE_WORDS.items():
        ticks, margin = turns(word)
        prototypes[n] = {"n": n, "word_2^-40": word, "turn_ticks_2^-32": ticks,
                         "turn_margin_lower_e12_ticks": saddle["integer"]((margin * MARGIN_SCALE).floor()),
                         "published_labels": {"gauge": 1, "F1": 3, "joint": 1}}
    pool, digest, margins = pool_input(saddle, native, phase, turns)
    centers, controls = select_sites(pool, prototypes)
    print("32768 smooth midpoints certified; 8 centers and 8 controls selected", file=sys.stderr, flush=True)
    cell_at = make_cells(fixed, saddle, phase)
    rows, windows = enrich(fixed, saddle, turns, pool, cell_at, centers, prototypes)
    for key, n in controls:
        ranks, proof = rank_window(fixed, cell_at, n - 5, n + 3)
        window = f"control/{n}"
        windows[window] = proof
        row = prediction(fixed, saddle, pool, ranks, proof, n)
        rows.append({**row, "group": "control", "control_sha256": key, "prototype": None,
                     "sample_reason": "lowest_hash_outside_all_center_bands", "window": window})
    assert len(rows) == len({row["n"] for row in rows})
    rows.sort(key=lambda row: row["n"])
    print(f"{cell_at.cache_info().currsize} Gram cells and {len(rows)} rows computed; starting native readout",
          file=sys.stderr, flush=True)
    labels = attach_native(fixed, native, directory, rows)
    summary = {
        "selected": group_summary(rows, 24),
        "enriched": group_summary([row for row in rows if row["group"] == "enriched"], 16),
        "control": group_summary([row for row in rows if row["group"] == "control"], 8),
        "by_source_prototype": {str(n): group_summary([row for row in rows if row["prototype"] == n], 8)
                                for n in prototypes},
    }
    return {
        "format": FORMAT + "/v1", "stage": "forecast", "source_sha256": sources,
        "model_commit": PIN, "native_bundle_sha256": fixed["BUNDLE_HASH"],
        "pool_selection": {
            "inclusive_bounds": [POOL.start, POOL.stop - 1], "rows": len(POOL),
            "input_sha256": digest, "row_bytes": ">IQII: n,smooth_word_2^-40,turn1,turn2",
            "height_then_turn_margin_lower_e12_ticks": margins, "chords": list(native["CHORDS"]),
            "height_fraction_bits": 40, "turn_fraction_bits": 32,
            "turn_rule": "half_up at the certified 40-bit height word center, reduce modulo 2^32",
            "distance_rule": "sum of squared shortest unsigned circular distances in integer turn ticks",
            "center_tie_break": "smaller_n", "center_edge_padding": 12, "center_minimum_separation": 33,
            "prototype_visit_order": list(PROTOTYPE_WORDS) * 4,
            "inner_radius": 5, "choices_per_center": 2, "choice_tie_break": "smaller_n",
            "control_exclusion_radius": 12, "control_count": 8, "control_hash_ascii_prefix": CONTROL_PREFIX,
        },
        "anchor_convention": {
            "meaning": "nominal count j+1 at G_j; no actual counting or reanchoring",
            "center_guard_offsets": [-10, 8], "control_guard_offsets": [-5, 3],
            "root_order": "every corrected root in ascending order, retaining the certified prefix at first break",
            "guard_fraction_bits": 64, "word_fraction_bits": list(BITS),
        },
        "native_model": {"reference_index": 35,
                         "reference_guard_ticks_2^-24": list(native["REFERENCE_ENDS"]),
                         "feedback": 1, "gauge_window": [["-9/20", "-2/5"], ["12 log(10)", "13 log(10)"]],
                         "wilson_mass": "139/40", "wilson_charge": 1, "clock_winding": 1,
                         "height_cell": "closed nearest-2^-40 cell around corrected word"},
        "bounds": {"arb_precision_bits": fixed["PRECISION"], "threads": 1,
                   "gram_partition_depth": 16, "root_refinement_rounds": 80,
                   "native_gauge_image_attempts": 12},
        "score_protocol": FORMAT + ".md#预登记评分",
        "prototypes": list(prototypes.values()), "centers": centers,
        "controls_in_hash_order": [{"n": n, "sha256": key} for key, n in controls],
        "summary": summary, "rows": rows, "windows": windows, "unique_gram_cells": cell_at.cache_info().currsize,
        "native_readouts_by_word_2^-40": labels,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, required=True, help="existing project cache directory")
    args = parser.parse_args()
    with TemporaryDirectory(dir=args.scratch, prefix=FORMAT + "-") as temporary:
        result = forecast(Path(temporary))
    output = json.dumps(result, sort_keys=True, ensure_ascii=True, allow_nan=False, separators=(",", ":"))
    sys.stdout.buffer.write(output.encode("ascii") + b"\n")


if __name__ == "__main__":
    main()
