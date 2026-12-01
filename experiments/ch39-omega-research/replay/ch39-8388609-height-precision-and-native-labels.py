#!/usr/bin/env python3
"""Replay interval transport and whole-height-cell tests for 64 frozen ranks."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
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
import numpy as np

HERE = Path(__file__).resolve().parent
REPLAY = "experiments/ch39-omega-research/replay"
FORECAST_COMMIT = "c6a154dc0e811cb96ff833e53374ec6ee3d9639b"
STEM = "ch39-ranked-saddle-8388609-forecast"
FORECAST_HASHES = {
    "json": "ad9ff650b5402ec2d5ef581cb036dd3b4bc13a0fcf12c2138d7ed18a6a6dbdac",
    "py": "9a0abc5211f76150fb2ce67f577e1f84e0e14781a7894c238481946fade93894",
}
TARGET = range(8388609, 8388673)
BITS = range(7, 21)
GRID = 1 << 64
SCALE = 10**12
MAX_SLOPE_TICKS = 467784599075
MOTION_TICKS = 18 * MAX_SLOPE_TICKS


def load_forecast():
    blobs = {}
    for suffix, digest in FORECAST_HASHES.items():
        name = f"{STEM}.{suffix}"
        blob = check_output(["git", "show", f"{FORECAST_COMMIT}:{REPLAY}/{name}"], cwd=HERE)
        if sha256(blob).hexdigest() != digest:
            raise ArithmeticError(f"pinned SHA-256 mismatch for {name}")
        blobs[suffix] = blob
    path = str(HERE / f"{STEM}.py")
    pinned = {"__file__": path, "__name__": "_pinned_forecast"}
    exec(compile(blobs["py"], path, "exec"), pinned)
    forecast = json.loads(blobs["json"])
    assert forecast["format"] == f"{STEM}/v1"
    assert [row["n"] for row in forecast["rows"]] == list(TARGET)
    assert pinned["PIN"] == forecast["source_commit"]
    assert forecast["source_sha256"] == {
        pinned["SADDLE_SOURCE"]: pinned["SADDLE_HASH"],
        pinned["READOUT_SOURCE"]: pinned["READOUT_HASH"],
        "native_bundle": pinned["BUNDLE_HASH"],
    }
    return forecast, pinned


def number(ticks):
    return arb(ticks) / GRID


def ball(ends):
    return number(ends[0]).union(number(ends[1]))


def hull(intervals):
    return min(lo for lo, _ in intervals), max(hi for _, hi in intervals)


def includes(outer, inner):
    return outer[0] <= inner[0] <= inner[1] <= outer[1]


def cell(word, bits):
    half = GRID >> (bits + 1)
    return (2 * word - 1) * half, (2 * word + 1) * half


def word_from_guard(guard, bits):
    step = GRID >> bits
    word = (guard[0] + step // 2) // step
    lo, hi = cell(word, bits)
    assert lo < guard[0] <= guard[1] < hi
    return word


def endpoint_certificate(n, guard, phase):
    counts, signs = [], []
    for tick in guard:
        height = number(tick)
        count = height.zeta_nzeros().unique_fmpz()
        assert count is not None
        counts.append(int(count))
        value = acb(0, phase.theta(height)).exp() * acb(arb(1)/2, height).zeta()
        assert value.imag.contains(0)
        signs.append(1 if value.real > 0 else -1 if value.real < 0 else 0)
    assert counts == [n - 1, n] and signs[0] * signs[1] == -1
    return {"guard_ticks_2^-64": guard, "strip_counts": counts, "hardy_signs": signs}


def indexed_guard(n, z, phase):
    assert z.real == arb(1)/2 and z.imag.is_finite()
    ordinate = z.imag * GRID
    lo = int(ordinate.lower().floor().unique_fmpz()) - 1
    hi = int(ordinate.upper().ceil().unique_fmpz()) + 1
    assert number(lo) < z.imag < number(hi)
    return endpoint_certificate(n, (lo, hi), phase)


def excursion(ends, center):
    return max(abs(point - center) for point in ends)


def schur_margin(ends, center, gap_ticks):
    """Round motion up on the e12 grid and subtract it from the pinned lower bound."""
    motion = (MOTION_TICKS * excursion(ends, center) + GRID - 1) // GRID
    return gap_ticks - motion


def target_spectra(readout, height):
    """Use the pinned pencil and inertia with wider rank probes for coarse cells."""
    result = []
    arc = readout.arcs
    for charge in readout.raw["CHARGES"]:
        mid_links = arc.links(height.mid(), charge, raw=True)
        links = arc.links(height, charge, raw=True)
        assert arc.count(arb(0), links) == 0
        assert arc.count(arb(readout.raw["HEAVY_TEST"]), links) == 9
        levels = []
        for rank, proposal in enumerate(arc.float_levels(mid_links)):
            ends = []
            for required_count, sign in enumerate((-1, 1), 1):
                for attempt in range(22):
                    probe = arb(proposal) + sign * (arb(2)**attempt / 50_000_000)
                    if not 0 < probe < 16:
                        break
                    try:
                        count = arc.count(probe, links)
                    except (AssertionError, ZeroDivisionError):
                        continue
                    if (count <= rank if sign == -1 else count > rank):
                        ends.append(probe)
                        break
                if len(ends) != required_count:
                    raise ArithmeticError(f"rank probe unresolved for charge {charge}, rank {rank+1}")
            levels.append(ends[0].union(ends[1]).log()/2 - arb(32).log())
        result.append(levels)
    return result


def gauge_on(readout, ends):
    try:
        spectra = target_spectra(readout, ball(ends))
        table, thresholds = readout.raw["threshold_table"](readout.gauge, readout.reference, spectra)
        gauge, evidence = readout.gauge_label(table)
    except (ArithmeticError, AssertionError, ValueError, np.linalg.LinAlgError) as error:
        return None, {"kind": "enclosure_unresolved", "error": type(error).__name__,
                      "detail": str(error)}
    return gauge, {**evidence, "thresholds": thresholds}


def sample_magnetic(readout, ends, expected, proposal_data):
    """Search at two interior points. Only interval-certified results become witnesses."""
    base, hops = proposal_data
    width = ends[1] - ends[0]
    witnesses = []
    for height in (ends[0] + width // 256, ends[1] - width // 256):
        # The floating test proposes an alternate label only.
        h = float(number(height))
        matrix = base.copy()
        for i, j, coeff, rate in hops:
            phase = np.exp(1j * ((rate * h) % (2*np.pi))) - 1
            block = coeff * phase
            matrix[i:i+4, j:j+4] += block
            matrix[j:j+4, i:i+4] += block.conj().T
        proposed = int(np.count_nonzero(np.linalg.eigvalsh(matrix) < 0)) - 518
        if proposed == expected:
            continue
        radius = GRID >> 25
        witness = height - radius, height + radius
        assert ends[0] < witness[0] < witness[1] < ends[1]
        index, evidence = readout.magnetic_label(number(height), ball(witness))
        if index is not None and index != expected:
            witnesses.append({"ends_ticks_2^-64": witness, "F1": index, "magnetic": evidence})
    return witnesses


def magnetic_proposals(readout, center, expected):
    # The pinned routine prepares and verifies its free inverse and reference inertia.
    point = number(center)
    index, _ = readout.magnetic_label(point, point + arb(0, arb(1)/2**41))
    assert index == expected
    base, _, coefficients, links = readout.magnetic_data
    degree = Counter()
    for i, j, _, p, q in links:
        degree[i] += abs(p) + abs(q)
        degree[j] += abs(p) + abs(q)
    assert max(degree.values()) == 18
    a, b = map(float, readout.slopes)
    coeffs = [np.array(matrix.tolist(), dtype=complex) for matrix in coefficients]
    hops = [(i, j, coeffs[k], p*a + q*b) for i, j, k, p, q in links]
    return np.array(base.tolist(), dtype=complex), hops


def recover(forecast, phase):
    rows = []
    zeros = acb.zeta_zeros(TARGET.start, len(TARGET))
    for row, z in zip(forecast["rows"], zeros, strict=True):
        n = row["n"]
        proof = indexed_guard(n, z, phase)
        guard = proof["guard_ticks_2^-64"]
        true_word = word_from_guard(guard, 40)
        words = {b: word_from_guard(guard, b) for b in BITS}
        ranked = row["predictions"]["ranked"]
        predicted = ranked["word_2^-40"]
        entry = forecast["native_readouts_by_word_2^-40"][str(predicted)]
        assert words[7] == ranked["word_2^-7"]
        model_cell = forecast["cells"][ranked["gram_left_index"] - forecast["anchor"]["gram_index"]]
        root = model_cell["roots"][ranked["root_ordinal_in_cell"] - 1]
        ranked_bracket = root["bracket_ticks_2^-64"]
        assert word_from_guard(ranked_bracket, 40) == predicted
        assert word_from_guard(ranked_bracket, 7) == words[7]
        assert root["word_2^-40"] == predicted and root["word_2^-7"] == words[7]
        magnetic = entry["magnetic_evidence"]
        assert entry["gauge"] == ranked["gauge"] == 0 and entry["gauge_evidence"]["kind"] == "separated"
        assert magnetic["status"] == "invertible"
        assert ranked["F1"] == entry["F1"] == magnetic["I"] == magnetic["negative"] - 518
        assert magnetic["negative"] + magnetic["positive"] == 1036
        gap = magnetic["schur_ticks"]
        assert type(gap) is int and gap > 0
        center = predicted * (GRID >> 40)
        transport = hull([cell(true_word, 40), cell(predicted, 40)])
        motion_margin = schur_margin(transport, center, gap)
        assert motion_margin > 0
        rows.append({
            "n": n, "index_certificate": proof, "true_word_2^-40": true_word,
            "ranked_word_2^-40": predicted, "ranked_bracket_ticks_2^-64": ranked_bracket,
            "ranked_F1": entry["F1"], "ranked_schur_gap_lower_e12": gap,
            "transport": {"ends_ticks_2^-64": transport, "schur_gap_lower_e12": motion_margin},
            "cells": {b: {"word": w, "ends_ticks_2^-64": cell(w, b),
                          "ranked_word": word_from_guard(ranked_bracket, b)} for b, w in words.items()},
        })
    return rows


def classify_row(readout, row, tolerance, proposals):
    cert = row["index_certificate"]
    guard = cert["guard_ticks_2^-64"]
    center = row["ranked_word_2^-40"] * (GRID >> 40)
    gap = row["ranked_schur_gap_lower_e12"]
    transport = row["transport"]
    safe = guard[0] - tolerance, guard[1] + tolerance
    margin = schur_margin(safe, center, gap)
    assert margin > 0
    tested = hull([transport["ends_ticks_2^-64"], safe])
    gauge, evidence = gauge_on(readout, tested)
    assert gauge == 0, (row["n"], evidence)
    row["transport_and_tolerance_gauge_evidence"] = {"ends_ticks_2^-64": tested, **evidence}
    transport["gauge"], transport["F1"] = gauge, row["ranked_F1"]
    row["true_height_tolerance"] = {"ends_ticks_2^-64": safe, "schur_gap_lower_e12": margin, "gauge": gauge}

    cells = row["cells"]
    witnesses = []
    searched = []
    if gap == 90_000_000:
        searched.append(7)
        witnesses = sample_magnetic(readout, cells[7]["ends_ticks_2^-64"], row["ranked_F1"], proposals)
    row["alternative_F1_witnesses"] = witnesses
    row["sampled_bits"] = searched

    certified = [tested]
    for record in cells.values():
        ends = record["ends_ticks_2^-64"]
        if any(includes(previous, ends) for previous in certified):
            record["gauge"] = 0
        else:
            record["gauge"], record["gauge_evidence"] = gauge_on(readout, ends)
            if record["gauge"] == 0:
                certified.append(ends)
        margin = schur_margin(ends, center, gap)
        record["ranked_center_schur_margin_e12"] = margin
        if margin > 0:
            record["F1_status"], record["F1"] = "constant", row["ranked_F1"]
        else:
            matches = [i for i, w in enumerate(witnesses) if includes(ends, w["ends_ticks_2^-64"])]
            record["F1_status"] = "distinct_certified_heights" if matches else "unresolved"
            record["witness_indices"] = matches


def replay(directory):
    ctx.prec, ctx.threads = 160, 1
    forecast, pinned = load_forecast()
    saddle, native = pinned["load_sources"](directory)
    phase = saddle["Phase"]()
    model = forecast["native_model"]
    assert model == {
        "reference_index": 35, "reference_guard_ticks_2^-24": [1876945321, 1876945322],
        "feedback": 1, "gauge_window": [["-9/20", "-2/5"], ["12 log(10)", "13 log(10)"]],
        "wilson_mass": "139/40", "wilson_charge": 1, "clock_winding": 1,
        "scope": "closed 2^-40 height cell at feedback 1 throughout the declared gauge window",
        "reference_role": "fixed_public_model_input",
    }
    assert tuple(model["reference_guard_ticks_2^-24"]) == native["REFERENCE_ENDS"]
    ref = endpoint_certificate(35, tuple(t << 40 for t in native["REFERENCE_ENDS"]), phase)
    rows = recover(forecast, phase)
    tolerance = GRID
    while not all(schur_margin(
            (r["index_certificate"]["guard_ticks_2^-64"][0] - tolerance,
             r["index_certificate"]["guard_ticks_2^-64"][1] + tolerance),
            r["ranked_word_2^-40"] * (GRID >> 40), r["ranked_schur_gap_lower_e12"]) > 0
            for r in rows):
        tolerance //= 2
        assert tolerance > 0
    readout = native["Readouts"](directory)
    assert all(arb(0) < slope < arb(MAX_SLOPE_TICKS)/SCALE for slope in readout.slopes)
    first = rows[0]
    proposals = magnetic_proposals(readout, first["ranked_word_2^-40"] * (GRID >> 40), first["ranked_F1"])
    for row in rows:
        classify_row(readout, row, tolerance, proposals)
    by_bits = {}
    for b in BITS:
        records = [row["cells"][b] for row in rows]
        counts = Counter(r["F1_status"] for r in records)
        by_bits[b] = {
            "shared_words": sum(r["word"] == r["ranked_word"] for r in records),
            "gauge_no_root": sum(r["gauge"] == 0 for r in records),
            "gauge_all_have_root": sum(r["gauge"] == 1 for r in records),
            "gauge_unresolved": sum(r["gauge"] is None for r in records),
            "F1_constant": counts["constant"],
            "F1_distinct_certified_heights": counts["distinct_certified_heights"],
            "F1_unresolved": counts["unresolved"],
            "both_constant": sum(r["gauge"] == 0 and r["F1_status"] == "constant" for r in records),
            "changed_F1_indices": [row["n"] for row, r in zip(rows, records, strict=True)
                                   if r["F1_status"] == "distinct_certified_heights"],
        }
    sufficient = [b for b, summary in by_bits.items() if summary["both_constant"] == len(rows)]
    assert sufficient
    return {
        "format": "ch39-8388609-height-precision-and-native-labels/v1",
        "target": [TARGET.start, TARGET.stop - 1], "forecast_commit": FORECAST_COMMIT,
        "forecast_sha256_by_extension": FORECAST_HASHES, "readout_source_commit": pinned["PIN"],
        "readout_source_sha256": forecast["source_sha256"], "model": model, "reference": ref,
        "runtime": {"python": sys.version.split()[0], "python_flint": flint.__version__,
                    "flint": flint.__FLINT_VERSION__, "numpy": np.__version__, "threads": 1},
        "bounds": {"max_clock_slope_upper_e12": MAX_SLOPE_TICKS, "motion_factor": 18,
                   "common_true_height_tolerance_ticks_2^-64": tolerance,
                   "minimum_transport_schur_gap_lower_e12": min(
                       r["transport"]["schur_gap_lower_e12"] for r in rows),
                   "minimum_tolerance_schur_gap_lower_e12": min(
                       r["true_height_tolerance"]["schur_gap_lower_e12"] for r in rows)},
        "shared_7_bit_words": len(rows), "transport_gauge_no_root": len(rows),
        "transport_F1_histogram": dict(Counter(r["ranked_F1"] for r in rows)),
        "whole_true_cells": by_bits,
        "first_sample_wide_sufficient_tested_bits": min(sufficient),
        "all_sufficient_tested_bits": sufficient,
        "rows": rows,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, required=True, help="existing project cache directory")
    args = parser.parse_args()
    with TemporaryDirectory(dir=args.scratch, prefix="ch39-8388609-height-precision-") as tmp:
        result = replay(Path(tmp))
    print(json.dumps(result, sort_keys=True, ensure_ascii=True, allow_nan=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
