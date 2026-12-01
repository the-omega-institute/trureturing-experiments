"""Replay the cutoff at #99596 and classify the two published joint examples."""

from argparse import ArgumentParser
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import arb, ctx


FORMAT = "ch39-saddle-seam-99596-two-joint-zeros"
COMMIT = "c87e57d4752641f4005363a57d79e4c9b43e84d0"
ARCHIVE_SHA256 = "5be84f594b7c09624cbfbb6ca5bae45fa1db2556a28eb752347656e0ef44cd95"
SADDLE = "ch39-first-saddle-corrected-gram-heights.py"
READOUT = "ch39-raw-mirror-enriched-4194305-forecast.py"
REVEAL = "ch39-raw-mirror-enriched-4194305-reveal.json"
DENSITY = "ch39-raw-mirror-gauge-density-at-99596.md"
SEPARATION = "ch39-99596-finite-height-word-gauge-separation.md"
SEVEN_BITS = "ch39-99596-minimum-joint-height-word.md"
SECANT = "ch39-raw-mirror-finite-integer-secant.md"
ACTUAL_HIGH = "ch39-4194321-actual-joint-continuation.md"
GAUGE_PROOF = "ch39-4194321-actual-joint-continuation.py"
CONTINUATION = "ch39-all-strength-gauge-root-continuation.py"
SOURCE_HASHES = {
    SADDLE: "7d40c23e7eb749d1987f160fbfba82508e0c1ac19dc0945731b306176037bf60",
    READOUT: "c69ebf5fc58bde0087a5aaea44fbbb773c1272e120a0bed6e065da05fdeddfcb",
    REVEAL: "77f11c2b9507d2f2c4063175925c8c787faf3cc5f6dd80ecbd9820573257a4f2",
    DENSITY: "46c9f4f83babe82dc215daf5a5dc104f6f266a9b0f4dd5bbc5cc4e9cd57b4171",
    SEPARATION: "ab2a99c13359079cfdce38fb0f9585d22dd130b3f215b8c1b5b1b70dca3bd147",
    SEVEN_BITS: "e4b7cdc0f219992c3e3e28854281dc6b660813a68faceb410e556c94ba404748",
    SECANT: "e709610f117125a023c230d9e6c3cf61a525aa3a248cb7f4d6969bd5e1e21d57",
    ACTUAL_HIGH: "11fc661d2b1728589f7b96215c68bdb9c49ab0f09cd938027cccd040679346fb",
    GAUGE_PROOF: "c6a52936fb83de7f5aa241619c63f1429f0fc9a8d9fc5330be92a9453eb9ff1a",
    CONTINUATION: "c62f320033114cf22f5e206c8549b021f40a841f90b170919b1f9b9f4a21dfc7",
}
INDICES = (99596, 4194321)
MODES = ("corrected", "main_sum")
SCALE = 2**40
GUARD = 2**64
E12 = 10**12
E18 = 10**18
ALL_STRENGTH_FACES = {
    99596: ((-414000000000, -401000000000), (28160000000000, 28520000000000)),
    4194321: ((-406000000000, -400800000000), (28245000000000, 28360000000000)),
}


def checked_sources(directory):
    blobs = {}
    for name, expected in SOURCE_HASHES.items():
        data = (directory / name).read_bytes()
        if sha256(data).hexdigest() != expected:
            raise ValueError(f"SHA-256 mismatch for {name}")
        blobs[name] = data
    return blobs


def rounded_word(value, bits, saddle):
    scale = 2**bits
    word = saddle["integer"]((value * scale + arb(1)/2).floor())
    assert 2*word-1 < 2*scale*value < 2*word+1
    return word


def word_cell(word, bits):
    center = arb(word)/2**bits
    return center, center + arb(0, arb(1)/2**(bits+1))


def seam_count(phase, saddle):
    m = 109
    seam = phase.two_pi * m**2
    ticks, sign = saddle["ticks"], saddle["sign"]
    a, b = phase.gram_guard(99594)
    c, d = phase.gram_guard(99595)
    lo, hi = ticks(seam, GUARD)
    left, right = arb(lo-1)/GUARD, arb(hi+1)/GUARD
    assert a < b < left < seam < right < c < d
    assert phase.speed(a.union(d)) > 0
    assert phase.two_pi*(m-1)**2 < a < d < phase.two_pi*(m+1)**2

    theta = phase.theta(seam)
    angle = theta-seam*arb(m).log()
    phase_shift = angle + (m*m + arb(1)/8)*phase.pi
    main_jump = 2*angle.cos()/arb(m).sqrt()
    correction_jump = 2*(-1)**(m-1)*(phase.pi/8).cos()/arb(m).sqrt()
    result = {
        "n": 99596, "truncation_m": m,
        "gram_guards_ticks_2^-64": [
            [saddle["integer"](endpoint*GUARD) for endpoint in pair]
            for pair in ((a, b), (c, d))
        ],
        "cutoff_guards_ticks_2^-64": [lo-1, hi+1],
        "cutoff_e12": ticks(seam, E12),
        "theta_at_cutoff_e12": ticks(theta, E12),
        "theta_minus_cutoff_stirling_lead_e18": ticks(phase_shift, E18),
    }
    for mode in MODES:
        models = [saddle["Model"](phase, cutoff, mode == "corrected")
                  for cutoff in (m-1, m)]
        # Cover the exact seam with overlapping continuations, then move
        # every certified root strictly inside its own physical half.
        halves = [
            saddle["count_roots"](models[0], (a, right), (b, left)),
            saddle["count_roots"](models[1], (left, d), (right, c)),
        ]
        values = [model.evaluate(seam, seam, arb(0), None) for model in models]
        jump = main_jump + correction_jump if mode == "corrected" else main_jump
        assert jump.overlaps(values[1]-values[0]) and sign(jump) == -1
        assert [sign(value) for value in values] == [-1, -1]
        assert all(sign(model.value(point)) == -1
                   for model in models for point in (left, right))
        counts = {key: sum(half["signed_counts"][key] for half in halves)
                  for key in ("up", "down")}
        assert counts == {"up": 0, "down": 1}
        word, = [half["word"] for half in halves if half["word"] is not None]
        result[mode] = {
            "signed_counts": counts, "word": word, "left": halves[0], "right": halves[1],
            "one_sided_values_e18": [ticks(value, E18) for value in values],
            "one_sided_signs": [sign(value) for value in values],
            "right_minus_left_jump_e18": ticks(jump, E18),
        }
    return result


def certified_truth(phase, saddle, smooth, blobs):
    guard = [1252427438599, 1252427438600]
    assert f"| 99596 | {guard} | (99595, 99596)" in blobs[DENSITY].decode()
    assert "(0.09075013891336,0.09075013891338)" in blobs[SEPARATION].decode()
    low_height = smooth[99596] + arb("0.09075013891336").union(arb("0.09075013891338"))
    assert arb(guard[0])/2**24 < low_height < arb(guard[1])/2**24
    row, = [row for row in json.loads(blobs[REVEAL])["rows"] if row["n"] == 4194321]
    zero = row["zero"]
    assert zero["hardy_Z_signs"] == [-1, 1] and zero["strip_counts"] == [4194320, 4194321]
    high_height = saddle["hull"](zero["height_ticks_2^-100"], 2**100)
    assert rounded_word(high_height, 40, saddle) == zero["word"]
    assert row["predictions"]["g"]["word"] == rounded_word(smooth[4194321], 40, saddle)
    assert row["predictions"]["g"]["gauge"] == row["predictions"]["g"]["joint"] == 0
    assert [row["actual"][key] for key in ("gauge", "F1", "joint")] == [1, 3, 1]
    for n, height in zip(INDICES, (low_height, high_height), strict=True):
        left, right = phase.gram_guard(n-2)[1], phase.gram_guard(n-1)[0]
        assert left < height < right
    return {99596: low_height, 4194321: high_height}


def height_comparison(saddle, estimate, true_height, smooth):
    ticks = saddle["ticks"]
    labels = {
        "actual": {"gauge": 1, "F1": 3, "joint": 1},
        # Published smooth input in both cases has a certified full-window gauge exclusion.
        "smooth": {"gauge": 0, "F1": 3 if estimate["n"] == 99596 else None, "joint": 0},
    }
    result = {}
    approximations = {"actual": true_height, "smooth": smooth}
    errors = {}
    for mode in MODES:
        row = estimate[mode]
        roots = row["left"]["root_brackets"] if "left" in row else row["root_brackets"]
        root, = roots
        approximations[mode] = saddle["hull"](root["bracket_ticks_2^-64"], GUARD)
        assert rounded_word(approximations[mode], 40, saddle) == row["word"]
    actual_word = rounded_word(true_height, 40, saddle)
    for mode, height in approximations.items():
        word = rounded_word(height, 40, saddle)
        coarse_word = rounded_word(height, 7, saddle)
        _, cell = word_cell(word, 40)
        assert 2*coarse_word-1 < 256*cell < 2*coarse_word+1
        errors[mode] = height-true_height
        record = {
            "height_e12": ticks(height, E12), "word_40": word, "word_7": coarse_word,
            "cell_7_numerators_over_256": [2*coarse_word-1, 2*coarse_word+1],
        }
        if mode != "actual":
            record["height_minus_actual_e12"] = ticks(errors[mode], E12)
            record["word_40_minus_actual_word_40"] = word-actual_word
        if mode in labels:
            record["published_t1_labels"] = labels[mode]
        result[mode] = record
    assert abs(errors["corrected"]) < abs(errors["main_sum"]) < abs(errors["smooth"])
    expected = {
        99596: [9555263, 9555251, 9555263, 9555265],
        4194321: [286292289, 286292269, 286292289, 286292289],
    }
    assert [row["word_7"] for row in result.values()] == expected[estimate["n"]]
    return result


def table_for(readout, cell):
    return readout.raw["threshold_table"](readout.gauge, readout.reference, readout.spectra(cell))[0]


def interval_labels(readout, word, bits):
    center, cell = word_cell(word, bits)
    table = table_for(readout, cell)
    gauge, gauge_evidence = readout.gauge_label(table)
    index, magnetic_evidence = readout.magnetic_label(center, cell)
    assert gauge in (0, 1) and index is not None
    return table, {
        "gauge": gauge, "F1": index, "joint": int(gauge == 1 and index == 3),
        "gauge_evidence": gauge_evidence, "magnetic_evidence": magnetic_evidence,
    }


def extra_magnetic_lines(readout, saddle, word):
    center, cell = word_cell(word, 40)
    lines = {}
    with ctx.workprec(128):
        for power in (2, 3):
            angles = [power*slope*center for slope in readout.slopes]
            point = readout.magnetic_module["certify"](readout.magnetic_data, angles)
            assert point["status"] == "invertible"
            movement = 18*power*max(abs(slope*(cell-center)).upper() for slope in readout.slopes)
            gap = arb(point["schur_ticks"])/E12-movement
            assert gap > 0 and point["negative"]-518 == point["I"] == 518-point["positive"]
            wilson_gap = 1/(10+100*(20+400/gap))
            lines[power] = {
                "index": point["I"], "center_schur_inertia": [point["negative"], point["positive"]],
                "cell_schur_gap_lower_e12": saddle["ticks"](gap, E12)[0],
                "cell_wilson_gap_lower_e12": saddle["ticks"](wilson_gap, E12)[0],
            }
    return lines


def replay(directory):
    ctx.prec, ctx.threads = 160, 1
    blobs = checked_sources(directory)
    saddle = run_path(str(directory / SADDLE))
    phase = saddle["Phase"]()
    estimates = {99596: seam_count(phase, saddle), 4194321: saddle["estimate"](phase, 4194321)}
    high = estimates[4194321]
    assert high["cutoffs_at_guard_ticks"] == [596]*4
    assert all(high[mode]["signed_counts"] == {"up": 1, "down": 0} for mode in MODES)
    assert [high[mode]["word"] for mode in MODES] == [2459232038261879530, 2459232035014699431]

    forecast = run_path(str(directory / READOUT))
    smooth = {n: forecast["midpoint"](n, phase.pi, phase.log_pi) for n in INDICES}
    truth = certified_truth(phase, saddle, smooth, blobs)
    assert "9555263 | 9555251" in blobs[SEVEN_BITS].decode()
    assert r"| 99596 | 平滑 $g_n$ | 0（5428812510） | $(3,0,3)$" in blobs[SECANT].decode()
    assert r"\((9,3,0,9,3)\)" in blobs[ACTUAL_HIGH].decode()
    comparisons = {n: height_comparison(saddle, estimates[n], truth[n], smooth[n]) for n in INDICES}

    # The public wrapper checks the combined SHA-256 of its 44 source files.
    readout = saddle["raw_readout"](directory)
    continuation = run_path(str(directory / CONTINUATION))
    proof = run_path(str(directory / GAUGE_PROOF))["GaugeProof"](readout, continuation)
    actual_lines = {99596: [3, 0, 2], 4194321: [3, 0, 3]}
    expected_labels = {99596: [(1, 3, 1), (1, 2, 0)], 4194321: [(1, 3, 1), (1, 3, 1)]}
    for n, comparison in comparisons.items():
        comparison["actual"]["published_magnetic_lines"] = actual_lines[n]
        for mode, expected in zip(MODES, expected_labels[n], strict=True):
            row = comparison[mode]
            word = row["word_40"]
            table, labels = interval_labels(readout, word, 40)
            assert tuple(labels[key] for key in ("gauge", "F1", "joint")) == expected
            row["t1_interval_labels"] = labels
            if mode == "corrected":
                _, inward = proof.inward(ALL_STRENGTH_FACES[n], proof.image_for(table), arb(0).union(1))
                assert inward["image"]["minimum_inverse_alpha_lower_e12"] > 0
                lines = extra_magnetic_lines(readout, saddle, word)
                assert [labels["F1"], lines[2]["index"], lines[3]["index"]] == actual_lines[n]
                row["all_strengths_existence"] = inward
                row["extra_magnetic_lines"] = lines

    low_word = comparisons[99596]["main_sum"]["word_7"]
    witness_word = ((2*low_word - 1)*2**32) + 2**28
    _, witness = interval_labels(readout, witness_word, 40)
    _, witness_cell = word_cell(witness_word, 40)
    assert rounded_word(witness_cell, 7, saddle) == low_word
    assert [witness[key] for key in ("gauge", "F1", "joint")] == [1, 3, 1]
    high_word = comparisons[4194321]["actual"]["word_7"]
    return {
        "experiment": FORMAT, "public_commit": COMMIT, "public_archive_sha256": ARCHIVE_SHA256,
        "source_sha256": SOURCE_HASHES, "readout_bundle_sha256": saddle["BUNDLE_HASH"],
        "estimates": estimates, "comparisons": comparisons,
        "seven_bit_closed_cells": {
            99596: {"published_source": SEVEN_BITS, "9555263": {"gauge": 1, "F1": 3, "joint": 1},
                    "9555251": {"gauge": 0, "joint": 0},
                    str(low_word): {"joint_uniform": False,
                                    "positive_witness_word_40": witness_word,
                                    "positive_witness_labels": witness,
                                    "negative_witness_word_40": comparisons[99596]["main_sum"]["word_40"]}},
            4194321: {high_word: {"joint_on_actual_corrected_and_main_sum_cells": 1,
                                 "joint_uniform": None}},
        },
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=Path(__file__).resolve().parent)
    arguments = parser.parse_args()
    result = replay(arguments.source_dir.resolve())
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
