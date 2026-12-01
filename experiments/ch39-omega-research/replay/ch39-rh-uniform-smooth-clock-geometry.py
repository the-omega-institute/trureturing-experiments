#!/usr/bin/env python3
"""Replay derivative enclosures and the same-index cyclic Serre holdout."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
INVERSION = "ch39-cyclic-theta-readout-phase-inversion.py"
GEOMETRY = "ch39-cyclic-serre-reconstructible-zero-geometry.py"
HOLDOUT = "ch39-cyclic-serre-zero-holdout-score.py"
HASHES = {
    INVERSION: "9c5fab9cfe2419ec8840c3ab9c06b6bf3e65796c0f0fe97b24bfbd8622cd5690",
    GEOMETRY: "5fc723d506407aafb70f40419cf26b596efce38906cb00d13753519a366bbc5f",
    HOLDOUT: "67c0f09706c2cc2429c2590f5d271a10fceaf06a85191d0f2b3e775d732b7f6d",
}
TEXT_HASHES = {
    "ch39-cyclic-theta-readout-phase-inversion.md":
        "9b6b48d1bc88208b86218c32576563fe819b4d2b4413b9bf73fa003330b8e8fc",
    "ch39-cyclic-serre-reconstructible-zero-geometry.md":
        "6589da67974adbe243e3b6d60f9ac8ea8e1b517c9ca1f311d6f0e2c4d372fafc",
    "ch39-cyclic-serre-zero-holdout-design.md":
        "bf2ec75fa843bf1b92a9f457ec54c2c594ce29adb9812d741755a427a38b5c14",
    "ch39-cyclic-serre-zero-holdout-score.md":
        "04735dd74fcf552d6e4ba25f35edee57f8c3e8236ce12eebc75f6fa76fb08204",
    "ch39-rh-capped-prime-grid.md":
        "9450186fad93d5ce96ba16431841d8a9abe5060d27ca60717ed571d115cfdd95",
    "ch39-actual-smooth-gauge-disagreement-rate.md":
        "4b280b4ebb315aaf0d0ce5a324b436adb1dd74ccc941aded0a294f39faa5ebe4",
    "ch39-joint-phase-disagreement-rate.md":
        "ecfd2f96b5bae847736a4aad1a119ab2c933cccfac30f5f256d9b5deae16a2c5",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
}
ROWS_SHA256 = "b32f3a138b314f2112a83392171998146fb0a98d3a8ab69a6db341d52e115cd0"


def certify_derivatives(inversion, readout, scale, threshold):
    q, interval = inversion["q"], inversion["interval"]
    pending = [(Fraction(k, 128), Fraction(k + 1, 128), 0) for k in range(64)]
    upper_endpoints = []
    while pending:
        left, right, depth = pending.pop()
        center = (left + right) / 2
        slope = readout.slope(q(center)) + interval(left - center, right - center) * (
            readout.second(interval(left, right))
        )
        if abs(slope) < q(Fraction(47, 10)):
            upper_endpoints.append(abs(slope).upper())
        else:
            assert depth < 8, (left, right, slope)
            pending.extend(((left, center, depth + 1), (center, right, depth + 1)))
    print("global D' upper bound, closed cells:",
          max(upper_endpoints).str(12, more=True), len(upper_endpoints))

    left, right = Fraction("0.02867090705589"), Fraction("0.02867090705591")
    assert scale * readout.value(q(left)) < threshold < scale * readout.value(q(right))
    crossing = interval(left, right)
    inversion["between"](scale * readout.slope(crossing), "0.00019891289935", "0.00019891289937")
    local = interval(Fraction("0.02866"), Fraction("0.02869"))
    inversion["between"](scale * readout.slope(local), "0.000196", "0.000202")
    print("raw threshold folded phase:", crossing.str(18, more=True))
    print("raw derivative at crossing:", (scale * readout.slope(crossing)).str(16, more=True))
    print("raw derivative on [0.02866,0.02869]: (0.000196,0.000202)")

    edge = interval(0, inversion["EDGE"])
    value, slope, second = readout.factors(edge, 2)
    # For nontrivial Fourier factors integrate f'' to enclose f/t**2 and f'/t.
    scaled = ((value[0], edge * slope[0]), *((entry / 2, entry) for entry in second[1:]))
    near_zero = inversion["differentiated_product"](scaled).real
    assert 6000 < near_zero < 10400, near_zero
    print("D'(t)/t**5 on (0,1/64]: (6000,10400)")
    return crossing


def folded_phase(holdout, row, velocity):
    height = holdout["height"]
    tick = row["height_lower_tick"]
    phase = height(tick).union(height(tick + 1)) * velocity - row["winding"]
    assert 0 < phase < 1
    half = arb(1) / 2
    return half - abs(phase - half)


def squared_distance(tau):
    # min(x, x - y) = x - max(0, y).
    y = 2 * tau - arb(4) / 5
    return 2 * tau**2 - (y + abs(y)) / 2


def replay_holdout(holdout, geometry, velocity, crossing):
    base, hardy, serre = holdout["source_modules"]()
    x, y, steps, _ = base["marked_geometry"](serre)
    geometry["check_lattice"](steps, base["form_matrix"](base["F"]).tolist())
    evaluate = holdout["theta_evaluator"](base, x, y, steps, arb.pi())
    determinant, sign = base["complex_determinant"], serre["permutation_sign"]
    score_scale = holdout["SCORE_SCALE"]
    rows = sha256()
    cross = Counter()
    flips = []
    height_gaps, phase_gaps, raw_gaps, distance_gaps = [], [], [], []
    for n, actual, smooth in zip(
        range(holdout["FIRST"], holdout["LAST"] + 1),
        holdout["actual_guards"](hardy), holdout["smooth_guards"](arb.pi()), strict=True,
    ):
        a = holdout["score"](actual, velocity, evaluate, determinant, sign)
        s = holdout["score"](smooth, velocity, evaluate, determinant, sign)
        rows.update((holdout["encode"]({"n": n, "actual": a, "smooth": s}) + "\n").encode("ascii"))
        a_phase, s_phase = (folded_phase(holdout, row, velocity) for row in (a, s))
        a_label, s_label = (holdout["threshold_status"](row["D"]) for row in (a, s))
        assert a["D"][0] > 0 and s["D"][0] > 0
        for label, phase in ((a_label, a_phase), (s_label, s_phase)):
            assert label == ("lt" if phase < crossing else "gt" if phase > crossing else None), n
        cross[a_label, s_label] += 1
        if a_label != s_label:
            assert min(a_phase.upper(), s_phase.upper()) < crossing
            assert max(a_phase.lower(), s_phase.lower()) > crossing
            flips.append(n)
        height = holdout["height"]
        height_gaps.append(abs(
            height(actual).union(height(actual + 1)) -
            height(smooth).union(height(smooth + 1))
        ))
        phase_gaps.append(abs(a_phase - s_phase))
        raw_a, raw_s = ((arb(row["D"][0]) / score_scale).union(arb(row["D"][1]) / score_scale)
                        for row in (a, s))
        raw_gaps.append(abs(raw_a - raw_s))
        distance_gaps.append(abs(squared_distance(a_phase) - squared_distance(s_phase)))
    assert rows.hexdigest() == ROWS_SHA256, rows.hexdigest()
    assert cross == {("lt", "lt"): 10, ("lt", "gt"): 4, ("gt", "lt"): 4, ("gt", "gt"): 238}
    assert flips == [4, 14, 47, 79, 96, 105, 151, 241]
    print("holdout rows SHA-256:", rows.hexdigest())
    print("holdout cross table (lt-lt, lt-gt, gt-lt, gt-gt):", 10, 4, 4, 238)
    print("certified phase crossings:", *flips)
    for name, gaps in (("height", height_gaps), ("folded phase", phase_gaps),
                       ("raw D", raw_gaps), ("d^2", distance_gaps)):
        # The maximum lies between the maxima of the two endpoint lists.
        bound = max(gap.lower() for gap in gaps).union(max(gap.upper() for gap in gaps))
        print(f"holdout maximum |delta {name}|:", bound.str(13, more=True))


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    ctx.threads, ctx.prec = 1, 256
    for name, expected in HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    inversion, geometry, holdout = (run_path(str(HERE / name)) for name in HASHES)
    check_hashes = inversion["check_hashes"]
    check_hashes(TEXT_HASHES)
    check_hashes(inversion["SOURCE_HASHES"])
    source = run_path(str(HERE / (inversion["EXCEPTION"] + ".py")))
    check_hashes(source["SOURCE_HASHES"])
    witness = run_path(str(HERE / (source["WITNESS"] + ".py")))
    check_hashes(witness["SOURCE_HASHES"])
    serre = run_path(str(HERE / witness["SERRE"]))
    x, y, steps, _ = witness["marked_geometry"](serre)
    omega = [[acb(x[i, j], y[i, j]) for j in range(2)] for i in range(2)]
    assert all(abs(entry) < 2 for row in omega for entry in row)
    tail = inversion["derivative_tail"](source["CUTOFF"])
    readout = inversion["Readout"](source, omega, steps, tail)
    inversion["certify_monotonicity"](readout)
    inversion["certify_small_readouts"](readout)
    scales = readout.raw_minimum(arb(1) / 2, witness["complex_determinant"], serre["permutation_sign"])
    for amplitude in scales:
        inversion["between"](amplitude, "1.27864806111323477", "1.27864806111323479")
        assert amplitude.overlaps(scales[0])
    threshold = arb(1) / 2**20
    assert holdout["SCORE_SCALE"] * threshold == holdout["THRESHOLD"]
    crossing = certify_derivatives(inversion, readout, scales[0], threshold)
    velocity = ((1 - arb(724) / 1734).acos() - (1 - arb(244) / 1734).acos()) / (2 * arb.pi())
    inversion["between"](velocity, "0.06558902408992392", "0.06558902408992393")
    print("phase velocity in turns per height:", velocity.str(18, more=True))
    raw_lipschitz = scales[0] * arb(47) / 10
    assert raw_lipschitz < arb("6.01")
    phase_coefficient = arb.pi() * velocity / 2
    print("RH leading upper-bound coefficients for phase, D, raw D, d^2, mismatch:",
          *(value.str(14, more=True) for value in (
              phase_coefficient, phase_coefficient * arb(47) / 10,
              phase_coefficient * raw_lipschitz, phase_coefficient * arb(8) / 5,
              4 * phase_coefficient
          )))
    replay_holdout(holdout, geometry, velocity, crossing)


if __name__ == "__main__":
    main()
