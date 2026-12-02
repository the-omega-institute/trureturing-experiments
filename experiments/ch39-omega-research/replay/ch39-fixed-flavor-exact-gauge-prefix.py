#!/usr/bin/env python3
"""Replay a finite joint exclusion for the two registered fixed flavor kernels."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
ARCS = "ch39-frozen-two-prime-ckm-phase-arcs"
GAUGE = "ch39-fixed-angle-top-exact-gauge-density"
CLOCKS = "ch39-first-gauge-angle-mass-return.py"
PINS = {
    GAUGE + ".py": "41e4efd3fbcde6a973b2000cd29f83e614a323187b6ce0e5c3a9fd8174465761",
    GAUGE + ".json": "b1be6ba210ac06a779be036f6d72889afe0261ebb476f9a673584c8f8bb90f9b",
    ARCS + ".py": "974cdc966b93aa33a67bc531a6e9616f1bc0456f8e60eae36574be3dba78e9c5",
    ARCS + ".json": "0188516e93e6ae0a282fa21fd118a9d8c8a553ac653e7bf7f83f460ae475a628",
    CLOCKS: "a0bc059adb600d1e154369687333b26cd455ace25522b4cea50eb505ff042c8b",
}
T0, T1 = 10**8, 10**10
N0, N1 = 248008025, 32130158315
FIRST, LAST = 886121, 88612071
WORD, BITS = 2**64, 90
ANCHORS = (9246927185, 17407131733)
PAIRS = ((29, 443), (31, 389))
SHARDS = 15


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rational(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def load_json(name):
    return json.loads((ROOT / name).read_bytes())


def integer(value):
    n = value.unique_fmpz()
    require(n is not None, f"expected a unique integer in {value}")
    return int(n)


def ticks(lo, hi, denominator):
    return [integer((lo * denominator).lower().floor()),
            integer((hi * denominator).upper().ceil())]


def bounds(shard):
    length = LAST - FIRST + 1
    return (FIRST + (shard - 1) * length // SHARDS,
            FIRST + shard * length // SHARDS - 1)


def gauge_inputs():
    gauge = load_json(GAUGE + ".json")
    strip = gauge["ordinal_comparison"]
    rows = strip["census_signed_nanoturn_ticks"]
    scale = gauge["difference_and_angle_tick_denominator"]
    require(strip["height_cap"] == T0 and strip["prefix_count_with_multiplicity"] == N0
            and len(rows) == 17, "complete published lower-prefix table")
    abs_nanoturns = [
        row["absolute_nanoturns"] for row in reversed(gauge["angle_boxes_both_signs"])
    ]
    require(abs_nanoturns == [["6.824", "6.826"], ["2.235", "2.236"]],
            "registered exact-gauge subbands")
    for pair in abs_nanoturns:
        lo, hi = map(Fraction, pair)
        for angle in rows.values():
            a, b = (Fraction(x, scale) for x in angle)
            require(all(b < left or right < a for left, right in ((lo, hi), (-hi, -lo))),
                    "both signs excluded for every lower-prefix ordinal")
    return gauge, abs_nanoturns, rows


def certify_inputs():
    for name, digest in PINS.items():
        require(sha256((ROOT / name).read_bytes()).hexdigest() == digest, name)
    clocks = run_path(str(ROOT / CLOCKS))
    counts = [clocks["count_at"](arb(x)) for x in (T0, T1)]
    require(counts == [N0, N1], "full-strip endpoint counts with multiplicity")

    gauge, _, rows = gauge_inputs()
    public_gauge = run_path(str(ROOT / (GAUGE + ".py")))
    census_path = public_gauge["source_path"](
        public_gauge["CENSUS_REPLAY"], public_gauge["CENSUS_REPLAY_SHA"])
    census = run_path(str(census_path))
    public_gauge["source_path"](census["CENSUS"], census["INPUTS"][census["CENSUS"]])
    require(Fraction(census["RADIUS"]) > Fraction("6.826e-9"), "closed boxes within census radius")
    flow_source = run_path(str(public_gauge["source_path"](
        public_gauge["FLOW"], public_gauge["FLOW_SHA"])))
    fixed = flow_source["load"](flow_source["FIXED"])
    with ctx.workprec(160):
        recomputed = {str(n): ticks(d, d, 10**9 * gauge["difference_and_angle_tick_denominator"])
                      for n, d in census["candidate_boxes"](fixed)}
    require(rows == recomputed, "17 signed angle intervals replayed with counts and Hardy signs")

    arcs = run_path(str(ROOT / (ARCS + ".py")))
    prior = load_json(arcs["source"]("ch39-natural-coherent-two-prime-five-zeros.json").name)
    light = load_json(arcs["source"]("ch39-coherent-prime-ckm.json").name)
    original = run_path(str(arcs["source"]("ch39-natural-coherent-two-prime-five-zeros.py")))
    pdg = original["source"](*original["SOURCES"][1])["matrix"]
    recorded = load_json(ARCS + ".json")
    require(recorded["angle_box"] == light["box"][:4] == prior["angles_closed"]
            and recorded["rho_box"] == light["box"][4] == list(arcs["RHO"]),
            "all five original closed flavor boxes")
    for n, pair, expected in zip(ANCHORS, PAIRS, recorded["cases"], strict=True):
        replay = arcs["certify"](n, *pair, prior, light, original["eliminated_angles"],
                                 pdg, clocks["hardy_sign"])
        replay["fixed_kernel"] = {k: list(v) for k, v in replay["fixed_kernel"].items()}
        # The two implementations of the Hardy sign can give different inner dyadics.
        for key in ("ordinal", "pair", "fixed_kernel", "arc_count", "outer_arc_rational_t",
                    "cover_cells_by_quadrant", "free_theta23_theta13"):
            require(replay[key] == expected[key], f"{n}: replay {key}")
    return counts


def cover_box(clocks, lo, hi):
    for precision, depth in ((96, 0), (128, 3), (192, 8)):
        with ctx.workprec(precision):
            if clocks["nonzero_cover"](lo, hi, depth):
                return "zeta_nonzero", None
    try:
        counts = [clocks["count_at"](t) for t in (lo, hi)]
    except ArithmeticError as error:
        return "unresolved_count", str(error)
    require(counts[0] <= counts[1], "full-strip count is nondecreasing")
    return ("equal_full_strip_counts" if counts[0] == counts[1] else "occupied"), counts


def scan(task):
    anchor_index, shard = task
    ctx.prec, ctx.threads = 192, 1
    _, nanoturns, _ = gauge_inputs()
    clocks = run_path(str(ROOT / CLOCKS))
    _, speed, _ = clocks["geometry"]()
    p, q = PAIRS[anchor_index]
    phase_speed = (arb(q) / p).log() / (2 * arb.pi())
    rate = phase_speed / speed
    lifted = integer((rate * WORD + arb((1, -1))).floor())
    word = lifted % WORD
    first, last = bounds(shard)
    arc = load_json(ARCS + ".json")["cases"][anchor_index]
    require(arc["arc_count"] == 1 and arc["pair"] == [p, q], "single positive-character chart")
    phase_lo, phase_hi = (1 - rational(t).atan() / arb.pi()
                          for t in reversed(arc["outer_arc_rational_t"]))
    radius_lo, radius_hi = (rational(t) / 10**9 for t in nanoturns[anchor_index])
    require(0 < speed and 0 < radius_lo < radius_hi < arb((1, -1)), "clock geometry")
    require((FIRST - 1 + radius_hi) / speed < T0 < (FIRST - radius_hi) / speed
            and (LAST + radius_hi) / speed < T1 < (LAST + 1 - radius_hi) / speed,
            "each sign is fully covered and both neighboring windings are outside")
    drift = (last * abs(rate * WORD - lifted)).upper()
    windings = np.arange(first, last + 1, dtype=np.uint64)
    residues = windings * np.uint64(word)
    report = {"anchor_ordinal": ANCHORS[anchor_index], "shard": shard,
              "k_inclusive": [first, last], "word": word, "branches": []}
    for sign, d_lo, d_hi in ((-1, -radius_hi, -radius_lo), (1, radius_lo, radius_hi)):
        lo, hi = ticks(phase_lo + rate*d_lo - drift/WORD,
                       phase_hi + rate*d_hi + drift/WORD, WORD)
        require(0 < lo <= hi < WORD, "residue interval lies strictly within one turn")
        candidates = windings[(lo <= residues) & (residues <= hi)].tolist()
        prefix = clocks["prefix_count"]
        expected = prefix(last + 1, word, lo, hi) - prefix(first, word, lo, hi)
        require(len(candidates) == expected, "uint64 scan and exact floor-sum agree")
        states, open_boxes, digest = Counter(), [], sha256()
        for k in candidates:
            lift, residue = divmod(k * lifted, WORD)
            require(lo <= residue <= hi, "independently validated candidate residue")
            height_lo, height_hi = (k - d_hi) / speed, (k - d_lo) / speed
            require(lift < height_lo*phase_speed and height_hi*phase_speed < lift + 1,
                    "unique phase lift on the entire signed gauge box")
            lower, upper = ticks(height_lo, height_hi, 2**BITS)
            arc_lower, arc_upper = ticks((lift + phase_lo) / phase_speed,
                                         (lift + phase_hi) / phase_speed, 2**BITS)
            lower, upper = max(lower, arc_lower), min(upper, arc_upper)
            if lower > upper:
                state, detail = "empty_continuous_intersection", None
            else:
                lower, upper = lower - 1, upper + 1
                require(T0*2**BITS < lower < upper < T1*2**BITS, "height domain guard")
                state, detail = cover_box(clocks, arb((lower, -BITS)), arb((upper, -BITS)))
            states[state] += 1
            record = [k, lower, upper, state, detail]
            digest.update((json.dumps(record, separators=(",", ":")) + "\n").encode())
            if state in ("occupied", "unresolved_count"):
                open_boxes.append(record)
        report["branches"].append({
            "d_sign": sign, "residue_inclusive": [lo, hi], "word_candidates": expected,
            "word_excluded": last - first + 1 - expected, "classifications": dict(states),
            "open_boxes": open_boxes, "candidate_rows_sha256": digest.hexdigest(),
        })
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    ctx.prec, ctx.threads = 192, 1
    counts = certify_inputs()
    gauge, bands, rows = gauge_inputs()
    tasks = [(i, shard) for i in range(len(ANCHORS)) for shard in range(1, SHARDS + 1)]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        shards = list(pool.map(scan, tasks))
    for i in range(len(ANCHORS)):
        ranges = [item["k_inclusive"] for item in shards[i*SHARDS:(i+1)*SHARDS]]
        require(ranges[0][0] == FIRST and ranges[-1][1] == LAST
                and all(left[1] + 1 == right[0] for left, right in zip(ranges, ranges[1:])),
                "adjacent inclusive shards exhaust the domain")
    summary = []
    for n, pair, band in zip(ANCHORS, PAIRS, bands, strict=True):
        signed = []
        for sign in (-1, 1):
            branches = [b for s in shards if s["anchor_ordinal"] == n
                        for b in s["branches"] if b["d_sign"] == sign]
            classifications = sum((Counter(b["classifications"]) for b in branches), Counter())
            signed.append({"d_sign": sign, "word_candidates": sum(b["word_candidates"] for b in branches),
                           "word_excluded": sum(b["word_excluded"] for b in branches),
                           "classifications": dict(classifications),
                           "open_boxes": [box for b in branches for box in b["open_boxes"]]})
        summary.append({"anchor_ordinal": n, "prime_pair": pair,
                        "absolute_d_nanoturns": band, "signed_branches": signed})
    complete = all(not b["open_boxes"] for s in summary for b in s["signed_branches"])
    print(json.dumps({
        "scope": "same-ordinal necessary angle and five-observable phase conditions",
        "frozen_rh": "D5.S3.Zeros.GRH.riemannHypothesis",
        "input_sha256": PINS,
        "height_open_closed": [0, T1], "upper_replay_height_open_closed": [T0, T1],
        "full_strip_endpoint_counts": counts, "lower_prefix_census": rows,
        "height_tick_denominator": 2**BITS, "first_clock_closed": gauge["first_clock_intervals"],
        "top_input_closed": gauge["top_input_interval"],
        "matching_scale_gev": gauge["physical_window_gev"],
        "k_inclusive": [FIRST, LAST], "kernels": summary, "shards": shards,
        "certified_joint_exclusion": complete, "joint_hit_ordinals": [] if complete else None,
    }, indent=2, sort_keys=True))
    return 0 if complete else 1


if __name__ == "__main__":
    raise SystemExit(main())
