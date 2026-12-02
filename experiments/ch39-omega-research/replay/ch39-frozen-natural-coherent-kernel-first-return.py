#!/usr/bin/env python3
"""Replay both fixed-kernel first returns in the original closed Wilson windows."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
CASES = (
    (9246927185, 8533062591, 27092488, 28000000, ("6.812e-9", "6.816e-9"), "26.6508"),
    (17407131733, 11261467729, 49436372, 49436372, ("2.210e-9", "2.222e-9"), "26.62457383"),
)
ARCS = "ch39-frozen-two-prime-ckm-phase-arcs"
WORDS = "ch39-first-gauge-angle-mass-return.py"
ARC_DIGEST = "0188516e93e6ae0a282fa21fd118a9d8c8a553ac653e7bf7f83f460ae475a628"
WORD_DIGEST = "a0bc059adb600d1e154369687333b26cd455ace25522b4cea50eb505ff042c8b"
HEIGHT_BITS = 90
NAMES = ("theta12", "theta23", "theta13", "delta", "rho")


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def integer(ball):
    value = ball.unique_fmpz()
    require(value is not None, f"expected one integer: {ball}")
    return int(value)


def grid_bounds(lower, upper, scale):
    return (integer((lower * scale).lower().floor()),
            integer((upper * scale).upper().ceil()))


def classify(value, band):
    lo, hi = band
    if value < lo or hi < value:
        return "outside"
    if lo <= value and value <= hi:
        return "inside"
    return "unresolved"


def read_zero(n, height, k, sign, model, cap, angles, boxes, speed, role):
    turn = k - speed * height
    eta = acb(0, -model["frequency"] * height).exp()
    if (1 + eta.real).contains(0):
        # This phase is far from the certified first-quadrant outer arc.
        require(eta.real < 0, "phase chart pole")
        return {"ordinal": n, "k": k, "d_sign": sign, "role": role,
                "state": "excluded", "reason": "outside_certified_phase_arc"}
    t = eta.imag / (1 + eta.real)
    values, j = model["flavor"].point_angles(t)
    verdicts = {key: classify(value, box) for key, value, box in zip(NAMES, values, boxes, strict=True)}
    verdicts["signed_d"] = classify(turn, angles[sign])
    verdicts["height"] = (
        "inside" if n <= cap and height > 0 else "outside" if n > cap else "unresolved"
    )
    state = ("excluded" if "outside" in verdicts.values() else
             "hit" if all(value == "inside" for value in verdicts.values()) else "unresolved")
    return {
        "ordinal": n, "k": k, "d_sign": sign, "role": role, "state": state,
        "height_ticks_2pow90": grid_bounds(height, height, 2**HEIGHT_BITS),
        "signed_d_ticks_1e24": grid_bounds(turn, turn, 10**24),
        "phase_chart_t_ticks_1e24": grid_bounds(t, t, 10**24),
        "readout_ticks_1e24": {key: grid_bounds(value, value, 10**24)
                                for key, value in zip((*NAMES, "J"), (*values, j), strict=True)},
        "decisions": verdicts,
    }


def certify_box(k, sign, ends, model, cap, angles, boxes, speed, words, known):
    lo, hi = (arb((end, -HEIGHT_BITS)) for end in ends)
    for precision, depth in ((96, 0), (128, 3)):
        with ctx.workprec(precision):
            if words["nonzero_cover"](lo, hi, depth):
                return "zeta_nonzero", [], None
    count = words["count_at"]
    try:
        nl, nh = count(lo), count(hi)
    except ArithmeticError:
        return "unresolved_count", [], None
    require(nl <= nh, "nondecreasing full-strip counts")
    if nl == nh:
        return "equal_full_strip_counts", [], [nl, nh]

    actual = []
    for n in range(nl + 1, nh + 1):
        role = known[n][1] if n in known else "independent_candidate"
        if n in known:
            height = known[n][0]
            require(height.overlaps(lo.union(hi)), "known height agrees with count")
        else:
            try:
                zero = acb.zeta_zero(n)
                height = zero.imag if zero.real == arb("0.5") and lo < zero.imag < hi else None
            except (ValueError, ArithmeticError):
                height = None
        if height is None:
            actual.append({"ordinal": n, "k": k, "d_sign": sign,
                           "state": "unresolved", "role": role, "reason": "zero_height"})
        else:
            actual.append(read_zero(n, height, k, sign, model, cap, angles, boxes, speed, role))
    return "occupied", actual, [nl, nh]


def scan(first, last, model, cap, angles, boxes, speed, words, known):
    modulus = words["WORD"]
    frequency = model["frequency"] / (2 * arb.pi())
    rate = frequency / speed
    phase = tuple(1 - model["rational"](t).atan() / arb.pi() for t in model["outer"][::-1])
    lifted = integer((rate * modulus + arb("0.5")).floor())
    word = lifted % modulus
    drift = (last * abs(rate * modulus - lifted)).upper()
    results, actual, unresolved = [], [], []
    for sign, (dl, dh) in angles.items():
        start = max(first, int(sign > 0))
        if start > last:
            continue
        left, right = grid_bounds(phase[0] + rate * dl - drift / modulus,
                                  phase[1] + rate * dh + drift / modulus, modulus)
        require(0 < left <= right < modulus, "residue interval lies in one turn")
        residue = start * word % modulus
        counts = Counter()
        digest = sha256()
        for k in range(start, last + 1):
            if left <= residue <= right:
                h_lo, h_hi = (k - dh) / speed, (k - dl) / speed
                lift = ((h_lo.union(h_hi) * frequency - phase[0].union(phase[1])) + arb("0.5")).floor()
                require(lift.unique_fmpz() is not None, f"unique phase lift: {(k, sign)}")
                phase_lo, phase_hi = (lift + phase[0]) / frequency, (lift + phase[1]) / frequency
                hlo, hhi = grid_bounds(h_lo, h_hi, 2**HEIGHT_BITS)
                plo, phi = grid_bounds(phase_lo, phase_hi, 2**HEIGHT_BITS)
                lower, upper = max(hlo, plo), min(hhi, phi)
                ends = [lower - 1, upper + 1]
                if lower > upper:
                    state, zeros, counts_at_ends = "empty_continuous_intersection", [], None
                else:
                    require(ends[0] > 0, "strictly positive candidate box")
                    state, zeros, counts_at_ends = certify_box(
                        k, sign, ends, model, cap, angles, boxes, speed, words, known)
                counts[state] += 1
                digest.update(f"{k},{sign},{ends[0]},{ends[1]},{state}\n".encode())
                if state == "unresolved_count" or any(z["state"] == "unresolved" for z in zeros):
                    unresolved.append({"k": k, "d_sign": sign, "height_ticks_2pow90": ends,
                                       "state": state, "endpoint_counts": counts_at_ends, "zeros": zeros})
                if zeros:
                    actual.append({"height_ticks_2pow90": ends, "endpoint_counts": counts_at_ends,
                                   "multiplicity": counts_at_ends[1] - counts_at_ends[0], "zeros": zeros})
            residue = (residue + word) % modulus
        prefix = words["prefix_count"]
        total = prefix(last + 1, word, left, right) - prefix(start, word, left, right)
        require(total == sum(counts.values()), f"word count agreement: {(first, last, sign)}")
        results.append({"d_sign": sign, "k_inclusive": [start, last], "word": word,
                        "residue_inclusive": [left, right], "eligible": last - start + 1,
                        "word_candidates": total, "word_excluded": last - start + 1 - total,
                        "classifications": dict(counts), "candidate_digest_sha256": digest.hexdigest()})
    return {"k_inclusive": [first, last], "branches": results,
            "occupied_boxes": actual, "unresolved": unresolved}


def run_case(case, arc, prior, arc_source, original, pdg, words, selected):
    cap, earlier, last, nominal_last, window, scale = case
    records = {row["ordinal"]: row for row in prior["ordinals"]}
    brackets = {}
    zero_certificates = {}
    for n, role in ((cap, "calibration"), (earlier, "earlier_published_gauge_flow")):
        zero = records[n]["zero"]
        height, endpoints = arc_source["refine_height"](n, zero, words["hardy_sign"])
        brackets[n] = height, role
        zero_certificates[n] = {"refined_height_dyadic": endpoints, "outer": zero["outer"],
                                "outer_denominator": zero["outer_denominator"],
                                "full_strip_counts": zero["counts"],
                                "hardy_signs": zero["hardy_signs"]}
    p, q = arc["pair"]
    candidate = next(row for row in records[cap]["component_survivors"] if (row["p"], row["q"]) == (p, q))
    a, b, k00, k01, k11, frequency, _, _ = arc_source["reconstruct"](
        p, q, brackets[cap][0], candidate, original["eliminated_angles"], pdg)
    rational = arc_source["rational"]
    model = {"frequency": frequency, "rational": rational, "outer": arc["outer_arc_rational_t"],
             "flavor": arc_source["Flavor"](a, b, k00, k01, k11, prior["angles_closed"])}
    boxes = [tuple(map(rational, band)) for band in (*prior["angles_closed"], arc_source["RHO"])]
    low, high = map(rational, window)
    angles = {-1: (-high, -low), 1: (low, high)}
    speed = words["geometry"]()[1]
    require(0 < low < high < arb("0.5"), "closed angle window below half a turn")
    require(0 < speed and high / speed > 0 and -low / speed < 0, "k=0 sign coverage")
    require(integer((speed * brackets[cap][0] + arb("0.5")).floor()) == last,
            "ceiling winding is the calibration lift")
    require((last + 1 - high) / speed > brackets[cap][0], "all greater windings lie above the cap")

    controls = []
    for n, (height, role) in brackets.items():
        k = integer((speed * height + arb("0.5")).floor())
        control = read_zero(n, height, k, -1 if n == cap else 1, model, cap, angles, boxes, speed, role)
        require(control["decisions"]["signed_d"] == "inside", "both published gauge controls in window")
        require(control["state"] == ("hit" if n == cap else "excluded"), "published gauge control status")
        controls.append(control)

    segments = []
    for i in range(15):
        if selected is not None and selected != i + 1:
            continue
        lo_index = (nominal_last + 1) * i // 15
        hi_index = (nominal_last + 1) * (i + 1) // 15 - 1
        maximum = min(hi_index, last)
        require(lo_index <= maximum, "nonempty capped shard")
        row = scan(lo_index, maximum, model, cap, angles, boxes, speed, words, brackets)
        row.update({"shard": i + 1, "assigned_k_inclusive": [lo_index, hi_index],
                    "above_height_cap_k": hi_index - maximum})
        segments.append(row)
    if selected is None:
        require(segments[0]["k_inclusive"][0] == 0 and segments[-1]["k_inclusive"][1] == last
                and all(a["k_inclusive"][1] + 1 == b["k_inclusive"][0]
                        for a, b in zip(segments, segments[1:])), "exact effective winding partition")
    occupied = [z for row in segments for box in row["occupied_boxes"] for z in box["zeros"]]
    unresolved = [item for row in segments for item in row["unresolved"]]
    hits = sorted({z["ordinal"] for z in occupied if z["state"] == "hit"})
    if selected is None:
        require(cap in hits, "the enumeration recovers the calibration ordinal")
    return {
        "calibration_ordinal": cap, "pair": [p, q], "log_gauge_scale": scale,
        "abs_d_turns_closed": window, "relative_phase_turns": "-gamma * log(q/p) / (2*pi) mod 1",
        "fixed_kernel": arc["fixed_kernel"], "fixed_kernel_report_denominator": 10**17,
        "free_theta23_theta13": arc["free_theta23_theta13"],
        "outer_arc_rational_t": model["outer"], "zero_certificates": zero_certificates,
        "published_gauge_flow_controls": controls, "segments": segments,
        "distinct_occupied_ordinals": sorted({z["ordinal"] for z in occupied}),
        "joint_hit_ordinals": hits, "earlier_out_of_sample_hit_ordinals": [n for n in hits if n < cap],
        "earlier_out_of_sample_exclusion_certified": selected is None and not unresolved
        and not any(n < cap for n in hits),
        "unresolved": unresolved,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ordinal", type=int, choices=[case[0] for case in CASES])
    parser.add_argument("--shard", type=int, choices=range(1, 16))
    args = parser.parse_args()
    if args.shard is not None and args.ordinal is None:
        parser.error("--shard requires --ordinal")

    ctx.prec, ctx.threads = 192, 1
    arcs_path = ROOT / (ARCS + ".json")
    require(sha(arcs_path) == ARC_DIGEST and sha(ROOT / WORDS) == WORD_DIGEST, "pinned public inputs")
    arcs = json.loads(arcs_path.read_text())
    arc_source_path = ROOT / (ARCS + ".py")
    require(sha(arc_source_path) == arcs["source_sha256"], "pinned arc generator")
    arc_source = run_path(str(arc_source_path))
    prior = json.loads(arc_source["source"]("ch39-natural-coherent-two-prime-five-zeros.json").read_text())
    original = run_path(str(arc_source["source"]("ch39-natural-coherent-two-prime-five-zeros.py")))
    pdg = original["source"](*original["SOURCES"][1])["matrix"]
    words = run_path(str(ROOT / WORDS))
    rows = [run_case(case, arc, prior, arc_source, original, pdg, words, args.shard)
            for case, arc in zip(CASES, arcs["cases"], strict=True)
            if args.ordinal in (None, case[0])]
    print(json.dumps({"source_sha256": sha(Path(__file__)), "python_flint": flint.__version__,
                      "setup_precision_bits": ctx.prec, "height_bits": HEIGHT_BITS,
                      "angles_closed": prior["angles_closed"], "rho_closed": arcs["rho_box"],
                      "cases": rows}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
