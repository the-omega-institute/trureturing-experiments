#!/usr/bin/env python3
"""Replay the R163 ordered two-shot bound and the 277-shot stopping witness."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate, product
from math import comb, lcm
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
BASE = "flat-product-phase-r159-all-layer.py"
BASE_SHA256 = "0939df51216ab011532e99bfe29a0c82976b4d075b186d9987f17d58e7c2be9c"
HORIZON = 279
VOTE_GRID = 2**40
CAPS = (14, 14, 14, 14, 5, 14)
ROOT = (0,) * 6
SETTINGS = ((4, 0), (2, 3), (1, 2), (0, 0), (0, 1), (3, 4))
AXIS_SETTINGS = ((4, 0), (4, 0), (2, 3), (1, 2), (0, 1), (3, 4))
ALICE_EDGES = ((1, 2), (0, 3), (1, 3), (0, 2), (2, 3), (0, 1))
RECTANGLE_AXES = {
    (setting, edge, tuple(i + 1 for i in edge)): axis
    for axis, (setting, edge) in enumerate(zip(AXIS_SETTINGS, ALICE_EDGES))
}

DUAL_GRID = 10**24
LAMBDA = 1000277597890299260776903
MU = 277584909574893228200
OUTPUT_GRID = 10**22
TARGET_PPM = "49.25369800"
PROBES = (
    ("49.25369789", 499999999990333895460, 499999999995226171362, 4892275902),
    ("49.25369794", 499999999994646786908, 499999999999530806271, 4884019362),
    (TARGET_PPM, 499999999999822256646, 500000000004696368161, 4874111515),
    ("49.25369805", 500000000004135152738, 500000000009001008189, 4865855451),
)


def load_base():
    # Load the pinned checker as a library. Its CLI only runs when invoked directly.
    path = HERE / BASE
    data = path.read_bytes()
    if sha256(data).hexdigest() != BASE_SHA256:
        raise SystemExit(f"SHA-256 mismatch for {path}")
    module = {"__file__": str(path), "__name__": "<authenticated-all-layer>"}
    exec(compile(data, str(path), "exec"), module)
    return module


def authenticate_base(base):
    base["checked"](base["SOURCE"], base["SOURCE_SHA"])
    anchor_interval = base["check_anchor"](base["CAPTURE"])
    born_counts, nominal_278, nominal_279 = base["check_supports"](HERE)
    assert (base["H"], base["GRID"]) == (HORIZON, VOTE_GRID)
    assert anchor_interval[-1] == Fraction(109950908149, 2**41)
    assert nominal_279 == Fraction(4958642471569, 10**14)
    assert (LAMBDA, MU) == base["PROBES"][1][1]
    return anchor_interval, born_counts, nominal_278, nominal_279


def enclosure(value):
    scaled = value * OUTPUT_GRID
    return [scaled // 1, -(-scaled // 1)]


def ordered_support(payoff, cuts, factor, chord_weights):
    """Return two-shot and final-shot-only support on the same integer scale."""
    if all(entry >= 0 for row in payoff for entry in row):
        full = factor * sum(map(sum, payoff))
        return full, full
    if all(entry <= 0 for row in payoff for entry in row):
        return 0, 0

    heights = [(0, *accumulate(row)) for row in payoff]
    # The four step vectors of an ordered triple have means at the four cuts.
    # Each slice of their convex hull meets a vertex or a chord.
    profiles = [
        tuple(
            max([row[k] * factor] + [
                row[i] * left + row[j] * right for i, j, left, right in chord_weights[k]
            ])
            for k in range(len(cuts))
        )
        for row in heights
    ]
    ordered = max(
        profiles[0][i] + profiles[1][j] + profiles[2][k]
        for i in range(len(cuts)) for j in range(i + 1) for k in range(j + 1)
    )
    last_only = factor * sum(map(max, heights))
    assert 0 <= ordered <= last_only
    return ordered, last_only


def check_probe(probe, base, anchor_upper, nominal_lower):
    ppm, upper_floor, last_floor, gain_floor = probe
    radius = Fraction(ppm) / 10**6
    anchor, limit = base["ANCHOR"], base["LIMIT"]
    assert 0 < anchor < radius < Fraction(3, 125)
    denominator = lcm(125, anchor.denominator, radius.denominator)
    # The order of coordinates throughout the suffix calculation is +, 0, −.
    rows = []
    for t in (radius, anchor, Fraction(0)):
        plus, minus, neutral = base["weights"](t, denominator)
        rows.append((plus, neutral, minus))
    cuts = (0, *accumulate(rows[0]))
    assert cuts[-1] == denominator
    factor = lcm(*(cuts[j] - cuts[i] for j in range(4) for i in range(j)))
    chord_weights = [[] for _ in cuts]
    for k, cut in enumerate(cuts):
        for i in range(k):
            for j in range(k + 1, len(cuts)):
                scale = factor // (cuts[j] - cuts[i])
                chord_weights[k].append((i, j, (cuts[j] - cut) * scale, (cut - cuts[i]) * scale))
    coefficients = (DUAL_GRID, -LAMBDA, MU)
    suffix = [
        [
            tuple(coef * row[i] * row[j] for coef, row in zip(coefficients, rows))
            for j in range(3)
        ]
        for i in range(3)
    ]
    prefix_length = HORIZON - 2
    powers = [tuple(tuple(w**n for n in range(prefix_length + 1)) for w in row) for row in rows]
    totals = [0, 0, 0]
    ordered_sum = last_sum = prefix_cells = extra_gain_cells = 0
    for i in range(prefix_length + 1):
        for j in range(prefix_length + 1 - i):
            k = prefix_length - i - j
            multiplicity = comb(prefix_length, i) * comb(prefix_length - i, j)
            masses = tuple(multiplicity * row[0][i] * row[1][j] * row[2][k] for row in powers)
            for index, value in enumerate(masses):
                totals[index] += value
            payoff = [
                [sum(w * p for w, p in zip(masses, cell)) for cell in row]
                for row in suffix
            ]
            ordered, last_only = ordered_support(payoff, cuts, factor, chord_weights)
            ordered_sum += ordered
            last_sum += last_only
            prefix_cells += 1
            extra_gain_cells += ordered < last_only

    assert totals == [denominator**prefix_length] * 3
    assert (prefix_cells, extra_gain_cells) == (comb(HORIZON, 2), 266)
    intercept = (LAMBDA * anchor_upper - MU * nominal_lower) / DUAL_GRID
    residual_denominator = DUAL_GRID * denominator**HORIZON * factor
    upper = intercept + Fraction(ordered_sum, residual_denominator)
    last_upper = intercept + Fraction(last_sum, residual_denominator)
    assert enclosure(upper) == [upper_floor, upper_floor + 1]
    assert enclosure(last_upper) == [last_floor, last_floor + 1]
    assert enclosure(last_upper - upper) == [gain_floor, gain_floor + 1]
    return {
        "ppm": ppm,
        "radius": str(radius),
        "scale": OUTPUT_GRID,
        "prefix_cells": prefix_cells,
        "extra_gain_cells": extra_gain_cells,
        "risk_upper_enclosure": enclosure(upper),
        "margin_enclosure": enclosure(limit - upper),
        "last_only_risk_upper_enclosure": enclosure(last_upper),
        "extra_gain_enclosure": enclosure(last_upper - upper),
        "passes": upper < limit,
        "exact_upper_sha256": base["fraction_digest"](upper),
    }


def terminal_vote(score):
    """Return the R159 signed vote numerator over 2**40."""
    if score[5] == 0:
        return 0
    mass = margin = 0
    for x, y, c in product((-1, 1), repeat=3):
        weight = 1
        for axis, sign in enumerate((x, y, x * c, y * c, c)):
            tilt = 50000 if axis < 2 else 100000
            agree = 2 * 10**9 * 14 // 125 - tilt
            disagree = 2 * 10**9 * 6 // 125 + tilt
            weight *= (agree if score[axis] * sign >= 0 else disagree)**abs(score[axis])
        mass += weight
        margin += x * y * c * weight
    magnitude = min(VOTE_GRID, (VOTE_GRID * 10000 * abs(margin)) // mass)
    return (magnitude if score[5] * margin > 0 else -magnitude)


def move(score, axis, increment):
    return score[:axis] + (score[axis] + increment,) + score[axis + 1:]


def successors(score):
    yield score
    for axis, cap in enumerate(CAPS):
        if abs(score[axis]) < cap:
            yield move(score, axis, 1)
            yield move(score, axis, -1)


def reachable_scores(score, steps):
    reachable = {score}
    for _ in range(steps):
        reachable = {successor for state in reachable for successor in successors(state)}
    return reachable


def can_stop(remaining, score):
    if remaining not in (1, 2):
        return False
    vote = terminal_vote(score)
    return all(terminal_vote(state) == vote for state in reachable_scores(score, remaining))


def observed_update(score, setting, report, bases):
    i, j = setting
    u, v = report
    _, alice_edge, alice_sign = bases[i][u]
    _, bob_edge, bob_sign = bases[j][v]
    axis = RECTANGLE_AXES.get((setting, alice_edge, bob_edge))
    if axis is not None and abs(score[axis]) < CAPS[axis]:
        return move(score, axis, -alice_sign * bob_sign)
    return score


def run_stopped(select, observe, randbits, bases):
    """Run with the frozen physical R159 selector and return the class and paid count.

    select(remaining, score) returns a physical action index in SETTINGS, after
    the R159 pair swap. observe(setting) pays for a copy and returns its fine port
    pair. randbits(k) returns an independent uniform k-bit integer.
    """
    score = ROOT
    paid = 0
    for remaining in range(HORIZON, 0, -1):
        if can_stop(remaining, score):
            break
        setting = SETTINGS[select(remaining, score)]
        score = observed_update(score, setting, observe(setting), bases)
        paid += 1
    vote = terminal_vote(score)
    label = 1 if randbits(41) < VOTE_GRID + vote else -1
    return label, paid


def check_witness(base):
    support_name = base["PREFIX"] + "r128-split-residual.py"
    path = HERE / support_name
    data = base["checked"](path, base["SUPPORTS"][support_name])
    model = base["checked_module"](path, data)
    assert SETTINGS == model["ACTION_SETTINGS"] and AXIS_SETTINGS == model["AXIS_SETTINGS"]
    bases = tuple(model["pvm_basis"](i) for i in range(5))
    # The neutral report is the product of the two singleton midpoint ports.
    # Its Born mass is 1/25 on every fixture since the density diagonals are 1/25.
    neutral = (0, 0)
    assert all(len(basis[0][1]) == 1 and basis[0][2] == 0 for basis in bases)
    assert all(observed_update(ROOT, setting, neutral, bases) == ROOT for setting in SETTINGS)
    one_step = set(successors(ROOT))
    for setting in SETTINGS:
        for report in product(range(5), repeat=2):
            assert observed_update(ROOT, setting, report, bases) in one_step
    reachable = reachable_scores(ROOT, 2)
    assert len(reachable) == 85 and {terminal_vote(score) for score in reachable} == {0}
    assert can_stop(2, ROOT) and not can_stop(3, ROOT)

    # Exercise the paid-shot and terminal paths with all six actions. Neutral
    # reports leave the score at zero for every selector, including R159.
    select = lambda remaining, score: remaining % len(SETTINGS)
    lower_bits = run_stopped(select, lambda setting: neutral, lambda bits: VOTE_GRID - 1, bases)
    upper_bits = run_stopped(select, lambda setting: neutral, lambda bits: VOTE_GRID, bases)
    assert lower_bits == (1, HORIZON - 2) and upper_bits == (-1, HORIZON - 2)
    radius = Fraction(TARGET_PPM) / 10**6
    atom_lower = Fraction(1, 25) - radius
    assert 0 < atom_lower < 1
    return {
        "ppm": TARGET_PPM,
        "neutral_fine_report": list(neutral),
        "neutral_nominal_mass": "1/25",
        "conditional_neutral_mass_lower": str(atom_lower),
        "event_probability_lower": {"base": str(atom_lower), "exponent": HORIZON - 2},
        "reachable_scores_at_stop": len(reachable),
        "terminal_plus_probability": "1/2",
        "paid_shots": HORIZON - 2,
        "saved_shots": 2,
    }


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("route", choices=("certificate", "stopping-witness"))
    args = parser.parse_args()
    base = load_base()
    interval, born_counts, nominal_278, nominal_279 = authenticate_base(base)
    if args.route == "stopping-witness":
        report = check_witness(base)
    else:
        probes = [check_probe(probe, base, interval[-1], nominal_279) for probe in PROBES]
        assert [probe["passes"] for probe in probes] == [True, True, True, False]
        report = {
            "policy_sha256": base["POLICY_SHA"],
            "anchor_raw_radius": str(base["ANCHOR"]),
            "anchor_worst_risk_upper": str(interval[-1]),
            "nominal_capped_279_lower": str(nominal_279),
            "nominal_full_history_278_lower": str(nominal_278),
            "born_rows_fine_cells_live_axis_projections": born_counts,
            "multipliers_over_1e24": [LAMBDA, MU],
            "minimum_279_ppm": ["0", TARGET_PPM],
            "probes": probes,
        }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
