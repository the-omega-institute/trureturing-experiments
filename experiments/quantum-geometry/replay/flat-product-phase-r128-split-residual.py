#!/usr/bin/env python3
"""Exact physical next-grid continuation of the R127 anchors (Python 3.9+)."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
from argparse import ArgumentParser
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import hashlib
import os
import re
import subprocess
import json
from math import comb, lcm

H = 279
GRID = 10**14
ANCHOR = F(54132256, 2**40)
ANCHOR_UPPER = F(54975535127, 2**40)
NOMINAL_LOWER = F(4958642471569, GRID)
NOMINAL_278 = F(2276575517214829069, 45515100937101770752)
LIMIT = F(1, 20)
NEXT_GRID = 4923797567
MASS = F(6, 125)
TIES = ((19, 10), (7, 20))
PROB_DEN = lcm(125, ANCHOR.denominator, GRID)
DUAL_DEN = 10**24
DIAG_GRID = 10**20
AXIS_SETTINGS = ((4, 0), (4, 0), (2, 3), (1, 2), (0, 1), (3, 4))
ACTION_SETTINGS = ((4, 0), (2, 3), (1, 2), (0, 0), (0, 1), (3, 4))
STAY = 0
BORN_DEN, RAW_MIN, PLUS, MINUS = 125, 3, 14, 6


def integer_powers(radius):
    weights = [(MASS + radius) * PROB_DEN, (MASS - radius) * PROB_DEN,
               (1 - 2 * MASS) * PROB_DEN]
    assert sum(weights) == PROB_DEN
    assert all(weight.denominator == 1 and weight > 0 for weight in weights)
    return [[int(weight)**n for n in range(H + 1)] for weight in weights]


def seq_weight(table, i, j):
    return table[0][i] * table[1][j] * table[2][H - i - j]


def scaled_floor(value, grid):
    return value.numerator * grid // value.denominator


def integer_bytes(value):
    return value.to_bytes(1 + value.bit_length() // 8, "big", signed=True)


def fraction_digest(value):
    # Binary encodings avoid interpreter-dependent decimal digit limits.
    return sha256(integer_bytes(value.numerator) + b"/" +
                  integer_bytes(value.denominator)).hexdigest()


def split_residual(radius_numerator, *, physical=False):
    radius = F(radius_numerator, GRID)
    tables = [integer_powers(t) for t in (F(0), ANCHOR, radius)]
    denominator = PROB_DEN**H
    (n1, a1, r1), (n2, a2, r2) = (
        tuple(seq_weight(table, *tie) for table in tables) for tie in TIES
    )
    mu = F(r1 * a2 - r2 * a1, n2 * a1 - n1 * a2)
    lam = (r1 + mu * n1) / a1
    assert lam > 1 and mu > 0
    common = lcm(lam.denominator, mu.denominator)
    lm, mm = int(lam * common), int(mu * common)
    lam_short, mu_short = (scaled_floor(v, DUAL_DEN) for v in (lam, mu))
    assert lam_short >= 0 and mu_short >= 0

    totals = [0, 0, 0]
    tail = [0, 0, 0]
    positive = negative = small_positive = 0
    positive_cells = negative_cells = cells = 0
    ties = []
    tie_weights = {}
    for i in range(H + 1):
        for j in range(H + 1 - i):
            mult = comb(H, i) * comb(H - i, j)
            n, a, r = (mult * seq_weight(table, i, j) for table in tables)
            for k, atom in enumerate((n, a, r)):
                totals[k] += atom
            residual = r * common - lm * a + mm * n
            if residual > 0:
                positive += residual
                tail[0] += n
                tail[1] += a
                tail[2] += r
                positive_cells += 1
            elif residual < 0:
                negative -= residual
                negative_cells += 1
            else:
                ties.append((i, j))
                tie_weights[i, j] = (n, a, r)
            small_positive += max(0, r * DUAL_DEN - lam_short * a + mu_short * n)
            cells += 1
    assert cells == comb(H + 2, 2)
    assert totals == [denominator] * 3
    assert tuple(ties) == tuple(sorted(TIES))
    assert positive - negative == denominator * (common - lm + mm)
    upper = lam * ANCHOR_UPPER - mu * NOMINAL_LOWER + F(positive, denominator * common)
    portable_upper = (lam_short * ANCHOR_UPPER - mu_short * NOMINAL_LOWER) / DUAL_DEN
    portable_upper += F(small_positive, denominator * DUAL_DEN)
    assert upper <= portable_upper

    # The two exact tie weights attain both anchors in the enlarged test class.
    (n1, a1, r1), (n2, a2, r2) = (tie_weights[tie] for tie in TIES)
    want_a = denominator * ANCHOR_UPPER - tail[1]
    want_n = denominator * NOMINAL_LOWER - tail[0]
    test1 = (want_a * n2 - want_n * a2) / (a1 * n2 - a2 * n1)
    test2 = (want_a - test1 * a1) / a2
    assert all(0 < weight < 1 for weight in (test1, test2))
    assert (tail[0] + n1 * test1 + n2 * test2) / denominator == NOMINAL_LOWER
    assert (tail[1] + a1 * test1 + a2 * test2) / denominator == ANCHOR_UPPER
    assert (tail[2] + r1 * test1 + r2 * test2) / denominator == upper
    margin_interval = [
        scaled_floor(LIMIT - portable_upper, DIAG_GRID),
        scaled_floor(LIMIT - upper, DIAG_GRID) + 1,
    ]
    result = {
        "radius": str(radius),
        "r_numerator_over_10pow14": radius_numerator,
        "count_cells": cells,
        "positive_cells": positive_cells,
        "negative_cells": negative_cells,
        "tie_cells": ties,
        "tie_weights_in_input_tie_order_floor_over_10pow12":
            [scaled_floor(weight, 10**12) for weight in (test1, test2)],
        "lambda_mu_numerators_over_10pow24": [lam_short, mu_short],
        "strict_margin_interval_numerators_over_10pow20": margin_interval,
        "exact_optimum_fraction_binary_sha256": fraction_digest(upper),
        "portable_upper_fraction_binary_sha256": fraction_digest(portable_upper),
    }
    if physical:
        # Both the exact tied witness and the portable objective have negative
        # residual on the all-3 cell.
        assert 1 - lam + mu < 0 and DUAL_DEN - lam_short + mu_short < 0
        result["physical_prefix_cut"] = physical_prefix_cut(
            tables, denominator, lam_short, mu_short, radius,
        )
    return result, upper, portable_upper


def projected_weights(live_axes):
    return {STAY: BORN_DEN - (PLUS + MINUS) * len(live_axes),
            **{k: PLUS for k in live_axes}, **{-k: MINUS for k in live_axes}}


def physical_decoder_constraints(radius):
    # Integer labels 1..6 denote the six positive oriented unit moves.
    action_axes = [tuple(k for k, mapped in enumerate(AXIS_SETTINGS, 1)
                         if mapped == setting) for setting in ACTION_SETTINGS]
    assert tuple(action_axes) == ((1, 2), (3,), (4,), (), (5,), (6,))
    assert 0 < ANCHOR < radius < F(RAW_MIN, BORN_DEN) < MASS
    third_num = BORN_DEN - 2 * MINUS
    overlap = F(PLUS - MINUS, third_num)
    minimum_stay = min(projected_weights(axes)[STAY] for axes in action_axes)
    # The zero direction ignores the symbol and keeps the nominal row.
    stay_on_3 = min(F(minimum_stay, BORN_DEN), F(minimum_stay - MINUS, third_num))
    shared = projected_weights(action_axes[0])
    stay_at_zero_if_two_misses = F(shared[STAY], third_num)
    plus_branch = F(PLUS, third_num)
    assert MASS == F(MINUS, BORN_DEN)
    assert stay_at_zero_if_two_misses * stay_on_3 >= overlap

    checked = 0
    for axes in action_axes:
        for mask in product((False, True), repeat=len(axes)):
            live = tuple(k for k, enabled in zip(axes, mask) if enabled)
            weights = projected_weights(live)
            nominal = {cell: F(weight, BORN_DEN) for cell, weight in weights.items()}
            for direction in (None, *permutations(weights, 2)):
                if direction is None:
                    first = second = third = nominal
                    assert nominal[STAY] >= overlap
                else:
                    i, j = direction
                    first = {cell: F(cell == i) for cell in weights}
                    second = {cell: F(cell == j) for cell in weights}
                    third = {cell: F(weight - MINUS * (cell in direction), third_num)
                             for cell, weight in weights.items()}
                    for cell in direction:
                        if weights[cell] > MINUS:
                            assert third[cell] >= overlap
                    if direction in ((-1, -2), (-2, -1)):
                        assert third[STAY] == stay_at_zero_if_two_misses
                        assert third[1] == third[2] == plus_branch
                assert sum(third.values()) == 1 and min(third.values()) >= 0
                assert third[STAY] >= stay_on_3
                if live == (1, 2):
                    # At either negative singleton the shared setting still
                    # has both axes live. A positive move reverses the hit.
                    assert min(third[1], third[2]) >= overlap
                for t in (F(0), ANCHOR, radius):
                    for cell, p in nominal.items():
                        delta = 0 if direction is None else ((cell == i) - (cell == j))
                        assert (MASS + t) * first[cell] + (MASS - t) * second[cell] + (
                            1 - 2 * MASS
                        ) * third[cell] == p + t * delta
                checked += 1
    return overlap, stay_on_3, stay_at_zero_if_two_misses, plus_branch, checked


def physical_prefix_cut(tables, denominator, lam_short, mu_short, radius):
    overlap, stay_on_3, root_stay, plus_branch, checked = physical_decoder_constraints(
        radius,
    )
    cutoff, rounds = 30, 4
    pairs = ("1/3", "2/3", "13/33", "23/33", "11/13", "12/13", "21/23", "22/23")
    # Single ordered words, without multinomial factors. Prefixes add at
    # most two occurrences of either signed symbol to a retained suffix.
    residual = {}
    for i, j in product(range(cutoff + 3), repeat=2):
        n, a, r = (seq_weight(table, i, j) for table in tables)
        residual[i, j] = r * DUAL_DEN - lam_short * a + mu_short * n

    rows, leaves = [], []
    prior = F(0)
    for k in range(rounds):
        gains = {}
        for pair in pairs:
            left, right = pair.split("/")
            assert len(left) == len(right)
            li, lj = left.count("1"), left.count("2")
            ri, rj = right.count("1"), right.count("2")
            suffix = H - k - len(left)
            total = 0
            for i, j in product(range(cutoff + 1), repeat=2):
                e, f = residual[i + li, j + lj], residual[i + ri, j + rj]
                if e < 0 < f or f < 0 < e:
                    total += comb(suffix, i) * comb(suffix - i, j) * min(abs(e), abs(f))
            gains[pair] = overlap * root_stay**k * F(total, denominator * DUAL_DEN)
        plus = min(gains["13/33"], gains["23/33"])
        stop = min(gains["1/3"], gains["2/3"], plus)
        # Prefixes 31 and 32 have the same counts as 13 and 23. The two
        # positive singleton branches after symbol 3 are disjoint.
        advance = (min(gains["11/13"], gains["12/13"])
                   + min(gains["21/23"], gains["22/23"]) + 2 * plus_branch * plus)
        rows.append({
            "k": k,
            "pair_deduction_floor_over_10pow20":
                {pair: scaled_floor(gain, DIAG_GRID) for pair, gain in gains.items()},
            "stop_floor_over_10pow20": scaled_floor(stop, DIAG_GRID),
            "continue_floor_over_10pow20": scaled_floor(advance, DIAG_GRID),
        })
        leaves.append(prior + stop)
        prior += advance
    leaves.append(prior)
    return {
        "all3_exact_witness_value": 0,
        "all3_physical_value_lower": str(stay_on_3**H / 2),
        "overlap_lower": str(overlap),
        "symbol3_stay_lower": str(stay_on_3),
        "symbol3_continue_at_zero": str(root_stay),
        "symbol3_each_positive_singleton_on_continue": str(plus_branch),
        "physical_direction_cases_checked": checked,
        "suffix_cutoff_inclusive": cutoff,
        "rows": rows,
        "leaf_deduction_floor_numerators_over_10pow20":
            [scaled_floor(leaf, DIAG_GRID) for leaf in leaves],
        "separation_floor_numerator_over_10pow20": scaled_floor(min(leaves), DIAG_GRID),
    }


def pvm_basis(midpoint):
    ports = [(((midpoint, 1, 0),), (midpoint,), 0)]
    for step in (1, 2):
        low, high = sorted(((midpoint - step) % 5, (midpoint + step) % 5))
        ports.extend((((low, 1, 0), (high, 0, sign)), (low, high), sign)
                     for sign in (-1, 1))
    return ports


def born_row_checks():
    edges = ((1, 2), (0, 3), (1, 3), (0, 2), (2, 3), (0, 1))
    assert set(AXIS_SETTINGS) == set(ACTION_SETTINGS) - {(0, 0)}
    pairs = {(edge, tuple(e + 1 for e in edge)): k for k, edge in enumerate(edges)}
    port_space = tuple(product(range(5), repeat=2))
    bases = tuple(pvm_basis(i) for i in range(5))
    counts = [0, 0, 0]
    for x, y, c, z in product((1, -1), repeat=4):
        marks = (x, y, x*c, y*c, c, z)
        matrix = {(u, u): 5 for u in port_space}
        for (a, b), mark in zip(edges, marks):
            for u, v, sign in (
                ((a, a + 1), (b, b + 1), 1),
                ((a, b + 1), (b, a + 1), -1),
            ):
                matrix[u, v] = matrix[v, u] = 2 * sign * mark
        for setting in port_space:
            live_axes = [k + 1 for k, st in enumerate(AXIS_SETTINGS) if st == setting]
            outcomes = []
            for (left, ls, lu), (right, rs, ru) in product(*(bases[i] for i in setting)):
                vector = [((i, j), ar*br-ai*bi, ar*bi+ai*br)
                          for (i, ar, ai), (j, br, bi) in product(left, right)]
                numerator = sum(matrix.get((u, v), 0) * (ur*vr+ui*vi)
                                for (u, ur, ui), (v, vr, vi) in product(vector, repeat=2))
                k = pairs.get((ls, rs))
                group = 0 if k is None or AXIS_SETTINGS[k] != setting else (k+1)*(-lu*ru*marks[k])
                expected = 5 + 2*((group > 0) - (group < 0))
                assert numerator == expected * len(vector)
                outcomes.append((group, expected))
            assert sum(weight for _, weight in outcomes) == BORN_DEN
            assert all(RAW_MIN <= weight <= 7 for _, weight in outcomes)
            counts[0] += 1
            counts[1] += len(outcomes)
            for live_mask in product((0, 1), repeat=len(live_axes)):
                live = {k for k, bit in zip(live_axes, live_mask) if bit}
                projected = {0: 0, **{sign*k: 0 for k in live for sign in (1, -1)}}
                for group, weight in outcomes:
                    projected[group if abs(group) in live else 0] += weight
                assert projected == projected_weights(live)
                assert min(projected.values()) >= BORN_DEN * MASS
                counts[2] += 1
    assert counts == [400, 10000, 512]
    return counts


def tv(row, other):
    return sum(abs(a - b) for a, b in zip(row, other)) / 2


def calibration_checks(radius):
    uniform = (F(1, 25),) * 25
    direction = (1, -1, 0, 0, 0, -1, 1) + (0,) * 18
    delta = F(1, 50)
    modes = [tuple(p + sign * delta * v for p, v in zip(uniform, direction)) for sign in (1, -1)]
    assert all(sum(row) == 1 and min(row) > 0 for row in modes)
    assert tuple((p + q) / 2 for p, q in zip(*modes)) == uniform
    for axis in (0, 1):
        for k in range(5):
            subset = [5*i+j for i, j in product(range(5), repeat=2) if (i, j)[axis] == k]
            assert all(sum(row[n] for n in subset) == F(1, 5) for row in modes)
    posterior = modes[0][0] / (modes[0][0] + modes[1][0])
    posterior_row = tuple(posterior*p + (1-posterior)*q for p, q in zip(*modes))
    assert posterior == F(3, 4) and tv(posterior_row, uniform) == delta > radius

    # Persistent Alice-only reset. One-shot input rows average over the mode prior.
    prob = F(1, 50000)
    ports = tuple(product(range(5), repeat=2))
    for a, b in ports:
        ideal = tuple(F((u, v) == (a, b)) for u, v in ports)
        reset = tuple(F((u, v) == (0, b)) for u, v in ports)
        calibrated = tuple((1-prob)*p + prob*q for p, q in zip(ideal, reset))
        assert tv(calibrated, ideal) == (prob if a else 0)
    idle_reset = tuple(F(1, 5) if u == 0 else F(0) for u, _ in ports)
    posterior = prob / (prob + (1-prob)*F(1, 5))
    conditional = tuple((1-posterior)*p + posterior*q for p, q in zip(uniform, idle_reset))
    assert tv(conditional, uniform) == F(1, 12501) > radius > prob
    return {"checkerboard_conditional_joint_tv": str(delta),
            "per_input_channel_calibration_tv": str(prob),
            "reset_conditional_joint_tv": str(tv(conditional, uniform))}



def check_anchor(native):
    here = Path(__file__).resolve().parent
    source = here / "flat-product-phase-r127-absolute-policy.cpp"
    capture = here / "phase-r127-policy-captures" / "54132256.txt"
    assert hashlib.sha256(source.read_bytes()).hexdigest() == "e620016cfafb6259322cd6dd958095ce864a404466b9364889ba45650d2de72c"
    data = capture.read_bytes()
    assert hashlib.sha256(data).hexdigest() == "c752a48f6a7e066d99b29ad1cc270c3e4ecc33c45816b25617621045f0bc6569"
    assert b"orbit_states=7347990 oriented_states=225622639" in data
    assert b"completed_layer=279\n" in data
    match = re.search(
        rb"raw_tv=(\d+)/(\d+) signed_vote_lower=(\d+)/(\d+) "
        rb"error_upper=(\d+)/(\d+) strict_pass=(\d+)", data
    )
    assert match
    radius, grid, reliability, reliability_grid, error, denominator, passed = map(int, match.groups())
    assert grid == reliability_grid == 2**40 and denominator == 2*grid
    assert error == grid - reliability and passed == 1
    assert F(radius, grid) == ANCHOR and F(error, denominator) == ANCHOR_UPPER
    prior = run_path(str(here / "flat-product-phase-switched-count-certificate.py"))
    assert prior["NOMINAL_LOWER"] == NOMINAL_LOWER
    if native:
        endgame = run_path(str(here / "flat-product-phase-r119-exclusion.py"))
        with TemporaryDirectory(prefix="phase-r127-absolute-") as temp:
            executable = Path(temp) / "native"
            subprocess.run(
                endgame["BUILD"] + [str(source), "-lcrypto", "-o", str(executable)],
                cwd=temp, check=True,
            )
            env = dict(os.environ)
            env.setdefault("OMP_NUM_THREADS", "4")
            env.setdefault("OMP_DYNAMIC", "FALSE")
            actual = subprocess.check_output([str(executable), str(radius)], cwd=temp, env=env)
            assert actual == data


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--native", action="store_true", help="replay the native 279-query anchor")
    check_anchor(parser.parse_args().native)
    assert F(0) < NOMINAL_LOWER < ANCHOR_UPPER < LIMIT < NOMINAL_278
    radius = F(NEXT_GRID, GRID)
    born_cases = born_row_checks()
    next_row, next_optimum, portable_upper = split_residual(NEXT_GRID, physical=True)
    assert LIMIT < next_optimum <= portable_upper
    uncut_excess = -scaled_floor(LIMIT - portable_upper, DIAG_GRID)
    cut = next_row["physical_prefix_cut"]["separation_floor_numerator_over_10pow20"]
    strict_margin = cut - uncut_excess
    grid_upper = DIAG_GRID // 20 - strict_margin
    assert F(grid_upper, DIAG_GRID) < LIMIT
    print(json.dumps({
        "anchor_radius": str(ANCHOR),
        "anchor_risk_upper": str(ANCHOR_UPPER),
        "nominal_capped_policy_lower": str(NOMINAL_LOWER),
        "nominal_278_full_record_lower": str(NOMINAL_278),
        "source_minimum_mass": str(MASS),
        "source_common_probability_denominator": PROB_DEN,
        "born_rows_raw_cells_projection_cases": born_cases,
        "calibration_separation": calibration_checks(radius),
        "uncut_excess_upper_numerator_over_10pow20": uncut_excess,
        "strict_margin_lower_numerator_over_10pow20": strict_margin,
        "risk_upper_numerator_over_10pow20": grid_upper,
        "next_grid": next_row,
    }, indent=2))


if __name__ == "__main__":
    main()
