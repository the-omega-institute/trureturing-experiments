#!/usr/bin/env python3
"""Exact continuation of the authenticated R127 anchors (Python 3.9+)."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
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
INCUMBENT = 4923795709
ENDPOINT = 4923797566
MASS = F(6, 125)
TIES = ((19, 10), (7, 20))
PROB_DEN = lcm(125, ANCHOR.denominator, GRID)
DUAL_DEN = 10**24
DIAG_GRID = 10**20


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


def split_residual(radius_numerator):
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
    return {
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
    }, upper, portable_upper


def pvm_basis(midpoint):
    ports = [(((midpoint, 1, 0),), (midpoint,), 0)]
    for step in (1, 2):
        low, high = sorted(((midpoint - step) % 5, (midpoint + step) % 5))
        ports.extend((((low, 1, 0), (high, 0, sign)), (low, high), sign)
                     for sign in (-1, 1))
    return ports


def born_row_checks():
    edges = ((1, 2), (0, 3), (1, 3), (0, 2), (2, 3), (0, 1))
    settings = ((4, 0), (4, 0), (2, 3), (1, 2), (0, 1), (3, 4))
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
            live_axes = [k + 1 for k, st in enumerate(settings) if st == setting]
            outcomes = []
            for (left, ls, lu), (right, rs, ru) in product(*(bases[i] for i in setting)):
                vector = [((i, j), ar*br-ai*bi, ar*bi+ai*br)
                          for (i, ar, ai), (j, br, bi) in product(left, right)]
                numerator = sum(matrix.get((u, v), 0) * (ur*vr+ui*vi)
                                for (u, ur, ui), (v, vr, vi) in product(vector, repeat=2))
                k = pairs.get((ls, rs))
                group = 0 if k is None or settings[k] != setting else (k+1)*(-lu*ru*marks[k])
                expected = 5 + 2*((group > 0) - (group < 0))
                assert numerator == expected * len(vector)
                outcomes.append((group, expected))
            assert sum(weight for _, weight in outcomes) == 125
            assert 3 <= min(weight for _, weight in outcomes) <= 5
            counts[0] += 1
            counts[1] += len(outcomes)
            for live_mask in product((0, 1), repeat=len(live_axes)):
                live = {k for k, bit in zip(live_axes, live_mask) if bit}
                projected = {0: 0, **{sign*k: 0 for k in live for sign in (1, -1)}}
                for group, weight in outcomes:
                    projected[group if abs(group) in live else 0] += weight
                expected = {0: 125-20*len(live), **{k: 14 for k in live},
                            **{-k: 6 for k in live}}
                assert projected == expected
                assert min(projected.values()) >= 125 * MASS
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
    assert ANCHOR < F(INCUMBENT, GRID) < F(ENDPOINT, GRID) < F(3, 125)
    first, first_optimum, first_upper = split_residual(ENDPOINT)
    next_row, next_optimum, _ = split_residual(ENDPOINT + 1)
    assert first_optimum <= first_upper < LIMIT < next_optimum
    assert first["strict_margin_interval_numerators_over_10pow20"][0] > 0
    assert next_row["strict_margin_interval_numerators_over_10pow20"][1] < 0
    grid_upper = scaled_floor(first_upper, DIAG_GRID) + 1
    assert F(grid_upper, DIAG_GRID) < LIMIT
    print(json.dumps({
        "anchor_radius": str(ANCHOR),
        "anchor_risk_upper": str(ANCHOR_UPPER),
        "nominal_capped_policy_lower": str(NOMINAL_LOWER),
        "nominal_278_full_record_lower": str(NOMINAL_278),
        "source_minimum_mass": str(MASS),
        "source_common_probability_denominator": PROB_DEN,
        "born_rows_raw_cells_projection_cases": born_row_checks(),
        "calibration_separation": calibration_checks(F(ENDPOINT, GRID)),
        "risk_upper_numerator_over_10pow20": grid_upper,
        "endpoints": [first, next_row],
    }, indent=2))


if __name__ == "__main__":
    main()
