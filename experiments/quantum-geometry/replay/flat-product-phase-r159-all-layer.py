#!/usr/bin/env python3
"""Check the R159 all-layer 279-shot anchor and both extension probes."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from math import comb, lcm
from pathlib import Path
from types import SimpleNamespace
import json
import re

HERE = Path(__file__).resolve().parent
PREFIX = "flat-product-phase-"
SOURCE = HERE / (PREFIX + "r159-all-layer.cpp")
CAPTURE = HERE / "phase-r159-policy-captures" / "54139953.txt"
SOURCE_SHA = "45c47bcb3bb153963ba600c8fcc77e51dab35fa90dc9962ad405d3101f907ca8"
CAPTURE_SHA = "e105f9516e3caa318460fcbb2636e8617cab74fc5eee3ef56c938a5af16f7e2f"
POLICY_SHA = "3cff658f6091c69718d42e5a8df407e1cf886447d28461b9e3cc0b8243bcc270"
SUPPORTS = {
    PREFIX + "r128-split-residual.py":
        "a04291641b020c224c09f9838852f3aa1345b7d5c1b94a7648a2120d99e9ea0a",
    PREFIX + "full-law-audit.py":
        "f7907c0ee7e7bef9aeb8dc5cd31bce0268937603e0264eb6f78b92e06d3a44a7",
    "phase-r111-joint-captures/nominal.jsonl":
        "ca5272255b9347131b2e73daa025b87622f3c33b9063fdf8c70b0c64c4bb0018",
    "phase-r111-joint-captures/nominal.exit":
        "9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa",
    "phase-r119-curvature-captures/nominal-plan.out":
        "d428230f26e494cb2c390b3964acb768130d3ab7cf7bfee0bb004e90594833c0",
    "phase-r119-curvature-captures/nominal-plan.exit":
        "9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa",
}

H = 279
GRID = 2**40
ANCHOR = F(54139953, GRID)
LIMIT = F(1, 20)
MASS = F(6, 125)
DUAL_GRID = 10**24
DIAGNOSTIC_GRID = 10**20
TIES = ((19, 10), (7, 20))
PROBES = (
    ("49.25369788", (1000277597687635936000511, 277584706921047805063),
     4999999999993135811, "2739d64fc9fd7ddb680cad1624057093d6ee0785a4ac719c74cc5c89f4f8c63f"),
    ("49.25369789", (1000277597890299260776903, 277584909574893228200),
     5000000000001589329, "a977a06050e950e36b0bac6be093634dfcbaba287191943d689adc77ce4ecfa7"),
)


def checked(path, expected):
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise SystemExit(f"SHA-256 mismatch for {path}")
    return data


def checked_module(path, data):
    namespace = {"__file__": str(path), "__name__": "<authenticated-support>"}
    exec(compile(data, str(path), "exec"), namespace)
    return namespace


def check_supports(root):
    inp = {name: checked(root / name, digest) for name, digest in SUPPORTS.items()}
    assert inp["phase-r111-joint-captures/nominal.exit"] == b"0\n"
    assert inp["phase-r119-curvature-captures/nominal-plan.exit"] == b"0\n"
    born = PREFIX + "r128-split-residual.py"
    model = checked_module(root / born, inp[born])
    assert model["ACTION_SETTINGS"] == ((4, 0), (2, 3), (1, 2), (0, 0), (0, 1), (3, 4))
    assert model["AXIS_SETTINGS"] == ((4, 0), (4, 0), (2, 3), (1, 2), (0, 1), (3, 4))
    assert (model["MASS"], model["RAW_MIN"], model["PLUS"], model["MINUS"]) == (MASS, 3, 14, 6)
    born_counts = model["born_row_checks"]()
    assert born_counts == [400, 10000, 512]

    full_law = PREFIX + "full-law-audit.py"
    audit = checked_module(root / full_law, inp[full_law])
    # The audit accepts a path-like reader. Give it the bytes already checked above.
    nominal_capture = inp["phase-r111-joint-captures/nominal.jsonl"]
    nominal_278 = audit["nominal_lower"](SimpleNamespace(read_text=lambda: nominal_capture.decode("ascii")))
    assert nominal_278 == F(2276575517214829069, 45515100937101770752) > LIMIT

    plan = inp["phase-r119-curvature-captures/nominal-plan.out"].decode("ascii").splitlines()
    assert plan[0] == "nominal_planning_states=7347990"
    match = re.fullmatch(r"planning_grid_reliability=(\d+)/(\d+)", plan[1])
    assert match and len(plan) == 2
    j, q = map(int, match.groups())
    assert (j, q) == (967255345, 2**30)
    beta = F(17 * q, 17 * q + 100)
    nominal_bound = beta**H * F(q - j - H - 1, 2 * q)
    nominal_279 = F(nominal_bound * 10**14 // 1, 10**14)
    assert nominal_279 == F(4958642471569, 10**14)
    return born_counts, nominal_278, nominal_279


def check_anchor(path):
    lines = checked(path, CAPTURE_SHA).decode("ascii").splitlines()
    assert lines[:-1] == [
        "caps=14,14,14,14,5,14 tune=50000 shared_penalty=50000 "
        "orbit_states=7347990 oriented_states=225622639",
        "planning_grid_reliability=966414872/1073741824",
        "orientation_complete",
        *(f"completed_layer={h}" for h in (*range(32, H, 32), H)),
        "switched_entries=56919388",
        f"policy_sha256={POLICY_SHA}",
    ]
    match = re.fullmatch(
        r"terminal_rule=clipped_phase_margin_times_sign_z threshold=1/10000 "
        r"raw_tv=(\d+)/(\d+) signed_vote_lower=(\d+)/(\d+) error_upper=(\d+)/(\d+) strict_pass=1",
        lines[-1],
    )
    assert match
    a, radius_grid, j, vote_grid, error, risk_grid = map(int, match.groups())
    assert radius_grid == vote_grid == GRID and F(a, radius_grid) == ANCHOR
    assert j == 989560719627 and error == GRID - j and risk_grid == 2 * GRID
    assert 10 * j > 9 * GRID
    return (F(error - 2 * H, risk_grid), F(error, risk_grid))


def enclosure(value):
    scaled = value * DIAGNOSTIC_GRID
    return [scaled // 1, -(-scaled // 1)]


def fraction_digest(value):
    fields = (value.numerator, value.denominator)
    return sha256(b"/".join(n.to_bytes(1 + n.bit_length() // 8, "big", signed=True)
                            for n in fields)).hexdigest()


def weights(radius, denominator):
    row = tuple(denominator * p for p in (MASS + radius, MASS - radius, 1 - 2 * MASS))
    assert sum(row) == denominator and all(p > 0 and p.denominator == 1 for p in row)
    return tuple(map(int, row))


def check_probe(probe, anchor_upper, nominal_lower, cross_check):
    ppm, multipliers, expected_floor, digest = probe
    target = F(ppm) / 10**6
    assert 0 < ANCHOR < target < F(3, 125)
    denominator = lcm(125, ANCHOR.denominator, target.denominator)
    rows = [weights(r, denominator) for r in (0, ANCHOR, target)]
    powers = [[tuple(p**n for n in range(H + 1)) for p in row] for row in rows]

    def atom(table, i, j):
        return table[0][i] * table[1][j] * table[2][H - i - j]

    (p01, pa1, pr1), (p02, pa2, pr2) = (
        tuple(atom(table, i, j) for table in powers) for i, j in TIES
    )
    mu = F(pr1 * pa2 - pr2 * pa1, p02 * pa1 - p01 * pa2)
    lam = (pr1 + mu * p01) / pa1
    lm, mm = (x * DUAL_GRID // 1 for x in (lam, mu))
    assert (lm, mm) == multipliers and lm >= 0 and mm >= 0
    sums = [0, 0, 0]
    positive_mass = positive_cells = count_cells = 0
    for i in range(H + 1):
        for j in range(H - i + 1):
            count_cells += 1
            multiplicity = comb(H, i) * comb(H - i, j)
            p0, pa, pr = (multiplicity * atom(table, i, j) for table in powers)
            sums[0] += p0
            sums[1] += pa
            sums[2] += pr
            residual = DUAL_GRID * pr - lm * pa + mm * p0
            if residual > 0:
                positive_mass += residual
                positive_cells += 1
    assert (count_cells, positive_cells) == (39340, 35184)
    assert sums == [denominator**H] * 3
    if cross_check:
        assert polynomial_residual(rows, lm, mm, denominator**H) == (positive_mass, positive_cells)

    upper = (lm * anchor_upper - mm * nominal_lower) / DUAL_GRID + F(
        positive_mass, denominator**H * DUAL_GRID)
    assert enclosure(upper) == [expected_floor, expected_floor + 1]
    assert fraction_digest(upper) == digest
    return {
        "ppm": ppm, "raw_radius": str(target), "passes": upper < LIMIT,
        "multipliers_over_1e24": [lm, mm], "upper_floor_ceil_over_1e20": enclosure(upper),
        "margin_floor_ceil_over_1e20": enclosure(LIMIT - upper),
        "count_cells": count_cells, "positive_cells": positive_cells, "exact_upper_sha256": digest,
    }


def polynomial_residual(rows, lm, mm, total):
    # Generate coefficients by differentiating the trinomial power with
    # respect to either count variable and equating adjacent coefficients.
    coefficients = []
    for left, right, neutral in rows:
        counts = {}
        first = neutral**H
        for i in range(H + 1):
            value = first
            for j in range(H - i + 1):
                counts[i, j] = value
                if j < H - i:
                    value, rem = divmod(value * (H - i - j) * right, (j + 1) * neutral)
                    assert rem == 0
            if i < H:
                first, rem = divmod(first * (H - i) * left, (i + 1) * neutral)
                assert rem == 0
        assert len(counts) == 39340 and sum(counts.values()) == total
        coefficients.append(counts)
    p0, pa, pr = coefficients
    residuals = [DUAL_GRID * pr[k] - lm * pa[k] + mm * value for k, value in p0.items()]
    return sum(max(0, value) for value in residuals), sum(value > 0 for value in residuals)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--supports", type=Path, default=HERE, help="directory with landed replay inputs")
    parser.add_argument("--capture", type=Path, default=CAPTURE, help="fresh native stdout to authenticate")
    parser.add_argument("--cross-check", action="store_true", help="also expand the trinomial polynomials")
    args = parser.parse_args()
    checked(SOURCE, SOURCE_SHA)
    interval = check_anchor(args.capture)
    born, nominal_278, nominal_279 = check_supports(args.supports)

    probes = [check_probe(probe, interval[-1], nominal_279, args.cross_check) for probe in PROBES]
    assert [probe["passes"] for probe in probes] == [True, False]
    print(json.dumps({
        "policy_sha256": POLICY_SHA,
        "action_bytes": H * 7347990,
        "born_rows_fine_cells_live_axis_projections": born,
        "anchor_raw_radius": str(ANCHOR),
        "anchor_worst_risk_interval_numerators": [int(risk * (2 * GRID)) for risk in interval],
        "anchor_worst_risk_interval_denominator": 2 * GRID,
        "nominal_full_history_278_lower": str(nominal_278),
        "nominal_capped_279_lower": str(nominal_279),
        "minimum_279_ppm": ["0", probes[0]["ppm"]],
        "probes": probes,
        "polynomial_cross_check": args.cross_check,
    }, indent=2))


if __name__ == "__main__":
    main()
