#!/usr/bin/env python3
"""Replay the finite physical-prefix cuts for the fixed R127 policy."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
from math import comb
from pathlib import Path
from runpy import run_path
import json
import re

HERE = Path(__file__).resolve().parent
PREFIX = "flat-product-phase-"
PREDECESSOR = HERE / (PREFIX + "r128-split-residual.py")
PREDECESSOR_SHA = "a04291641b020c224c09f9838852f3aa1345b7d5c1b94a7648a2120d99e9ea0a"
assert sha256(PREDECESSOR.read_bytes()).hexdigest() == PREDECESSOR_SHA
prior = run_path(str(PREDECESSOR))

H, GRID, DUAL_GRID, OUT_GRID, DEN, OLD = (
    prior[name] for name in ("H", "GRID", "DUAL_DEN", "DIAG_GRID", "PROB_DEN", "NEXT_GRID")
)
A, B, L, MASS, LIMIT, NOMINAL_278 = (
    prior[name] for name in ("ANCHOR", "ANCHOR_UPPER", "NOMINAL_LOWER", "MASS", "LIMIT", "NOMINAL_278")
)
NEW, TEST = OLD+2, OLD+100_000
DEN_H = DEN**H
powers, digest = prior["integer_powers"], prior["fraction_digest"]
nominal, anchor = powers(F(0)), powers(A)


def enclosure(value):
    scaled = value * OUT_GRID
    return [scaled.numerator // scaled.denominator, -((-scaled.numerator) // scaled.denominator)]


def atom(table, i, j, horizon=H):
    return table[0][i] * table[1][j] * table[2][horizon-i-j]


def counts(horizon):
    for i in range(horizon+1):
        for j in range(horizon+1-i):
            yield i, j, comb(horizon, i) * comb(horizon-i, j)


def residual_at(units):
    target = powers(F(units, GRID))
    (n1, a1, r1), (n2, a2, r2) = [
        [atom(table, i, j) for table in (nominal, anchor, target)]
        for i, j in prior["TIES"]
    ]
    mu = F(r1*a2-r2*a1, n2*a1-n1*a2)
    lam = (r1+mu*n1)/a1
    assert lam > 0 and mu > 0 and r2-lam*a2+mu*n2 == 0
    lm, mm = int(DUAL_GRID*lam), int(DUAL_GRID*mu)
    assert lm > 0 and mm >= 0

    def signed(i, j):
        return DUAL_GRID*atom(target, i, j) - lm*atom(anchor, i, j) + mm*atom(nominal, i, j)

    return lm, mm, signed


def final_cut(lm, mm, signed):
    # Integer scale for each residual or lambda times source mass.
    scale = DUAL_GRID * DEN_H
    positive = residual_mass = anchor_mass = transfer = single_switch = 0
    used = boundary_used = boundary_count = prefix_count = 0
    a_d = int(A*DEN)
    for i, j, multiplicity in counts(H-1):
        prefix_count += 1
        first, second, third = signed(i+1, j), signed(i, j+1), signed(i, j)
        prefix = lm * atom(anchor, i, j, H-1)
        budget = prefix * a_d
        uncapped = min(max(-first, 0), max(second, 0))
        moved = min(uncapped, budget)
        if (i, j) == (6, 18):
            single_switch = multiplicity * min(uncapped, 2*budget)
        used += bool(moved)
        if i-j in (6, 7):
            boundary_count += 1
            boundary_used += bool(moved)

        # Q(1|v), Q(2|v), Q(3|v) in units of 1/(DEN*prefix).
        row = [prefix*column[1] for column in anchor]
        row[0] -= moved
        row[1] += moved
        assert 0 <= moved <= budget and min(row) > 0
        assert sum(row) == DEN*prefix
        assert sum(abs(p-prefix*col[1]) for p, col in zip(row, nominal)) <= 2*budget

        initial = sum(max(e, 0) for e in (first, second, third))
        final = sum(max(e, 0) for e in (first+moved, second-moved, third))
        assert initial-final == moved
        positive += multiplicity*initial
        residual_mass += multiplicity*(first+second+third)
        anchor_mass += multiplicity*sum(row)
        transfer += multiplicity*moved

    assert prefix_count == comb(H+1, 2) == 39060
    assert residual_mass == (DUAL_GRID-lm+mm)*DEN_H
    assert anchor_mass == lm*DEN_H
    uncut = (lm*B-mm*L)/DUAL_GRID + F(positive, scale)
    deduction = F(transfer, scale)
    cut = uncut-deduction
    return {
        "prefix_count_cells": prefix_count,
        "active_1_to_2_cells": used,
        "witness_boundary_cells": boundary_count,
        "witness_boundary_cells_moved": boundary_used,
        "lambda_mu_numerators_over_10pow24": [lm, mm],
        "one_R131_prefix_gain_over_10pow20": enclosure(F(single_switch, scale)),
        "uncut_excess_over_10pow20": enclosure(uncut-LIMIT),
        "uncut_bound_digest": digest(uncut),
        "final_deduction_over_10pow20": enclosure(deduction),
        "final_deduction_digest": digest(deduction),
        "final_bound_over_10pow20": enclosure(cut),
        "final_bound_digest": digest(cut),
    }


def decoder_audit(radius):
    overlap, stay, root_stay, plus, cases = prior["physical_decoder_constraints"](radius)
    assert (overlap, stay, root_stay, plus, cases) == (
        F(8, 113), F(17, 25), F(85, 113), F(14, 113), 69
    )
    assert 2*plus + root_stay == 1 and stay*root_stay >= overlap
    assert 0 < A < radius < F(3, 125) < MASS

    vertices = [
        tuple(p + A*((k == i)-(k == j)) for k, p in enumerate((MASS, MASS, 1-2*MASS)))
        for i, j in permutations(range(3), 2)
    ]
    audited = 0
    for axes in ((1, 2), (3,), (4,), (), (5,), (6,)):
        for mask in product((False, True), repeat=len(axes)):
            weights = prior["projected_weights"](tuple(axis for axis, on in zip(axes, mask) if on))
            p = {cell: F(w, 125) for cell, w in weights.items()}
            for transfer in (None, *permutations(p, 2)):
                for q in vertices:
                    if transfer is None:
                        row = p
                    else:
                        i, j = transfer
                        row = {
                            k: q[0]*(k == i) + q[1]*(k == j)
                            + q[2]*(v-MASS*((k == i)+(k == j)))/(1-2*MASS)
                            for k, v in p.items()
                        }
                    assert sum(row.values()) == 1 and min(row.values()) > 0
                    assert sum(abs(row[k]-p[k]) for k in p)/2 <= A
                    audited += 1
    assert audited == 414
    return overlap, root_stay, plus, audited


def singleton_keys():
    # check_anchor(False) authenticates the entire policy source before this check.
    source = (HERE / (PREFIX + "r127-absolute-policy.cpp")).read_text()
    flips = tuple(map(int, re.search(r"flips\{([0-9, ]+)\}", source)[1].split(",")))
    assert flips == (0, 5, 10, 15, 28, 25, 22, 19)
    keys = []
    for axis in (0, 1):
        swap = axis == 0
        support = 1 << (1 if swap else 0)
        masks = [min((mask ^ flip) & support for flip in flips) for mask in (0, support)]
        assert masks[0] == masks[1] == 0
        keys.append({"axis": axis, "swap": swap, "orbit_masks": masks})
    return keys


def early_cut(units, signed):
    overlap, root_stay, plus, audited = decoder_audit(F(units, GRID))
    cache = {(i, j): signed(i, j) for i, j in product(range(33), repeat=2)}

    def pair(left, right, n):
        assert len(left) == len(right) and n > 61
        li, lj = left.count("1"), left.count("2")
        ri, rj = right.count("1"), right.count("2")
        charge = 0
        for i, j in product(range(31), repeat=2):
            e, f = cache[i+li, j+lj], cache[i+ri, j+rj]
            if min(e, f) < 0 < max(e, f):
                charge += comb(n-1, i)*comb(n-1-i, j)*min(abs(e), abs(f))
        return F(charge, DUAL_GRID*DEN_H)

    comparisons = (("1", "3"), ("2", "3"), ("13", "33"), ("23", "33"),
                   ("11", "13"), ("12", "13"), ("21", "23"), ("22", "23"))
    partial = F(0)
    leaves, rounds = [], []
    for k in range(4):
        g = [overlap*root_stay**k*pair(x, y, H-k-len(x)) for x, y in comparisons]
        shared = min(g[2:4])
        stop = min(*g[:2], shared)
        proceed = min(g[4:6])+min(g[6:8])+2*plus*shared
        rounds.append({"stop": enclosure(stop), "proceed": enclosure(proceed)})
        leaves.append(partial+stop)
        partial += proceed
    leaves.append(partial)
    deduction = min(leaves)
    return {
        "source_vertices_projected_decoder_checks": audited,
        "round_enclosures_over_10pow20": rounds,
        "leaf_floors_over_10pow20": [enclosure(x)[0] for x in leaves],
        "early_deduction_over_10pow20": enclosure(deduction),
        "early_deduction_digest": digest(deduction),
    }


def tail(table):
    # Count by total non-neutral symbols k, then number of 1s.
    weights = (
        comb(H, k) * comb(k, i) * atom(table, i, k-i)
        for k in range(H+1) for i in range((k+8)//2, k+1)
    )
    return F(sum(weights), DEN_H)


def witness(tested):
    t0, ta, tr = map(tail, (nominal, anchor, powers(F(TEST, GRID))))
    assert ta > t0
    step = (B-L)/(ta-t0)
    constant = L-step*t0
    assert 0 < constant < constant+step < 1
    assert constant > F(17, 25)**H/2
    assert constant+step*t0 == L and constant+step*ta == B
    risk = constant+step*tr
    assert risk > LIMIT
    assert tested["witness_boundary_cells"] == 273
    assert tested["witness_boundary_cells_moved"] == 0
    slack = tested["final_bound_over_10pow20"][0] - enclosure(risk)[1]
    assert slack >= tested["early_deduction_over_10pow20"][1]
    return {
        "ordered_test_step_at_1_minus_2": 7,
        "constant_over_10pow20": enclosure(constant),
        "step_over_10pow20": enclosure(step),
        "risk_over_10pow20": enclosure(risk),
        "risk_digest": digest(risk),
        "adaptive_anchor_expectation_for_chosen_cut": str(B),
        "residual_slack_lower_over_10pow20": slack,
    }


def main():
    prior["check_anchor"](False)
    assert (H, A, B, L, MASS, OLD) == (
        279, F(1691633, 34359738368), F(54975535127, 2**40),
        F(4958642471569, 10**14), F(6, 125), 4923797567
    )
    assert F(0) < L < B < LIMIT < NOMINAL_278
    assert NOMINAL_278 == F(2276575517214829069, 45515100937101770752)
    born = prior["born_row_checks"]()
    keys = singleton_keys()
    rows = {}
    for units in (OLD+1, NEW, TEST, 5_000_000_000):
        lm, mm, signed = residual_at(units)
        row = final_cut(lm, mm, signed)
        row["raw_radius"] = str(F(units, GRID))
        assert row["active_1_to_2_cells"] == 267
        if units in (NEW, TEST):
            row.update(early_cut(units, signed))
            upper = row["final_bound_over_10pow20"][1] - row["early_deduction_over_10pow20"][0]
            row["combined_risk_upper_over_10pow20"] = upper
            row["threshold_margin_over_10pow20"] = OUT_GRID//20-upper
        rows[str(units)] = row
    assert rows[str(OLD+1)]["final_bound_over_10pow20"][1] < OUT_GRID//20
    assert rows[str(NEW)]["final_bound_over_10pow20"][0] > OUT_GRID//20
    assert rows[str(NEW)]["combined_risk_upper_over_10pow20"] == 4999999999998833988
    assert rows[str(NEW)]["threshold_margin_over_10pow20"] == 1166012
    assert rows[str(TEST)]["combined_risk_upper_over_10pow20"] == 5000000845595555203
    assert rows[str(TEST)]["threshold_margin_over_10pow20"] == -845595555203
    assert rows["5000000000"]["one_R131_prefix_gain_over_10pow20"][0] == 45480384
    assert rows["5000000000"]["final_deduction_over_10pow20"][0] == 2803746966
    obstruction = witness(rows[str(TEST)])
    assert obstruction["risk_over_10pow20"][0] == 5000000828310524561
    assert obstruction["residual_slack_lower_over_10pow20"] == 17287596317
    print(json.dumps({
        "born_rows_raw_cells_projection_masks": born,
        "shared_singleton_keys": keys,
        "anchor_radius": str(A),
        "anchor_risk_upper": str(B),
        "nominal_capped_lower": str(L),
        "nominal_278_full_record_lower": str(NOMINAL_278),
        "family_cardinality": "6^39060",
        "rounding_denominator": OUT_GRID,
        "rows": rows,
        "relaxation_witness": obstruction,
    }, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    main()
