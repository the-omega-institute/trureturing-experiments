#!/usr/bin/env python3
"""Replay the exact three-outcome continuation of the frozen R115 policy."""
import json
from fractions import Fraction
from hashlib import sha256
from math import comb, lcm
from pathlib import Path
from runpy import run_path

F = Fraction
SHOTS = 279
GRID = 10**14
MIN_MASS = F(6, 125)
ANCHOR = 4_922_400_000
ANCHOR_UPPER = F(4_999_993_124_419, GRID)
NOMINAL_LOWER = F(4_958_642_471_569, GRID)
NOMINAL_278 = F(2276575517214829069, 45515100937101770752)
LIMIT = F(1, 20)
INCUMBENT = 4_923_209_900
ENDPOINT = 4_923_212_989
TIED = ((19, 10), (7, 20))


def powers(radius):
    m = MIN_MASS * GRID
    assert m.denominator == 1 and 0 <= radius < m
    base = (int(m) + radius, int(m) - radius, GRID - 2 * int(m))
    assert sum(base) == GRID
    return [[weight**k for k in range(SHOTS + 1)] for weight in base]


def sequence_weight(table, i, j):
    return table[0][i] * table[1][j] * table[2][SHOTS - i - j]


def count_weight(table, i, j):
    return comb(SHOTS, i) * comb(SHOTS - i, j) * sequence_weight(table, i, j)


def floor(value, digits):
    scaled = value * 10**digits
    return scaled.numerator // scaled.denominator


def digest_fraction(value):
    return sha256(str(value).encode()).hexdigest()


def solve(radius):
    tables = tuple(map(powers, (0, ANCHOR, radius)))
    denom = GRID**SHOTS
    (n1, a1, r1), (n2, a2, r2) = (
        tuple(sequence_weight(t, *pair) for t in tables) for pair in TIED
    )
    mu = F(r1 * a2 - r2 * a1, n2 * a1 - n1 * a2)
    lam = (r1 + mu * n1) / a1
    assert mu >= 0 and lam >= 0
    common = lcm(lam.denominator, mu.denominator)
    lam_int, mu_int = int(lam * common), int(mu * common)

    n_pos = a_pos = r_pos = 0
    positive_residual = 0
    totals = [0, 0, 0]
    count = 0
    tied = []
    for i in range(SHOTS + 1):
        for j in range(SHOTS + 1 - i):
            multiplicity = comb(SHOTS, i) * comb(SHOTS - i, j)
            n, a, r = (multiplicity * sequence_weight(t, i, j) for t in tables)
            totals[0] += n
            totals[1] += a
            totals[2] += r
            residual = r * common - lam_int * a + mu_int * n
            if residual > 0:
                n_pos += n
                a_pos += a
                r_pos += r
                positive_residual += residual
                count += 1
            elif residual == 0:
                tied.append((i, j))
    assert totals == [denom] * 3
    assert set(tied) == set(TIED)
    upper = lam * ANCHOR_UPPER - mu * NOMINAL_LOWER + F(positive_residual, denom * common)

    # Construct a feasible test in the comparison experiment that attains the dual.
    (n1, a1, r1), (n2, a2, r2) = (
        tuple(count_weight(t, *pair) for t in tables) for pair in TIED
    )
    want_a = ANCHOR_UPPER * denom - a_pos
    want_n = NOMINAL_LOWER * denom - n_pos
    f1 = (want_a * n2 - want_n * a2) / (a1 * n2 - a2 * n1)
    f2 = (want_a - f1 * a1) / a2
    assert 0 <= f1 <= 1 and 0 <= f2 <= 1
    assert (a_pos + f1 * a1 + f2 * a2) / denom == ANCHOR_UPPER
    assert (n_pos + f1 * n1 + f2 * n2) / denom == NOMINAL_LOWER
    primal = (r_pos + f1 * r1 + f2 * r2) / denom
    assert primal == upper

    # Independent rational interval evaluation with much smaller dual coefficients.
    # The multipliers are rounded down and the positive parts are recomputed.
    dual_grid = 10**22
    simple_lam, simple_mu = floor(lam, 22), floor(mu, 22)
    check_sum = 0
    for i in range(SHOTS + 1):
        for j in range(SHOTS + 1 - i):
            n, a, r = (sequence_weight(t, i, j) for t in tables)
            residue = r * dual_grid - simple_lam * a + simple_mu * n
            if residue > 0:
                check_sum += comb(SHOTS, i) * comb(SHOTS - i, j) * residue
    check_upper = (simple_lam * ANCHOR_UPPER - simple_mu * NOMINAL_LOWER) / dual_grid
    check_upper += F(check_sum, denom * dual_grid)
    assert upper <= check_upper and floor(upper, 17) == floor(check_upper, 17)
    assert F(floor(upper, 17), 10**17) < upper

    row = {
        "radius": str(F(radius, GRID)),
        "radius_numerator_over_10^14": radius,
        "positive_count_cells": count,
        "tie_cells": list(TIED),
        "tie_test_fraction_floors_over_10^12": [floor(f1, 12), floor(f2, 12)],
        "dual_multipliers_numerators_over_10^22": [simple_lam, simple_mu],
        "relaxation_value_interval_numerators_over_10^17": [floor(upper, 17), floor(check_upper, 17) + 1],
        "exact_value_fraction_sha256": digest_fraction(upper),
        "strict_certificate": check_upper < LIMIT,
        "strict_relaxation_loss": primal > LIMIT,
    }
    return row, check_upper, primal


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    curvature = run_path(str(Path(__file__).with_name("flat-product-phase-switched-curvature.py")))
    curvature["native_sources"]()
    inherited = curvature["certificate"]()
    assert inherited["shots"] == SHOTS
    assert F(inherited["physical"]["minimum_nominal_projected_mass"]) == MIN_MASS
    assert F(inherited["anchor_radius_grid_numerator"], inherited["radius_grid"]) == F(ANCHOR, GRID)
    assert F(inherited["anchor_upper_grid_numerator"], inherited["risk_grid"]) == ANCHOR_UPPER
    assert F(inherited["nominal_lower_grid_numerator"], inherited["risk_grid"]) == NOMINAL_LOWER
    assert F(inherited["full_record_278_lower"]) == NOMINAL_278
    assert F(inherited["endpoints"][0]["radius_grid_numerator"], inherited["radius_grid"]) == F(INCUMBENT, GRID)

    assert ANCHOR < INCUMBENT < ENDPOINT < 5_278_870_000
    assert 0 < NOMINAL_LOWER < ANCHOR_UPPER < LIMIT < NOMINAL_278
    rows = []
    for radius in (ENDPOINT, ENDPOINT + 1):
        row, upper, primal = solve(radius)
        if radius == ENDPOINT:
            assert upper < F(4_999_999_999_993, GRID) < LIMIT
        else:
            assert primal > LIMIT
        rows.append(row)
    print(json.dumps({
        "shots": SHOTS,
        "count_cells_per_endpoint": comb(SHOTS + 2, 2),
        "minimum_nominal_projected_mass": str(MIN_MASS),
        "anchor_radius": str(F(ANCHOR, GRID)),
        "anchor_risk_upper": str(ANCHOR_UPPER),
        "nominal_policy_risk_lower": str(NOMINAL_LOWER),
        "nominal_full_record_278_risk_lower": str(NOMINAL_278),
        "risk_limit": str(LIMIT),
        "endpoint_risk_upper": str(F(4_999_999_999_993, GRID)),
        "endpoint_margin_at_least": str(F(7, GRID)),
        "endpoints": rows
    }, indent=2))


if __name__ == "__main__":
    main()
