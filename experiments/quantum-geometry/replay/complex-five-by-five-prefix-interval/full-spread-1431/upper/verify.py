"""Exact scalar checks for the high-spread exclusion at trial 14.31."""

import json
from fractions import Fraction as Q
from math import comb, isqrt

if not __debug__:
    raise RuntimeError("Replay requires assertions")

TRIAL = Q(1431, 100)
A = 3 - TRIAL / 5
UPPER = 4 * A
LOWER = Q(".462057")
JOIN = Q(".487058")
MARGIN = Q(1, 10**7)


def budget(y):
    return Q(25, 24) * (UPPER**2 - y**2)


def s(y):
    return 1 - A - y


def reference(lower, upper):
    u = s(lower) / 2
    count_reserves = 1 - A - A / u, 1 + A - A / u
    assert 0 < u < Q(1, 2) and min(count_reserves) > 0
    assert s(upper) - u > 0
    return u, {
        "closed_y": [lower, upper],
        "reference_mark": u,
        "count_reserves": count_reserves,
        "R0_min": s(upper) - u,
    }


def bare_panel():
    u, row = reference(JOIN, UPPER)
    cost = 2 * u * (s(JOIN) - u)
    excess = cost - budget(JOIN)
    derivative = Q(25, 12) * JOIN - 2 * u
    assert derivative > 0 and excess == Q(3856117, 6000000000000) > MARGIN
    return dict(row, method="bare marked defect", budget_at_left=budget(JOIN),
                cost_at_left=cost, minimum_excess=excess, minimum_at_y=JOIN,
                excess_derivative_min=derivative)


def first_order_panel():
    u, row = reference(LOWER, JOIN)
    v = Q(1573, 12500)
    reciprocal = 6 * v**2 - budget(LOWER)
    assert 0 < v <= Q(9, 40) and reciprocal > 0
    cutoff = 2 + 3 / v
    floors = []
    for units in range(6):
        free = 5 - units
        entry = free / (cutoff - units)
        if units < 2:
            entry = max(entry, Q(2 - units, free - 1))
        squares = [Q(1)] * units + [entry] * free
        floors.append((sum(squares) - 2)**2 + 2 - sum(x**2 for x in squares))
    assert min(floors) == 6 * v**2

    k = 1 / (9 * (3 + 2 * v))
    P = (2 + k) * u
    J = 2 + k * (1 + 2 * u)
    G = 5 * k * u
    M = G / (2 * u)
    Rmax = budget(LOWER) / P
    fmax = (s(LOWER) - u) / 2
    L = G * Rmax * s(LOWER) / (2 * u**2)
    h_left, h_right = s(LOWER) + 2 * u, s(JOIN) + 2 * u
    assert s(LOWER) - u == u and 0 < Rmax < 1
    guards = {
        "H0_above_one_twice": s(JOIN) - fmax,
        "z_credit": P + M * (h_right - fmax) - L,
        "delta_credit": 2 * (1 - Rmax) / 3 - L - G,
        "f_credit": (J - M) * row["R0_min"] / 2 - M * h_left - G,
        "J_minus_M": J - M,
        "large_f_credit": J * row["R0_min"] / 4 - M * h_left,
        "side_spread_credit": Q(5, 6) - G * Rmax / (5 * LOWER * u),
    }
    assert all(value > 0 for value in guards.values())

    cost = (P + M * h_left) * u
    excess = cost - budget(LOWER)
    derivative = Q(25, 12) * LOWER - P - M * (h_left + u)
    assert Q(25, 12) + 2 * M > 0 and derivative > 0
    assert excess == Q(359921503897, 1463256000000000000) > MARGIN
    return dict(row, method="marked defect and first-order fourth minors",
                v=v, k=k, reciprocal_reserve=reciprocal, R_max=Rmax,
                guards=guards, budget_at_left=budget(LOWER), cost_at_left=cost,
                minimum_excess=excess, minimum_at_y=LOWER,
                excess_derivative_min=derivative)


def replay():
    assert A == Q(69, 500) and UPPER == Q(69, 125)
    assert 0 < LOWER < JOIN < UPPER
    assert min((n - 2) * (n - 3) for n in range(6)) == 0
    assert min(comb(n, 3) - (n - 2) for n in range(5)) == 0

    first, bare = first_order_panel(), bare_panel()
    assert first["closed_y"][1] == bare["closed_y"][0]
    assert MARGIN < first["minimum_excess"] < bare["minimum_excess"]
    # The same elementary comparisons on the packed scalar face.
    assert s(LOWER)**2 / 2 - budget(LOWER) < 0
    bare_previous = JOIN - Q(1, 10**6)
    bare_upper = s(bare_previous)**2 / 2 - budget(bare_previous)
    assert 0 < bare_upper < MARGIN
    first_previous = LOWER - Q(1, 10**6)
    square = budget(first_previous) / 6
    scale = 10**8
    v_floor = Q(isqrt((square * scale**2) // 1), scale)
    assert v_floor**2 <= square < (v_floor + Q(1, scale))**2
    k_upper = 1 / (9 * (3 + 2 * v_floor))
    first_upper = (2 + 11 * k_upper) * (s(first_previous) / 2)**2
    first_upper -= budget(first_previous)
    assert first_upper < 0
    return {
        "trial": TRIAL,
        "A": A,
        "physical_y": [Q(0), UPPER],
        "closed_y": [LOWER, UPPER],
        "closed_chain": [first["closed_y"], bare["closed_y"]],
        "minimum_excess": first["minimum_excess"],
        "minimum_at_y": LOWER,
        "strict_budget_excess_lower": MARGIN,
        "panels": [first, bare],
        "packed_scalar_controls": {
            "bare_previous_y": bare_previous,
            "bare_previous_optimized_excess": bare_upper,
            "first_order_previous_y": first_previous,
            "first_order_previous_optimized_excess_upper": first_upper,
        },
    }


if __name__ == "__main__":
    print(json.dumps(replay(), default=str, indent=2, sort_keys=True, allow_nan=False))
