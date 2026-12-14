#!/usr/bin/env python3
"""Certify Pell tail strength slopes and conditional depth cutoffs."""
import argparse
import json
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run this certificate with assertions enabled")

arithmetic = run_path(str(Path(__file__).with_name("ch39-folded-pell-profile-curvature.py")))
I, J = arithmetic["Interval"], arithmetic["Jet"]
interval, jet = arithmetic["interval"], arithmetic["jet"]
cap, split = arithmetic["cap"], arithmetic["split"]
intersect, p_box = arithmetic["intersect"], arithmetic["p_box"]
SCALE = arithmetic["SCALE"]

M = arithmetic["TRACE_CAP"]
RADIAL = arithmetic["RADIAL_CAP"]
C_MIN, C_MAX = arithmetic["RETENTION"]
E = I.bounds((1 - C_MAX) / (1 + C_MAX), (1 - C_MIN) / (1 + C_MIN))
SOURCES = (cap(RADIAL), I.bounds(0, M), cap(M))
X_CAP = tuple(map(cap, (".23", ".018", ".005")))
DE_CAP = tuple(map(cap, ("3.7", ".6", ".5")))
R_IN_LIMIT = I.bounds(F(79, 100), F(61, 50))
R_OUT_LIMIT = I.bounds(F(5, 6), F(6, 5))
THRESHOLD = F(196, 25)
DECAY = F(7, 10)


def range_value(q):
    return [q.lo, q.hi]


def calculate(z, p, e, side):
    """Evaluate one row with jets in either input variable."""
    s, t, h = z
    if side:
        a = (1 - e) / (1 + e * t)
        d = (1 + side * e * h) / (1 + e * t)
        j = (e + t) / (1 + e * t)
        g = (e + side * h) / (1 + side * e * h)
        factor = (1 + side * e * h) / (1 - e)
    else:
        a = jet(1)
        d = (1 - e) / (1 + e)
        j, g = t, h
        factor = d
    mass = 1 - s.square()
    y = mass * p * d.square()
    z_total = mass * (a.square() + p * (d.square() - a.square()))
    outputs = (
        (1 - z_total) / (1 + z_total),
        (j.square() + g.square() * y) / (1 + z_total),
        (side or 1) * j * g,
    )
    return outputs, factor


def matched(z, p, dx, de, side):
    """Propagate the two first derivatives at matched output log ratio."""
    zero = interval(0)
    p_j = J(p, 2 * p * (1 - p), zero)
    zd_x = tuple(J(zj, dzj, zero) for zj, dzj in zip(z, dx))
    x_results, x_factor = calculate(zd_x, p_j, jet(E), side)
    ratio_x = 1 + x_factor.first / x_factor.value
    assert ratio_x.lo > 0
    new_dx = [v.first / ratio_x for v in x_results]

    zd_e = tuple(J(zj, dzj, zero) for zj, dzj in zip(z, de))
    e_results, e_factor = calculate(zd_e, jet(p), J(E, interval(1), zero), side)
    x_e = e_factor.first / e_factor.value
    new_de = [ed.first - xd * x_e for xd, ed in zip(new_dx, e_results)]
    return [v.value for v in e_results], new_dx, new_de, e_factor.value


def strength_certificate():
    bound = [[0, 0, 0] for _ in range(2)]
    for s in split(-RADIAL, RADIAL, 32):
        for p in split(F(0), F(1), 32):
            for side in (0, 1):
                z = [s, *SOURCES[1:]]
                _, _, de, _ = matched(z, p, X_CAP, DE_CAP, side)
                for j in range(3):
                    bound[side][j] = max(bound[side][j], de[j].abs_upper())
    side_factor = (1 + E * SOURCES[2]) / (1 - E)
    center_factor = (1 - E) / (1 + E)
    ratio_preimage = R_OUT_LIMIT / (center_factor * side_factor.square())
    assert R_IN_LIMIT.lo <= ratio_preimage.lo <= ratio_preimage.hi <= R_IN_LIMIT.hi

    for side, b in enumerate(bound):
        assert all(j < d.hi for j, d in zip(b, DE_CAP)), (side, b)

    score_slopes = []
    for s in split(-RADIAL, RADIAL, 64):
        for ratio in split(F("0.79"), F("1.22"), 64):
            z = [s, *SOURCES[1:]]
            dx, de = X_CAP, DE_CAP
            for side in (1, 0, -1):
                p = p_box(ratio)
                z, dx, de, multiplier = matched(z, p, dx, de, side)
                ratio = ratio * multiplier
                z = [intersect(value, domain) for value, domain in zip(z, SOURCES)]
                dx = [intersect(value, domain) for value, domain in zip(dx, X_CAP)]
                de = [intersect(value, domain) for value, domain in zip(de, DE_CAP)]
            if ratio.hi < R_OUT_LIMIT.lo or ratio.lo > R_OUT_LIMIT.hi:
                continue
            s, t, _ = z
            ds, dt, _ = de
            slope = -2 * s * ds / (1 - s.square()) - 2 * dt / (1 + t)
            score_slopes.append(slope)
    count = len(score_slopes)
    minimum = min(x.lo for x in score_slopes)
    maximum = max(x.hi for x in score_slopes)
    assert I.bounds("-0.43").hi < minimum <= maximum < I.bounds("-0.40").lo
    return {
        "grid_denominator": SCALE,
        "closed_input_ratio_cover": range_value(R_IN_LIMIT),
        "terminal_ratio_interval": range_value(R_OUT_LIMIT),
        "global_strength_derivative_caps_by_row": bound,
        "eligible_suffix_cells": count,
        "log_squared_score_derivative_in_e": range_value(I(minimum, maximum)),
    }


def strength_separation_bound(depth):
    """Upper-bound eta minus the tail threshold for a threshold word of depth at least three."""
    if type(depth) is not int or depth < 3:
        raise ValueError("depth must be an integer at least three")
    error = 5 * DECAY**depth
    assert error < THRESHOLD
    return 5 * error / (THRESHOLD - error)


def cutoff_certificate():
    cases = []
    for separation, depth in ((F(1, 10**16), 107), (F(1, 10**20), 133)):
        at_cutoff = strength_separation_bound(depth)
        before_cutoff = strength_separation_bound(depth - 1)
        assert at_cutoff < separation <= before_cutoff
        cases.append({
            "assumed_minimum_strength_separation": str(separation),
            "excluded_depth_inclusive": depth,
            "separation_bound_at_excluded_depth": str(at_cutoff),
            "separation_bound_at_previous_depth": str(before_cutoff),
        })
    return {"threshold_squared": str(THRESHOLD), "decay": str(DECAY), "conditional": cases}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cutoffs", action="store_true", help="check the conditional depth examples")
    args = parser.parse_args()
    result = cutoff_certificate() if args.cutoffs else strength_certificate()
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
