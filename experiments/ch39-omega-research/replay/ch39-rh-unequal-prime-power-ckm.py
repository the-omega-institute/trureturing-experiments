#!/usr/bin/env python3
"""Rational exclusion of shared unequal strides in the two-prime CKM Gram model."""

import json
from fractions import Fraction as Q
from itertools import product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path

previous = run_path(str(Path(__file__).with_name("ch39-rh-prime-power-ckm.py")))
open_bounds = previous["open_bounds"]
require = previous["require"]
sin_cos = previous["sin_cos"]
strict_lower = previous["strict_lower"]

RATIO_GRID = 1000
GAP_GRID = 1000000
CP_GRID = 1000


def target_bounds(rho, gu, gc, gt, outer_modulus_lower):
    """Enclose the target outer modulus and signed CP readout, normalized by gc."""
    (s12, c12), (s23, c23), (s13, c13), (sd, _) = (
        sin_cos(bounds) for bounds in previous["ANGLE_BOX"]
    )
    outer_modulus_upper = (
        s13[1] * c23[1] * c13[1]
        + rho[1] * s12[1] * c13[1] *
        (c12[1] * s23[1] + s12[1] * c23[1] * s13[1])
    )
    j_lower = prod(bounds[0] for bounds in (s12, c12, s23, c23, s13, sd)) * c13[0]**2
    j_upper = prod(bounds[1] for bounds in (s12, c12, s23, c23, s13, sd)) * c13[1]**2
    require(0 < rho[0] <= rho[1] < Q(1, 2), "rho(1-rho) is increasing")
    cp_magnitude_lower = j_lower * rho[0] * (1 - rho[0]) / gc[1]**3
    cp_magnitude_upper = j_upper * rho[1] * (1 - rho[1]) / gc[0]**3
    return (
        (gt[0] / gc[1], gt[1] / gc[0]),
        (gc[0] / gu[1], gc[1] / gu[0]),
        (outer_modulus_lower / gc[1], outer_modulus_upper / gc[0]),
        (-cp_magnitude_upper, -cp_magnitude_lower),
    )


def sqrt_bounds(radicand):
    scaled = radicand * GAP_GRID**2
    lower = isqrt(scaled.numerator // scaled.denominator)
    upper = lower if lower**2 == scaled else lower + 1
    return Q(lower, GAP_GRID), Q(upper, GAP_GRID)


def outer_model_bounds(a, b, t_low, t_high):
    """Triangle and reverse triangle bounds for |B02| / B11."""
    p2_low, p2_high = sqrt_bounds(Q(2)**(a - b))
    p3_low, p3_high = sqrt_bounds(Q(3)**(a - b))
    lo = max(Q(0), t_low * p2_low - (1 - t_low) * p3_high,
             (1 - t_high) * p3_low - t_high * p2_high)
    hi = max(t * p2_high + (1 - t) * p3_high for t in (t_low, t_high))
    return lo, hi


def screen(rho):
    gu, gc, gt, outer_lower = previous["diagonal_and_outer_entry"](rho)
    A, C, target_outer, target_cp = target_bounds(rho, gu, gc, gt, outer_lower)
    require(3**5 < A[0] <= A[1] < 2**9 and 3**3 < C[0] <= C[1] < 2**7,
            "exhaustive stride windows a in 6..8 and b in 4..6")
    rows = {}
    diagonal_survivors = []
    diagonal_gaps = []
    outer_gaps = []
    for a, b in product(range(6, 9), range(4, 7)):
        require(2**a < A[0] <= A[1] < 3**a, "A box already implies 0 < t < 1")
        t_low = (3**a - A[1]) / (3**a - 2**a)
        t_high = (3**a - A[0]) / (3**a - 2**a)
        inverse_base = Q(1, 3**b)
        inverse_slope = Q(1, 2**b) - inverse_base

        # The model C decreases in t. Equality with a closed endpoint must survive.
        model_c = (1 / (inverse_base + inverse_slope * t_high),
                   1 / (inverse_base + inverse_slope * t_low))
        c_gap = max(C[0] - model_c[1], model_c[0] - C[1])
        row = {"model_C_open_1e-3": open_bounds(*model_c, RATIO_GRID)}
        rows[f"{a},{b}"] = row
        if c_gap > 0:
            diagonal_gaps.append(c_gap)
            row["excluded_by"] = "diagonal_C"
            row["gap_lower_1e-6"] = strict_lower(c_gap, GAP_GRID)
            continue

        diagonal_survivors.append((a, b))
        t_low = max(t_low, (1 / C[1] - inverse_base) / inverse_slope)
        t_high = min(t_high, (1 / C[0] - inverse_base) / inverse_slope)
        require(t_low <= t_high, "closed diagonal overlap")
        model_outer = outer_model_bounds(a, b, t_low, t_high)
        outer_gap = max(target_outer[0] - model_outer[1], model_outer[0] - target_outer[1])
        require(outer_gap > 0, f"stride {(a, b)} must fail the outer modulus")
        outer_gaps.append(outer_gap)
        row.update({
            "joint_diagonal_t_open_1e-6": open_bounds(t_low, t_high, GAP_GRID),
            "model_outer_over_middle_open_1e-6": open_bounds(*model_outer, GAP_GRID),
            "excluded_by": "outer_modulus",
            "gap_lower_1e-6": strict_lower(outer_gap, GAP_GRID),
        })

    require(diagonal_survivors == [(6, 5), (8, 6)], "two diagonal rectangle overlaps")
    return {
        "rho": list(map(str, rho)),
        "A_open_1e-3": open_bounds(*A, RATIO_GRID),
        "C_open_1e-3": open_bounds(*C, RATIO_GRID),
        "outer_over_middle_open_1e-6": open_bounds(*target_outer, GAP_GRID),
        "signed_cp_over_middle_cubed_open_1e-3": open_bounds(*target_cp, CP_GRID),
        "diagonal_survivors": diagonal_survivors,
        "nearest_diagonal_gap_lower_1e-6": strict_lower(min(diagonal_gaps), GAP_GRID),
        "nearest_outer_gap_lower_1e-6": strict_lower(min(outer_gaps), GAP_GRID),
        "strides": rows,
    }


if __name__ == "__main__":
    _, table_rho = previous["mass_bounds"]()
    print(json.dumps({
        "calibrated_rho": screen(previous["MODEL_RHO"]),
        "table_2_yukawa_rho": screen(table_rho),
    }, indent=2))
