#!/usr/bin/env python3
"""Replay the rational coherence bounds for the 1 TeV CKM boxes."""

import json
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path


prior = run_path(str(Path(__file__).with_name("ch39-rh-prime-power-ckm.py")))
require = prior["require"]
ANGLE_BOX = prior["ANGLE_BOX"]
MODEL_RHO = prior["MODEL_RHO"]
ROOT_GRID = 10**14
BOUND_GRID = 10**5


def sqrt_grid_floor(value):
    require(value > 0, "positive radicand")
    return isqrt(prior["floor_to_grid"](value, ROOT_GRID**2))


def dual_inputs(angles, rho, beta_max):
    (s12_l, s12_h), (c12_l, c12_h) = angles[0]
    (s23_l, s23_h), (c23_l, c23_h) = angles[1]
    (s13_l, s13_h), (c13_l, c13_h) = angles[2]
    _, (cos_l, cos_h) = angles[3]
    rho_l, rho_h = rho

    # H02 = a exp(i delta) - b, with a = x - rho*z, b = rho*y.
    x_l, x_h = s13_l*c23_l*c13_l, s13_h*c23_h*c13_h
    z_l, z_h = s12_l**2*x_l, s12_h**2*x_h
    y_l, y_h = s12_l*c13_l*c12_l*s23_l, s12_h*c13_h*c12_h*s23_h
    a_l, a_h = x_l-rho_h*z_h, x_h-rho_l*z_l
    b_l, b_h = rho_l*y_l, rho_h*y_h
    require(0 < a_l <= a_h and 0 < b_l <= b_h and 0 < cos_l <= cos_h,
            "positive factors for the phase products")
    outer_lower = Q(sqrt_grid_floor(a_l**2 + b_l**2 - 2*a_h*b_h*cos_h), ROOT_GRID)
    outer_upper = Q(sqrt_grid_floor(a_h**2 + b_h**2 - 2*a_l*b_l*cos_l)+1, ROOT_GRID)

    # adj(H)02 = -m exp(i delta) + n. The adjugate weights on
    # CKM columns (d,s,b) are the complementary eigenvalue products.
    m_l = rho_l*x_l-rho_h*(1+beta_max)*z_h
    m_h = (rho_h+beta_max)*x_h-rho_l*z_l
    n_l, n_h = b_l, (1+beta_max)*b_h
    require(0 < m_l <= m_h and 0 < n_l <= n_h, "positive adjugate factors")
    projection_lower = -m_h*a_h-n_h*b_h+(m_l*b_l+n_l*a_l)*cos_l
    weight_d = (rho_h+beta_max)*(1+beta_max)
    weight_s = beta_max*(1+beta_max)
    weight_b = beta_max*(rho_h+beta_max)
    cd_square_upper = ((s12_h*c23_h)**2 + (c12_h*s23_h*s13_h)**2
                       + 2*s12_h*c23_h*c12_h*s23_h*s13_h*cos_h)
    adj_middle_upper = weight_d*cd_square_upper + weight_s + weight_b*(s23_h*c13_h)**2

    cs_a_l, cs_a_h = c12_l*c23_l, c12_h*c23_h
    cs_b_l, cs_b_h = s12_l*s23_l*s13_l, s12_h*s23_h*s13_h
    cs_square_upper = cs_a_h**2 + cs_b_h**2 - 2*cs_a_l*cs_b_l*cos_l
    middle_upper = (s23_h*c13_h)**2 + rho_h*cs_square_upper + beta_max
    gap_lower = outer_lower - middle_upper
    projection = min(projection_lower/outer_lower, projection_lower/outer_upper)
    second_lower = projection-adj_middle_upper/4
    determinant_upper = beta_max*weight_d/4
    require(gap_lower > 0, "positive trace of the dual witness")
    return gap_lower, second_lower, determinant_upper


def certify(rho, beta_max, dual, angle_cells):
    gu, gc, gt, outer_lower = prior["diagonal_and_outer_entry"](rho)
    middle_upper = gc[1] + beta_max
    product_upper = (gu[1]+beta_max)*(gt[1]+beta_max)
    root_upper = Q(sqrt_grid_floor(product_upper)+1, ROOT_GRID)
    elementary = (outer_lower-middle_upper)/(outer_lower+root_upper)
    elementary = Q(prior["strict_lower"](elementary, BOUND_GRID), BOUND_GRID)
    curvature = Q(prior["strict_lower"](outer_lower/middle_upper, BOUND_GRID), BOUND_GRID)
    require(Q(14, 100) < elementary < dual < Q(1, 3), "ordered coherence bounds")
    require(curvature > 1, "incoherent geometric row curvature")

    t = (1+1/dual)/2
    rho_cells = closed_cells(rho, 4)
    margins = []
    for cell in angle_cells:
        for rho_cell in rho_cells:
            gap, second, determinant = dual_inputs(cell, rho_cell, beta_max)
            margin = t*(t-1)*gap**2+second-determinant/(t*gap)
            require(margin > 0, "strict trace-norm bound on every closed cell")
            margins.append(margin)

    margin_grid = 10**15
    margin_numerator = prior["strict_lower"](min(margins), margin_grid)
    require(margin_numerator > 0, "positive published characteristic margin")
    return {
        "rho_closed": list(map(str, rho)),
        "beta_upper_closed": str(beta_max),
        "strict_elementary_eta_lower": str(elementary),
        "strict_dual_eta_lower": str(dual),
        "strict_incoherent_row_curvature_lower_order_t_c_u": str(curvature),
        "closed_angular_cells": len(angle_cells),
        "closed_angle_rho_cells": len(margins),
        "strict_characteristic_margin_lower": str(Q(margin_numerator, margin_grid)),
    }


def closed_cells(box, count):
    low, high = map(Q, box)
    cuts = [low+(high-low)*i/count for i in range(count+1)]
    return list(zip(cuts, cuts[1:]))


def main():
    light, table_rho = prior["mass_bounds"]()
    sin_cos = prior["sin_cos"]
    angle12, _, _, delta = map(sin_cos, ANGLE_BOX)
    angle23_cells = [sin_cos(box) for box in closed_cells(ANGLE_BOX[1], 8)]
    angle13_cells = [sin_cos(box) for box in closed_cells(ANGLE_BOX[2], 8)]
    cells = [(angle12, angle23, angle13, delta)
             for angle23 in angle23_cells for angle13 in angle13_cells]
    print(json.dumps({
        "ckm_angle_box": ANGLE_BOX,
        "table_yukawa_box": prior["YUKAWA_BOX"],
        "calibration_beta_zero": certify(MODEL_RHO, Q(0), Q("0.304"), cells),
        "calibration_beta_capped": certify(MODEL_RHO, light, Q("0.296"), cells),
        "table_beta_zero": certify(table_rho, Q(0), Q("0.317"), cells),
        "table_beta_capped": certify(table_rho, light, Q("0.309"), cells),
    }, indent=2))


if __name__ == "__main__":
    main()
