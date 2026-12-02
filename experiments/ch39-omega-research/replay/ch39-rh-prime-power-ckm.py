#!/usr/bin/env python3
"""Exact rational bounds for the three-row critical-line prime-power Gram test."""

import json
from fractions import Fraction as Q
from math import factorial, isqrt


# Antusch, Hinze and Saad, arXiv:2510.01312v2, Table 2, 1 TeV.
ANGLE_BOX = (
    ("0.22622", "0.22786"),
    ("0.04233", "0.04317"),
    ("0.00369", "0.00385"),
    ("1.116", "1.162"),
)
YUKAWA_BOX = (
    ("0.0000133", "0.0000137"),
    ("0.000265", "0.000271"),
    ("0.01392", "0.01410"),
)
MODEL_RHO = (Q("0.000396"), Q("0.000404"))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def taylor(x, first_degree, last_term):
    return sum((-1)**j * x**(first_degree + 2*j) / factorial(first_degree + 2*j)
               for j in range(last_term + 1))


def sin_cos(bounds):
    low, high = map(Q, bounds)
    require(0 < low <= high < Q(6, 5), "angles in the monotone first quadrant")
    # Through negative terms for lower bounds and positive terms for upper bounds.
    return ((taylor(low, 1, 3), taylor(high, 1, 4)),
            (taylor(high, 0, 5), taylor(low, 0, 6)))


def mass_bounds():
    (d_low, d_high), (s_low, s_high), (b_low, b_high) = (
        tuple(map(Q, pair)) for pair in YUKAWA_BOX
    )
    require(0 < d_low < d_high < s_low < s_high < b_low < b_high,
            "strictly ordered down-type Yukawa inputs")
    light = d_high**2 / (b_low**2 - d_high**2)
    rho = ((s_low**2 - d_high**2) / (b_high**2 - d_high**2),
           (s_high**2 - d_low**2) / (b_low**2 - d_low**2))
    require(light == Q(18769, 19376621231), "lightest mass-square / diameter")
    require(rho[1] < MODEL_RHO[0], "distinct table and calibration mass-ratio boxes")
    return light, rho


def diagonal_and_outer_entry(rho):
    (s12_l, s12_h), (c12_l, c12_h) = sin_cos(ANGLE_BOX[0])
    (s23_l, s23_h), (c23_l, c23_h) = sin_cos(ANGLE_BOX[1])
    (s13_l, s13_h), (c13_l, c13_h) = sin_cos(ANGLE_BOX[2])
    _, (cd_l, cd_h) = sin_cos(ANGLE_BOX[3])
    rho_l, rho_h = rho

    # V_cs = a - b exp(i delta), V_ts = -c - d exp(i delta), all a,b,c,d > 0.
    a_l, a_h = c12_l * c23_l, c12_h * c23_h
    b_l, b_h = s12_l * s23_l * s13_l, s12_h * s23_h * s13_h
    c_l, c_h = c12_l * s23_l, c12_h * s23_h
    d_l, d_h = s12_l * c23_l * s13_l, s12_h * c23_h * s13_h
    vs_c_l = a_l**2 + b_l**2 - 2*a_h*b_h*cd_h
    vs_c_h = a_h**2 + b_h**2 - 2*a_l*b_l*cd_l
    vs_t_l = c_l**2 + d_l**2 + 2*c_l*d_l*cd_l
    vs_t_h = c_h**2 + d_h**2 + 2*c_h*d_h*cd_h
    require(0 < cd_l < cd_h and 0 < vs_c_l, "signs for interval products")

    gu = (s13_l**2 + rho_l*(s12_l*c13_l)**2,
          s13_h**2 + rho_h*(s12_h*c13_h)**2)
    gc = ((s23_l*c13_l)**2 + rho_l*vs_c_l,
          (s23_h*c13_h)**2 + rho_h*vs_c_h)
    gt = ((c23_l*c13_l)**2 + rho_l*vs_t_l,
          (c23_h*c13_h)**2 + rho_h*vs_t_h)
    gut_l = s13_l*c23_l*c13_l - rho_h*s12_h*c13_h*(c_h + d_h)
    require(0 < gu[0] <= gu[1] < gc[0] <= gc[1] < gt[0] <= gt[1],
            "strict diagonal order on the closed box")
    return gu, gc, gt, gut_l


def floor_to_grid(value, denominator):
    return (value.numerator * denominator) // value.denominator


def strict_lower(value, denominator):
    return -floor_to_grid(-value, denominator) - 1


def open_bounds(low, high, denominator):
    return [strict_lower(low, denominator), floor_to_grid(high, denominator) + 1]


def first_prime_above(bound):
    return next(number for number in range(bound + 1, 2*bound + 2)
                if all(number % divisor for divisor in range(2, isqrt(number) + 1)))


def certify(rho, beta_max):
    gu, gc, gt, gut_l = diagonal_and_outer_entry(rho)

    # A common shift moves each ratio of descending positive entries towards 1.
    ratios = (((gt[0] + beta_max)/(gu[1] + beta_max), gt[1]/gu[0]),
              ((gt[0] + beta_max)/(gc[1] + beta_max), gt[1]/gc[0]),
              ((gc[0] + beta_max)/(gu[1] + beta_max), gc[1]/gu[0]))
    require(ratios[1][0] > ratios[2][1], "log-convex diagonal ratio ordering")
    margin = gut_l - (gc[1] + beta_max)
    require(margin > Q("0.0014"), "outer-entry obstruction for every equal stride")

    grid = 1000
    prime_lower_bound = first_prime_above(floor_to_grid(ratios[1][0], 1))
    require(3**5 < ratios[1][0] < 3**6, "two-prime necessary stride at least six")
    require(ratios[2][1] < 2**7, "two-prime necessary stride at most six")
    # At stride six, m2/m1 = (793 - m0/m1)/46656 for the two fixed nodes.
    require(ratios[1][0] > 444 and Q(793 - 444, 46656) < Q(1, 133)
            and ratios[2][1] < 71 < 133, "stride six also fails the diagonal recurrence")
    return {
        "diagonal_ratio_order": ["tt/uu", "tt/cc", "cc/uu"],
        "strict_ratio_endpoint_denominator": grid,
        "strict_ratio_endpoint_numerators": [open_bounds(lo, hi, grid) for lo, hi in ratios],
        "strict_outer_modulus_lower_1e-8": strict_lower(gut_l, 10**8),
        "strict_middle_upper_1e-8": floor_to_grid(gc[1] + beta_max, 10**8) + 1,
        "consecutive_largest_prime_lower_bound": prime_lower_bound,
        "two_prime_adjacent_ratio_stride_window": [6, 6],
        "two_prime_stride_six_requires_middle_to_last_above": 133,
        "two_prime_all_equal_strides_excluded_by_diagonal": True,
        "arbitrary_prime_support_all_equal_strides_excluded_by_outer_entry": True,
    }, ratios


def main():
    light, table_rho = mass_bounds()
    model, ratios = certify(MODEL_RHO, Q(0))
    require(ratios[0][0] > 27759 and ratios[0][0] > Q("166.61")**2,
            "whole-box diagonal and square-root bounds")
    model_shift, _ = certify(MODEL_RHO, light)
    table, _ = certify(table_rho, light)
    print(json.dumps({
        "model_rho_baseline_light": model,
        "model_rho_with_independent_table_baseline_cap": model_shift,
        "table_rho_and_table_baseline_cap": table,
        "table_rho": list(map(str, table_rho)),
        "table_light_mass_over_diameter_upper": str(light),
    }, indent=2))


if __name__ == "__main__":
    main()
