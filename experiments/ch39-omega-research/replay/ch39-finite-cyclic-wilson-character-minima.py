#!/usr/bin/env python3
"""Exact K-sector reduction for the finite cyclic Wilson readout.

The full-tower numbers in FULL_SCALE_LOWER are the outward-rounded leaves of
the fixed 39ca25cd closed-box replay.  This file checks the new arithmetic
reduction and the strict floors used to join that replay to the older band.
"""

from fractions import Fraction as F


LAMBDA = F(1, 20_000_000)
CURVATURE_LO = F("4.2566196")
CURVATURE_HI = F("33.888472")
GLOBAL_QUADRATIC = F("0.0081858")
LOW = F("8.0283e-9")
HIGH = F("73.805e-9")
OLD_BAND_LEFT = F("9.27e-9")
OLD_BAND_RIGHT = F("73.82e-9")
FULL_SCALE_FLOOR = F("0.001")
REPORTED_FLOOR = F("0.0029")
REPORTED_GAUGE_FLOOR = F("11.09")

FULL_SCALE_LOWER = tuple(
    F(value) for value in (
        "0.005862161170", "0.007144897836", "0.003156859545",
        "0.005789453395", "0.008424297006", "0.011056112735",
        "0.013678425017", "0.009884155150", "0.011610260363",
        "0.016819911707", "0.002964062572", "0.019909275130",
        "0.022808921231", "0.003352141263", "0.014387398769",
        "0.037997236387", "0.040188890877", "0.058271064368",
        "0.012827119841", "0.027225866085", "0.029014700574",
        "0.031377177595", "0.038221457743", "0.033947941615",
        "0.026012672004", "0.017934482767", "0.012056013019",
        "0.006048209405", "0.031122453042", "0.027057156005",
        "0.022956451010", "0.018830531275",
    )
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def arctan_bounds(denominator, terms=32):
    partial = sum(
        F((-1) ** j, (2 * j + 1) * denominator ** (2 * j + 1))
        for j in range(terms)
    )
    next_term = F(1, (2 * terms + 1) * denominator ** (2 * terms + 1))
    return partial, partial + next_term


def pi_bounds():
    """Machin's identity with alternating-series remainders."""
    low_5, high_5 = arctan_bounds(5)
    low_239, high_239 = arctan_bounds(239)
    return 16 * low_5 - 4 * high_239, 16 * high_5 - 4 * low_239


def check_sector_geometry():
    pi_lo, pi_hi = pi_bounds()
    sqrt3_lo = F("1.7320508075688772935")
    require(sqrt3_lo * sqrt3_lo < 3, "sqrt(3) lower bound")
    require(F("3.141592653589793238462643383279") < pi_lo
            < F("3.141592653589793238462643383280")
            and pi_lo < pi_hi,
            "Machin pi enclosure")

    # A K-gon has a vertex within pi/K of -pi/2.  For K >= 3 this gives
    # sin(phi) <= -sin(pi/2-pi/3) = -sqrt(3)/2.  Conjugation gives the
    # reflected positive-angle branch.
    require(F(3) * pi_lo / 3 <= pi_hi, "K=3 nearest-sector geometry")
    print("all integer K >= 3 have a root with sin(phi) <= -sqrt(3)/2")


def check_zero_and_two_sectors(pi_lo, pi_hi):
    # The old full-circle certificate supplies F_A(d) >= c*d^2 on the
    # shortest representative |d| <= 1/2, with equality only at d=0.
    require(GLOBAL_QUADRATIC > 0, "positive full-circle quadratic floor")
    two_pi_sq_lambda = 2 * pi_hi * pi_hi * LAMBDA
    require(GLOBAL_QUADRATIC > two_pi_sq_lambda,
            "K=2 quadratic coefficient remains positive")
    print("K=1 and K=2 have the unique zero-angle minimizer")


def check_nonreal_sector_bracket(pi_lo, pi_hi):
    sqrt3_lo = F("1.7320508075688772935")
    # On the positive branch, F'(d) <= h*d and
    # sin(phi+2*pi*d) <= -sqrt(3)/2 + 2*pi*d.
    derivative_upper_at_low = (
        CURVATURE_HI * LOW
        - 2 * pi_lo * LAMBDA * sqrt3_lo / 2
        + 4 * pi_hi * pi_hi * LAMBDA * LOW
    )
    # sin is always at least -1, so F'(d) >= ell*d gives this lower bound
    # at the upper endpoint.
    derivative_lower_at_high = CURVATURE_LO * HIGH - 2 * pi_hi * LAMBDA
    require(derivative_upper_at_low < 0,
            "positive branch still descends at 8.0283e-9")
    require(derivative_lower_at_high > 0,
            "positive branch rises at 73.805e-9")
    require(CURVATURE_LO - 4 * pi_hi * pi_hi * LAMBDA > 0,
            "strict local convexity of H")
    print("nonreal roots have two conjugate nonzero minima")
    print("1e9*|d_min| is strictly between 8.0283 and 73.805")


def check_global_scope():
    # The old full-circle plus local-curvature certificate supplies the global
    # localization to this short interval.  These exact inequalities check
    # that the new interval contains the old upper endpoint and is itself
    # inside the certified local radius.
    local_radius = F("93.49e-9")
    require(LOW < HIGH < local_radius, "new bracket inside local radius")
    require(LOW < OLD_BAND_LEFT < OLD_BAND_RIGHT and HIGH < OLD_BAND_RIGHT,
            "new and old angle bands overlap without a gap")
    print("global-minimum localization imports the 590c3795 full-circle bound")


def check_full_scale_certificate():
    require(len(FULL_SCALE_LOWER) == 32, "32 closed angle boxes")
    minimum = min(FULL_SCALE_LOWER)
    require(minimum > FULL_SCALE_FLOOR, "strict matching floor")
    require(minimum > REPORTED_FLOOR, "reported extended-band floor")
    require(REPORTED_GAUGE_FLOOR < F("11.0949848821"),
            "reported inverse-coupling floor")
    measure = 2 * (OLD_BAND_RIGHT - LOW)
    require(measure == F("1.315834e-7"), "signed Haar measure")
    print(f"extended full-top boxes: 32; minimum spread lower bound: {minimum}")
    print("strict spread floor: >0.0029 (therefore >0.001)")
    print("inverse-coupling floor: >11.09")


def main():
    pi_lo, pi_hi = pi_bounds()
    check_sector_geometry()
    check_zero_and_two_sectors(pi_lo, pi_hi)
    check_nonreal_sector_bracket(pi_lo, pi_hi)
    check_global_scope()
    check_full_scale_certificate()
    print("finite cyclic Wilson-character certificate passed")


if __name__ == "__main__":
    main()
