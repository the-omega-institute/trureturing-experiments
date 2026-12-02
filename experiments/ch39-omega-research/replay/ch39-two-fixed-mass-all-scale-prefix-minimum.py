#!/usr/bin/env python3
"""Replay the actual zeta anchor, angular bounds, and matching-band cost gaps."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod

from flint import acb, arb, ctx

ORDINAL = 406099704
DIFFERENCE_LIFT = 1409036
HEIGHT_NUMERATORS = (2797364176415394123339, 2797364176415395433640)
HEIGHT_DENOMINATOR = 2**44
M_KK = 2 * 10**16
# (6Y, weak dimension, color dimension, multiplicity, body mass in GeV).
SCALARS = (
    (1, 2, 3, 10, 10**9),
    (-4, 1, 3, 9, 10**9),
    (2, 1, 3, 9, 10**9),
    (-3, 2, 1, 15, 10**9),
    (6, 1, 1, 9, 10**9),
    (1, 2, 3, 2, 0),
    (-4, 1, 3, 1, 0),
)
LOCAL_RADIUS = Fraction("93.49e-9")
CURVATURE_LO = Fraction("4.25661")
CURVATURE_HI = Fraction("33.88854")
GLOBAL_FLOOR = Fraction("0.0081858")  # 655776a7 / 66da8cc6
ANCHOR_CAP = Fraction("6.011e-10")
MINIMIZER_CAP = Fraction("1.70e-9")
GAUGE_CAP = Fraction("1.874e-9")  # c83764651
# In units of 10^-9 turns, with the first band extended by 54f3906d.
MATCHING_BANDS = (("93.325", "93.38"), ("93.38", "93.45"), ("93.45", "93.49"))
GAP_FLOORS = tuple(map(Fraction, ("2.96487e51", "2.96837e51", "2.97282e51")))


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def ball(value):
    rational = Fraction(value)
    return arb(rational.numerator) / rational.denominator


def hardy_sign(t):
    phase = acb(arb(1) / 4, t / 2).lgamma().imag - (t / 2) * arb.pi().log()
    z = (acb(0, phase).exp() * acb(arb(1) / 2, t).zeta()).real
    require(z > 0 or z < 0, f"indeterminate Hardy sign at {t}")
    return 1 if z > 0 else -1


def certify_anchor():
    left, right = (ball(Fraction(n, HEIGHT_DENOMINATOR)) for n in HEIGHT_NUMERATORS)
    require(left.is_exact() and right.is_exact(), "exact dyadic height endpoints")
    counts = (left.zeta_nzeros(), right.zeta_nzeros())
    require(all(n.is_exact() for n in counts) and counts == (ORDINAL - 1, ORDINAL),
            "total critical-strip counts")
    left_sign, right_sign = hardy_sign(left), hardy_sign(right)
    require(left_sign == -right_sign, "outer Hardy sign change")
    print(f"n={ORDINAL}, N={tuple(int(n.unique_fmpz()) for n in counts)}, Hardy signs=({left_sign:+d}, {right_sign:+d})", flush=True)
    for _ in range(30):
        midpoint = (left + right) / 2
        require(midpoint.is_exact(), "exact dyadic midpoint")
        if hardy_sign(midpoint) == left_sign:
            left = midpoint
        else:
            right = midpoint

    gamma = left.union(right)
    theta_244, theta_724, theta_804 = ((1 - ball(Fraction(s, 1734))).acos()
                                    for s in (244, 724, 804))
    first_clock = gamma * (theta_724 - theta_244) / (2 * arb.pi())
    lift = first_clock.floor().unique_fmpz()
    require(lift is not None, "unique first-clock lift")
    u = first_clock - int(lift)
    d = DIFFERENCE_LIFT - gamma * (theta_804 - theta_724) / (2 * arb.pi())
    require(ball("6.01062861e-10") < d < ball("6.01062865e-10"), "signed difference clock")
    require(abs(d) < ball(ANCHOR_CAP) < ball("0.5"), "nearest integer for difference clock")
    print(f"k={DIFFERENCE_LIFT}, lift={lift}, gamma={gamma.str(32)}", flush=True)
    print(f"u={u.str(24)}, d={d.str(16)}", flush=True)
    require(ball("0.08065604502198528") < u < arb(1) / 4,
            "stable first clock with nearest wall at zero")
    print(f"first-clock wall distance={u.str(23)}", flush=True)


def certify_curvature():
    # Pin the fifth coordinate to 0 in each translation class.
    counts = Counter()
    diameter = 12
    for winding in product(range(-diameter, diameter + 1), repeat=4):
        width = max(0, *winding) - min(0, *winding)
        if 0 < width <= diameter:
            length_times_five = 5 * sum(x*x for x in winding) - sum(winding)**2
            counts[width, length_times_five] += 1
    for width in range(1, diameter + 1):
        require(sum(n for (j, _), n in counts.items() if j == width) == 20*width**3 + 10*width,
                f"complete winding shell of diameter {width}")

    # Symmetry of the ten coordinate pairs gives mean ell^2 = q_*/2.
    moment = sum(n * Fraction(5, length)**3 for (_, length), n in counts.items()) / 2
    tail = Fraction(40, diameter**2) + Fraction(10, diameter**4)
    pi = arb.pi()
    factor = 6 * (2*pi)**2 / (16 * arb(5).sqrt() * pi**8)
    dimensions = tuple(prod(row[1:4]) for row in SCALARS)
    light = sum(dim * row[0]**2 for dim, row in zip(dimensions, SCALARS) if not row[4])
    heavy = sum(dim * row[0]**2 for dim, row in zip(dimensions, SCALARS) if row[4])
    dirac = sum(8 * weak * color * q*q for q, weak, color, _, _ in SCALARS[:5])
    fourth = (sum(dim * row[0]**4 for dim, row in zip(dimensions, SCALARS))
              + sum(8 * weak * color * q**4 for q, weak, color, _, _ in SCALARS[:5]))
    require((sum(dimensions), light, heavy, dirac, fourth) == (168, 60, 1194, 960, 40518),
            "fixed-field multiplicities and charge moments")
    # Near-shell massive integral is at least 1 - beta^2 pi^2 q_*/3 times the massless one.
    max_length = Fraction(max(length for _, length in counts), 5)
    mass_loss = ball(Fraction(10**9, M_KK)**2 * max_length / 3) * pi**2
    lower_at_zero = factor * ((light + heavy*(1 - mass_loss))*ball(moment)
                              - dirac*ball(moment + tail))
    upper = factor * (light + heavy + dirac) * ball(moment + tail)

    split = 10**6
    near = 8 * factor * (2*pi)**2 * ball(LOCAL_RADIUS**2) * fourth
    near *= 20 * (1 + arb(split).log()) + 10 * arb(3).zeta()
    far = 32 * factor * (light + heavy + dirac) * ball(
        Fraction(10, split**2) + Fraction(5, 2*split**4))
    lower = lower_at_zero - near - far
    require(lower > ball(CURVATURE_LO) and upper < ball(CURVATURE_HI), "uniform curvature")
    print(f"curvature lower={lower.str(15)}, upper={upper.str(15)}", flush=True)


def certify_energy_comparisons():
    anchor_energy = CURVATURE_HI * ANCHOR_CAP**2 / 2
    far_energy = GLOBAL_FLOOR * LOCAL_RADIUS**2
    require(anchor_energy < Fraction("6.123e-18") < Fraction("7.1547e-17") < far_energy,
            "exclude the outer arc")
    verified_radius = Fraction("1.696061e-9")
    require(CURVATURE_HI * ANCHOR_CAP**2 < CURVATURE_LO * verified_radius**2,
            "outward-rounded minimizer radius")
    require(verified_radius < MINIMIZER_CAP < GAUGE_CAP,
            "minimizers inside the certified all-scale window")
    print("anchor energy < 6.123e-18 M_KK^4, outer arc energy > 7.1547e-17 M_KK^4")
    print("minimizer |d| < 1.696061e-9")
    for (start, stop), floor in zip(MATCHING_BANDS, GAP_FLOORS, strict=True):
        angle = Fraction(start) / 10**9
        require(MINIMIZER_CAP < angle <= Fraction(stop) / 10**9 <= LOCAL_RADIUS,
                "matching band inside local curvature range and outside minimizer window")
        gap = M_KK**4 * (CURVATURE_LO * angle**2 / 2 - anchor_energy)
        require(gap > floor, f"minimum relative angular cost in [{start}, {stop}]")
        print(f"10^9|d| in [{start}, {stop}], cost gap > {float(floor):.8g} GeV^4")


def main():
    ctx.prec, ctx.threads = 192, 1
    certify_anchor()
    certify_curvature()
    certify_energy_comparisons()


if __name__ == "__main__":
    main()
