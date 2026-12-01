#!/usr/bin/env python3
"""Rational phase and Arb threshold checks for the charge-three flat-line extension."""

import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    "ch39-light-bulk-higgs-native-short-gap.md":
        "b396705954737c56ad92fd4fa9554be7397802946c4dd838a24e587387f727de",
    "ch39-rank-five-dynamical-wilson-boson.md":
        "e5ba9a11ae20d82ea2179fc6005ebe4b8ca47d98dba0123e49bfd53c1c063bc0",
    "ch39-rank-five-higgs-adjoint-representation.md":
        "061ba908c05df6eac17cffbe16fd95cfef2f0f9a40c56cb834e5f157319d9062",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
    "ch39-actual-resonance-ordinal-bound.py":
        "15e3fc71c76bf3e27ec06b6877bf3b6ec125cfcfeb2c06bc9e2a4fb1f69e9f59",
    "ch39-first-zero-holdout-finite-arithmetic.md":
        "022e953e41bee8f082008c28e93c3da39bdd09975af082244de5215ef448b467",
}
FIELDS = (
    ("Q", 1, 1, 3, 2), ("U", -4, -1, 3, 1), ("D", 2, -1, 3, 1),
    ("L", -3, 1, 1, 2), ("E", 6, -1, 1, 1), ("N", 0, -1, 1, 1),
)
MU0 = 1000
K = 32
B23 = F(23, 6)
W = (B23, -F(111, 10), F(109, 15))
G_CENTER = ("0.467453", "0.63811", "1.0583")
G_RADIUS = ("0.000027", "0.00003", "0.0030")


def ball(value):
    fraction = F(value)
    return arb(fraction.numerator) / fraction.denominator


def between(value, lower, upper):
    assert ball(lower) < value < ball(upper), (value, lower, upper)


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def check_phases_and_traces():
    traces = []
    for name, charge, sign, color, weak in FIELDS:
        traces.append((F(charge**2 * color * weak, 60),
                       F(color, 2) if weak == 2 else 0,
                       F(weak, 2) if color == 3 else 0))
        normalized_charge = sign * charge
        assert normalized_charge % 3 == (1 if name in ("Q", "U", "D") else 0)
        assert abs(F(normalized_charge, 3)) <= 2
        if name in ("L", "E", "N"):
            assert F(normalized_charge, 3) == {"L": -1, "E": -2, "N": 0}[name]
        assert 2*(abs(K) + 2)**2 * F(1, 10**4)**2 < F(1, 4)
    assert tuple(dot(W, trace) for trace in traces) == (
        -9, F(67, 10), F(22, 5), -F(22, 5), F(23, 10), 0,
    )
    assert tuple(map(sum, zip(*traces))) == (2, 2, 2)
    assert dot(W, (1, 1, 1)) == dot(W, (F(41, 10), -F(19, 6), -7)) == 0
    assert 6 * F(2, 3) * (F(22, 5) - F(23, 10)) == F(42, 5)
    assert 6 * F(2, 3) * F(23, 10) == F(46, 5)
    assert 6 * F(2, 3) * F(1, 2) == 2
    assert 3 * (3 + 1) == 12
    assert 3 * FIELDS[2][1] + 3 * FIELDS[3][1] + 3 == 0  # (d^c L)^3 H
    assert -3 + 3 == 0  # flavor character exponent of the same operator

    # Sum of the last two coordinates of either heavy flat character,
    # including either half-integral spin parity.
    assert F(1, 12) - F(1, 16) - F(1, 30000) > F(1, 64)
    assert F(1, 6) - F(1, 12) > F(1, 128)
    assert 2 * F(1, 12)**2 < F(1, 2)**2
    ell = (0, 0, 1, -1)
    assert sum(ell) == 0 and dot(ell, ell) == 2
    assert F(1, 3) - F(K + 2, 10**4) > F(1, 4)
    # Two windings of the compensating phase for each marked period.
    native = ((0, 1, 0), (0, 0, 1))
    shifted = ((0, 3*K, -3*K), (0, -3*K, 3*K))
    total = tuple(tuple(a + 3*b for a, b in zip(row, shift, strict=True))
                  for row, shift in zip(native, shifted, strict=True))
    assert tuple(map(sum, total)) == (1, 1)
    assert all(gcd(abs(row[1]), abs(row[2])) == 1 for row in total)


def sharp_point(windings, pi, difference, projection):
    logs_l = sum(arb(abs(k - 1)).log() for k in windings) / len(windings)
    logs_e = sum(arb(abs(k - 2)).log() for k in windings) / len(windings)
    ratio_log = logs_e - logs_l
    w_l = -5*pi*projection/42 - ball(F(23, 21))*ratio_log
    t = (2*pi*difference - 4*w_l)/ball(B23)
    return t, MU0*(t - w_l - logs_l).exp(), ratio_log


def check_sharp(pi, inverse, difference, projection):
    t, h, _ = sharp_point((K,)*3, pi, difference, projection)
    mu = MU0*t.exp()
    between(h, "97.48939", "97.48940")
    between(mu, "1.22309e10", "1.22310e10")
    between(inverse[2] + 7*t/(2*pi), "29.400", "29.405")
    for mass in ((K - 1)*h, (K - 2)*h):
        assert MU0 < mass < mu
    for k, passes in ((3, False), (4, False), (23, False), (24, True),
                      (-26, False), (-27, True)):
        _, test_h, _ = sharp_point((k,)*3, pi, difference, projection)
        if passes:
            assert test_h < 130
        else:
            assert test_h > 130
    # All-active branches have fixed sign of the mass function derivative
    # away from a = 68/21. For valid tails, bound using all possible ratios.
    assert 3 < F(68, 21) < 4
    for ratio in (F(22, 23), F(29, 28)):
        wl = -5*pi*projection/42 - ball(F(23, 21))*ball(ratio).log()
        at_t = (2*pi*difference - 4*wl)/ball(B23)
        between(at_t, 16, 17)
        for log_mass_ratio in (arb(0), ball(ratio).log()):
            between(MU0*(at_t - wl + log_mass_ratio).exp(), 2600, 3800)
    eta = ball(F(113, 100)).log()
    minimum_t = 2*pi*difference/(ball(B23) + 4)
    assert projection + (42*(minimum_t - eta) - 46*eta)/(5*pi) > ball("0.85")
    assert projection + 88*eta/(5*pi) < 0
    mixed_t, mixed_h, _ = sharp_point((31, 32, 33), pi, difference, projection)
    between(mixed_h, 97, 98)
    for k in (31, 32, 33):
        assert MU0 < (k - 2)*mixed_h < (k - 1)*mixed_h < MU0*mixed_t.exp()
    return t, h, mu


def check_sharp_input_box(pi):
    k = 33
    endpoints = tuple((F(g) - F(radius), F(g) + F(radius))
                      for g, radius in zip(G_CENTER, G_RADIUS, strict=True))
    for corner in product(*endpoints):
        inverse = tuple(4*pi/ball(g)**2 for g in corner)
        projection = dot(tuple(map(ball, W)), inverse)
        t, h, _ = sharp_point((k,)*3, pi, inverse[1] - inverse[2], projection)
        between(t, 16, "16.42")
        between(h, 70, 127)
        between(inverse[2] + 7*t/(2*pi), 28, 31)
    assert MU0 < (k - 2)*70 and (k - 1)*127 < MU0*arb(16).exp()
    assert MU0*ball("16.42").exp() < ball("1.4e10")


def proper_exposure(mass, t):
    mass = arb(mass)
    mu = MU0*t.exp()
    return (((mass/mu)**2).expint(1) - ((mass/MU0)**2).expint(1))/2


def check_proper_faces(pi, projection, t_sharp):
    t_lo, t_hi = ball("16.31"), ball("16.33")
    h_lo, h_hi = 70, 76
    ratio_log = ball(F(K - 2, K - 1)).log()
    tail = ball(F((K - 2)*h_lo, MU0))**2
    upper_endpoint = (arb((K - 1)*h_hi)/(MU0*t_lo.exp()))**2/2
    difference_error = upper_endpoint + (-tail).exp()/(2*tail)
    for h, lower_face in ((h_lo, True), (h_hi, False)):
        t_edge = t_lo if lower_face else t_hi
        wl = proper_exposure((K - 1)*h, t_edge)
        edge = projection + (42*wl + 46*ratio_log)/(5*pi)
        error = 46*difference_error/(5*pi)
        if lower_face:
            assert edge - error > ball("0.05")
        else:
            assert edge + error < -ball("0.05")
    f_error = 46*difference_error/(21*pi)
    assert f_error < ball("0.001")
    assert ball(B23)*(t_sharp - t_lo)/(2*pi) - f_error > ball("0.004")
    assert ball(B23)*(t_hi - t_sharp)/(2*pi) - f_error > ball("0.004")
    assert MU0 < (K - 2)*h_lo < (K - 1)*h_hi < MU0*t_lo.exp()
    assert MU0*t_hi.exp() < ball("1.3e10")
    assert (1 + pi.sqrt())**4 < 64
    assert 4/(3*pi) + 1/(12*pi) < 1
    assert ball(F(2) + F(111, 21))*ball("0.0001") < ball("0.004")
    assert ball(F(111, 5))*ball("0.0001") < ball("0.05")
    return ["16.31", "16.33"], [h_lo, h_hi]


def check_clock(pi, sharp_h):
    angles = [(arb(1734 - chord)/1734).acos() for chord in (244, 724, 804)]
    s1, s2 = ((angle - angles[0])/(2*pi) for angle in angles[1:])
    speed = s2 - s1
    between(speed, F(1, 125), F(1, 100))
    assert 0 < s2 < ball(F(3, 40))
    p, q = 7402, 881
    assert gcd(p, q) == 1
    assert abs(q*s2/speed - p) < arb(1)/q
    max_width = F(1, 10**4)
    assert F(3, 2*q) + F(3, 40)*max_width/2 < F(1, 32)
    assert F(1, 100)/2 < F(1, 6)
    assert 2 < 2*pi < 7 and (2*pi).log() < 2 and arb(2).log() < 1
    assert arb(2).log() - ball(F(1, 2)) > ball("0.19")
    assert arb(2).log().log() > -1
    assert arb(2**64).log() > 32
    # Divide the N(t+w)-N(t) bound by w log(t) and use K_RH >= 100/w.
    count_margin = F(15, 112) - F(24, 25)*(2 + F(1, 32))*F(2, 100) - F(1, 7500)
    assert count_margin > F(9, 100)
    example_width = F(1, 300000)
    example_exponent = F(100)/example_width
    assert example_exponent == 30_000_000 and example_width < max_width

    # The absolute count jump certifies the selected ordinal without RH.
    lo, hi = "144299.37437700", "144299.37437702"
    lower_count = ball(lo).zeta_nzeros().unique_fmpz()
    upper_count = ball(hi).zeta_nzeros().unique_fmpz()
    assert lower_count == 207654 and upper_count == 207655
    heights = ball(lo).union(ball(hi))
    phase_d = -speed*heights + 1279
    phase_y = s2*heights - 10743
    delta = 3*phase_d - 1
    between(delta, "0.000053911", "0.000053913")
    between(phase_y, "0.12179086", "0.12179088")
    assert 0 < delta < ball(F(1, 10**4))
    assert ball(F(3, 32)) < phase_y < ball(F(5, 32))
    between(sharp_h/(arb(2).sqrt()*delta), "1.27e6", "1.29e6")
    return {
        "RH_rotation_fraction": [p, q],
        "RH_height_block": 125*q + 1,
        "RH_count_margin_coefficient": str(count_margin),
        "RH_example_positive_ordinal_strict_upper": f"2^(2^{int(example_exponent) + 1})",
        "phase_witness_ordinal": int(upper_count),
        "phase_witness_height_window": [lo, hi],
        "crossing_witness_ordinal": None,
    }


def main():
    if not __debug__:
        raise RuntimeError("Replay requires active assertions")
    ctx.threads, ctx.prec = 1, 192
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    check_phases_and_traces()
    pi = arb.pi()
    inverse = tuple(4*pi/ball(g)**2 for g in G_CENTER)
    difference = inverse[1] - inverse[2]
    projection = dot(tuple(map(ball, W)), inverse)
    t, h, mu = check_sharp(pi, inverse, difference, projection)
    check_sharp_input_box(pi)
    pt_t, pt_h = check_proper_faces(pi, projection, t)
    clock = check_clock(pi, h)
    print(json.dumps({
        "k": K,
        "sharp_allowed_integers": "k <= -27 or k >= 24",
        "sharp_h_GeV": str(h),
        "sharp_L_GeV": str((K - 1)*h),
        "sharp_E_GeV": str((K - 2)*h),
        "sharp_crossing_GeV": str(mu),
        "sharp_input_box_k": 33,
        "sharp_input_box_h_GeV": [70, 127],
        "finite_proper_time_t_faces": pt_t,
        "finite_proper_time_h_faces_GeV": pt_h,
        **clock,
        "instanton_gap": "positive on any declared smooth compact family; uncomputed",
    }, sort_keys=True))


if __name__ == "__main__":
    main()
