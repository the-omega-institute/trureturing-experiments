#!/usr/bin/env python3
"""Directed replay of the weak-budget bound, heat tails and finite witnesses."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
PAIRS = "ch39-light-higgs-minimal-lepton-pair-count"
SOURCES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.py":
        "37052827c995e39cb74ace1f28997a5a438d8c4a6449135fbda95734dea028da",
    "ch39-relative-dirac-boundary-scheme.md":
        "ec59ddfbf239ba9b8dd63636bb5b1828e6db63cea73ebaf3042648da9229818f",
    PAIRS + ".md": "1b36876b162a967a822207bc3cb45144a334d83a74c97c9f6177442f474ac522",
    PAIRS + ".py": "ce713b064bde4f13f713098f51449afd87feb7efe46aa864044ff31f6b3dc2bd",
}
MU0, MU_MIN, MU_MAX = 10**3, 10**13, 10**17
H_MAX, LIGHT_MASS, MASS_RATIO = 130, 10**5, 10**9
EXPONENT = MASS_RATIO**2
C = F(3, 100)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def exposure(mass, energy):
    uv, ir = (arb(mass) / energy)**2, (arb(mass) / MU0)**2
    return (uv.expint(1) - ir.expint(1)) / 2


def check_projection_and_budget(source):
    p_t, p_v, row_t, row_v, _ = source["projections"]()
    p = tuple(21 * value for value in p_t)
    assert p == (5, -9, 4)
    assert sum(p) == 0 and source["dot"](p, source["SM"]) == 21
    assert tuple(21 * value for value in row_t) == (-12, 8, 4, -4, 4)
    weak_q = F(4, 3) * source["trace"](1, 3, 2)[1]
    weak_l = F(4, 3) * source["trace"](-3, 1, 2)[1]
    assert (weak_q, weak_l) == (2, F(2, 3))
    assert (6 * weak_q, 6 * weak_l) == (8 + 4, 4)
    beta_h = tuple(index / 3 for index in source["trace"](3, 1, 2))
    assert beta_h == (F(1, 10), F(1, 6), 0)
    assert source["dot"](p, beta_h) == -1
    assert source["dot"](p_v, beta_h) == F(11, 21)

    center, width = source["CENTER"], source["WIDTH"]
    for signs in product((-1, 1), repeat=3):
        corner = tuple(g + sign * e for g, e, sign in zip(center, width, signs))
        t0, _ = source["boundary"](corner, p_t, p_v)
        assert ball("16.26339") < t0 < ball("16.45117")

    t_min, t_max = arb(MU_MIN // MU0).log(), arb(MU_MAX // MU0).log()
    weak_boundary = 8 * arb.pi()**2 / ball(center[1] - width[1])**2
    weak_slope = F(19, 6)
    assert 21 - 6 * C * weak_slope > 0
    light_deficit = F(H_MAX, MU0)**2 / 12
    margin = 21 * (t_min - ball("16.45117")) - 6 * ball(C) * (
        weak_boundary + ball(weak_slope) * t_min + ball(light_deficit))
    assert margin > 90
    assert weak_boundary + ball(weak_slope) * t_max + ball(light_deficit) < 297
    print("min lower bound for 21(t-t0)-6c B2:", margin.str(16))
    print("weak budget with the finite light Higgs: < 297")
    return p_t, p_v, row_t, row_v


def check_relative_bound():
    light_floor = ball("-0.01").exp() * arb(MU_MIN // (10 * LIGHT_MASS)).log()
    # The global absolute derivative is bounded by min(m/mu0^2, 1/m).
    light_ratio = ball(F(H_MAX, MU0)) / light_floor
    heavy_ratio = (2 * F(H_MAX * MASS_RATIO, MU_MIN) + F(H_MAX, MU_MIN)**2
                   + 2 * F(H_MAX, LIGHT_MASS) + F(H_MAX, LIGHT_MASS)**2)
    assert light_ratio < ball("0.0082") < ball(C)
    assert heavy_ratio < F("0.028602") < C
    assert F(13, 10) * 10**19 < MASS_RATIO * MU_MIN
    print("relative bound below cut: light < 0.0082; higher masses < 0.028602")


def check_tail_constants():
    gaussian = 1 + 2 * ball("-0.25").exp() / (1 - arb(-2).exp())
    gap = F(199, 100)
    scalar_scale_min = F(7, 10) * MU_MIN
    assert (arb(2).sqrt() - ball(H_MAX / scalar_scale_min))**2 > ball(gap)
    assert gaussian**4 < 64
    assert (1 + arb.pi().sqrt())**4 < 64
    assert 64 / (2 * gap) < F("16.1")
    assert 16 * (F(10, 7)**4 - 1) + F("16.1") < 67
    assert arb(3).sqrt() / arb.pi() > ball("0.5")
    assert 5 * (1 + arb.pi().sqrt())**2 < 40

    # N counts charged Dirac multiplets. The worst per-multiplet tail weight is 12.
    for margin in (F(90), F(10)):
        assert margin * EXPONENT / 6 > 1
    print("4D with scalar exposure <= 80: N > exp(10^18)")

    sigma_min = F(MU_MIN, MU_MAX * MASS_RATIO)**2
    assert sigma_min == F(1, 10**26)
    heat_bound = 40 / sigma_min**2
    kk_prefactor = ball(8 * heat_bound / EXPONENT) * arb(1).exp()
    assert (kk_prefactor / 10).log() < 90
    print("KK with scalar exposure <= 80: log(rank of short lines) > 10^18 - 90")
    print("one scalar tower at M >= mu: positive KK exposure < 16.1")
    print("one scalar tower at M >= 0.7 mu: positive KK exposure < 67")


def weak_baseline(energy, source):
    inverse_at_start = 4 * arb.pi() / ball(source["CENTER"][1])**2
    return inverse_at_start + ball(F(19, 6)) * arb(energy // MU0).log() / (2 * arb.pi())


def check_sharp_comparison(source, projections):
    source["check_five_pair_witness"](*projections)
    mu, copies = 10**14, 48 * 10**12
    w = exposure(mu, mu)
    assert ball("0.10969") < w < ball("0.10970")
    assert 2 * copies * w > 9 * 10**12
    assert weak_baseline(mu, source) < 48
    assert ball(F(3, 2)) * copies / (4 * arb.pi() * 48) > 10**11
    print("same sharp witness in proper time: Q alone spends > 9e12 of weak budget")
    print("species-enhanced weak loop factor at the sharp witness > 1e11")


def check_formal_witnesses(source, projections):
    p_t, p_v = projections[:2]
    t0, v0 = source["boundary"](source["CENTER"], p_t, p_v)
    mu, step, first_mass = 10**14, 100, 10**26
    t = arb(mu // MU0).log()
    needed = 21 * (t - t0)
    z = (first_mass // mu)**2
    assert z == 10**24 and (first_mass // MU0)**2 > z + 1
    ratio = (-ball(F(2 * first_mass * step, mu**2))).exp()
    assert ratio < ball("0.136") and 2 * ratio / (1 - ratio) < 1
    assert 180 < needed < 210
    assert needed * z / 6 > 1
    assert (needed * 2 * (z + 1) / (6 * (1 - ratio))).log() + 1 < 70

    quark_v_at_zero = ball(F(15, 2)) * (t - t0)
    quark_v_at_max = (90 - 111 * ratio) * (t - t0) / (12 * (1 - ratio))
    assert 23 < v0 - quark_v_at_zero < v0 - quark_v_at_max < 27
    assert exposure(MU0, mu) > ball("13.5")
    assert exposure(mu, mu) < ball("0.5")
    assert 2 * needed / (12 * (1 - ratio)) + ball(F(2, 3)) * 27 < 60
    weak_boundary = 8 * arb.pi()**2 / ball(source["CENTER"][1])**2
    assert weak_boundary > 60
    assert weak_baseline(mu, source) < 48
    assert z * needed / (16 * arb.pi() * 48) > 10**22
    print("formal smooth 4D witness: 10^24 < log(K) < 10^24+70, weak spend < 60")

    # A separate finite spectrum shows why an unrestricted scalar term matters.
    t = arb(MU_MIN // MU0).log()
    scalar = 21 * (t - t0)
    lepton = v0 - ball(F(11, 21)) * scalar
    w_low, w_high = exposure(MU_MIN, MU_MIN), exposure(MU0, MU_MIN)
    assert w_low < scalar / 8 < w_high and w_low < lepton < w_high
    assert scalar / 6 + ball(F(2, 3)) * lepton < 40 < weak_boundary
    print("unrestricted scalar example: 8 scalar doublets and 1 degenerate LE pair")


def main():
    ctx.prec, ctx.threads = 192, 1
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    source = run_path(str(HERE / (PAIRS + ".py")))
    projections = check_projection_and_budget(source)
    check_relative_bound()
    check_tail_constants()
    check_sharp_comparison(source, projections)
    check_formal_witnesses(source, projections)


if __name__ == "__main__":
    main()
