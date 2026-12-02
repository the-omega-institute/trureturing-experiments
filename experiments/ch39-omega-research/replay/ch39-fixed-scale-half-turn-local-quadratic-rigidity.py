#!/usr/bin/env python3
"""Verify the finite one-loop gauge-crossing bounds under Python 3 and Arb."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
MODEL = "ch39-trivial-flat-boundary-physical-gauge-intersection.py"
LATTICE = "ch39-uniform-collision-gauge-window-on-interior.py"
SOURCES = {
    MODEL: "2a319e29e8f9eb836a949e5e07430d3a492f784b573cb3f40cb3f13fab418b95",
    LATTICE: "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    "ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.md":
        "7a7694eaf8102367156ae71a6333667d2ff992c93427ba429a7a32387259a6d6",
    "ch39-uniform-collision-gauge-window-on-interior.md":
        "c0fb8d8266de7a706451937fea380ec3ac4065c50f611620eaadb5fdd7322255",
    "ch39-equivariant-low-spectrum-spin-gauge-obstruction.md":
        "53d4b53234c5c851bcf2c6b5b442be15d6e637b2f028d3abd8e56c146b407b3c",
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    "ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md":
        "65429882ec6faa4517b71b59186138f0e46561d4f76486d0c86bb3139ed6ac46",
    "ch39-fixed-energy-half-turn-rigidity-all-smooth-phases.md":
        "e5ce351d26ae8d993becf51f11bc91b24b140724d7dfcf28290a762cfc18d676",
}
A_LOW = Fraction("891.21806465")
A_HIGH = Fraction("891.21806466")
B = 4 * 10**26
S_LOW = Fraction("5.01e-7")
S_HIGH = Fraction("5.02e-7")
ANGLE = Fraction("1e-8")
SPREAD = Fraction("1e-4")
T = 10**8
TRACE_CAP = Fraction("4.1")
PI_LOW = Fraction("3.141592653")
PI_HIGH = Fraction("3.141592654")


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    return arb(str(value))


def gauge_inputs():
    model = run_path(str(HERE / MODEL))
    pi = arb.pi()
    check(ball(PI_LOW) < pi < ball(PI_HIGH), "pi enclosure")
    p, j = model["UNIVERSAL_PROJECTOR"], model["J_PROJECTOR"]
    d23 = (0, 1, -1)
    dot = model["dot"]
    check(p == (5, 3, -8) and sum(p) == sum(j) == 0 and sum(map(abs, p)) == 16,
          "projection and spread factor")
    check(dot(p, model["SM"]) == 67 and dot(j, model["SM"]) == 0,
          "exact SM baseline")
    check(tuple(Fraction(23, 402) * x - Fraction(5, 67) * y
                for x, y in zip(p, j, strict=True)) == d23,
          "exact D23 baseline projection")
    field_data = [(name, charge, model["dirac_weights"](charge, color, weak))
                  for name, charge, color, weak in model["FIELDS"]]
    charges = tuple(charge for _, charge, _ in field_data)
    check(charges == (1, -4, 2, -3, 6), "field charges")
    weights = tuple(dot(p, weight) for _, _, weight in field_data)
    check(weights == (-4, 0, -4, 4, 4), "F columns")
    check(tuple(dot(d23, weight) for _, _, weight in field_data) ==
          tuple(map(Fraction, ("2/3", "-2/3", "-2/3", "2/3", "0"))),
          "D23 columns")
    odd = tuple(sum(weight[k] for _, charge, weight in field_data if charge % 2)
                for k in range(3))
    check(dot(j, odd) == -Fraction(268, 15), "half-turn W_* calibration")
    for parity, curvature_weight in ((1, 32), (0, 128)):
        block = [(charge, weight) for charge, weight in zip(charges, weights, strict=True)
                 if charge % 2 == parity]
        check(sum(weight for _, weight in block) == 0, "half-turn F is identically zero")
        check(sum(weight * charge**2 for charge, weight in block) == curvature_weight,
              "second derivative weights")
    check(sum(abs(w) * q**2 for q, w in zip(charges, weights, strict=True)) == 200,
          "absolute second derivative weight")
    check(sum(abs(w) * q**4 for q, w in zip(charges, weights, strict=True)) == 5576,
          "absolute fourth derivative weight")

    initial = tuple(4 * pi / arb(g)**2 for g in model["GAUGE_INPUT"])
    fixed_log = 2 * pi * dot(p, initial) / 67
    target = -2 * pi * dot(tuple(map(ball, j)), initial) / ball(Fraction(268, 15))
    total = tuple(sum(weight[k] for _, _, weight in field_data) for k in range(3))
    check(total == (Fraction(8, 3),) * 3, "complete family threshold is common")
    for i, initial_i in enumerate(initial):
        common = initial_i - (ball(model["SM"][i]) * fixed_log + ball(odd[i]) * target) / (2 * pi)
        common_tail = ball(total[i]) * arb("1e-41") / (2 * pi)
        check(38 < common - common_tail and common < 39, "positive exact crossing coupling")
    mu0, kk = model["MU0"], 2 * 10**16
    a = (ball(Fraction(kk, mu0)) * (-fixed_log).exp())**2
    check(Fraction(kk, mu0)**2 == B and ball(A_LOW) < a < ball(A_HIGH),
          "finite proper-time endpoints")
    print("exact F(half-turn)=0 and D23=2(W_*-S)/(3 pi)")
    return a, target


def heat_bounds():
    lattice = run_path(str(HERE / LATTICE))
    _, momentum = lattice["lattice_shells"]()
    k = lattice["CUBE"] + 1
    check(k == 9 and min(energy for energy in momentum if energy) == 2,
          "momentum shell and zero mode")

    def theta(time):
        time = arb(time)
        ratio = ball(Fraction(k + 1, k)**3) * (-time * (2 * k + 1)).exp()
        check(0 < ratio < 1, "momentum shell tail ratio")
        return (sum(count * (-time * energy).exp() for energy, count in momentum.items())
                + lattice["gaussian_cube_tail"](time))

    check(4 * theta(5) < ball(TRACE_CAP), "K(5) < 4.1")
    check(arb("0.36").exp() * theta(3) + arb("0.48") < 2, "even Gram gap > 0.12")
    check(2 * arb("-0.68").exp() > theta(4), "odd fifth layer > 0.17")
    check((-7 * ball(S_HIGH)).exp() + arb("-10.78").exp() > theta(7),
          "odd fifth layer > 1.54 on the light band")


def screen_spectrum(a, target):
    radius = ball(ANGLE)
    odd_shift = 3 * arb(2).sqrt() * radius
    even_shift = 6 * arb(2).sqrt() * radius
    check(odd_shift < arb("4.25e-8"), "square-root variation on the odd towers")
    check((arb("0.17").sqrt() - odd_shift)**2 > arb("0.119") and
          (arb("0.12").sqrt() - even_shift)**2 > arb("0.119"), "shifted heavy gaps")
    gap = arb("0.119")
    exposure_tail = ball(TRACE_CAP) * (-(a - 5) * gap).exp() / (2 * a * gap)
    check(exposure_tail < arb("1e-41"), "heavy exposure on each tower")

    lower_test, upper_test = arb("5.01061e-7"), arb("5.01939e-7")
    check((ball(S_LOW).sqrt() + odd_shift)**2 < lower_test and
          (ball(S_HIGH).sqrt() - odd_shift)**2 > upper_test, "outside-band tests")
    check(ball(S_HIGH).sqrt() > odd_shift, "squaring the lower mass bound")

    def four_w(s):
        return 2 * ((a * s).expint(1) - (B * s).expint(1))

    check(four_w(arb("5.01785e-7")) > target > four_w(arb("5.01786e-7")),
          "root of 4w=W_*")
    derivative_floor = 2 * ((-a * ball(S_HIGH)).exp() - (-B * ball(S_LOW)).exp()) / ball(S_HIGH)
    check(derivative_floor > arb("3.98e6"), "slope throughout the comparison band")
    separation = arb("6e-4")
    check(four_w(lower_test) - target > separation and target - four_w(upper_test) > separation,
          "screened exposure mismatch")
    check(separation - arb("1e-40") > 3 * arb.pi() * ball(SPREAD) / 2,
          "mismatch exceeds the D23 budget")
    check((ball(S_LOW).sqrt() - odd_shift)**2 > arb("4.9e-7") and
          ball(S_LOW).sqrt() > odd_shift, "uniform tail gap in the entire angle window")
    print("spread <= 1e-4 forces 5.01e-7 < s < 5.02e-7, with odd s_5 > 1.54")


def exposure_curvature_tail(start, gap):
    return (ball(TRACE_CAP) * (-(start - 5) * gap).exp()
            * (1 / gap + 2 * (start + 1 / gap)))


def curvature_bounds():
    check((5 + arb(5).sqrt()) / 10 < arb("0.724"), "short-line Fourier projection")
    small_heavy = Fraction("1e-42")
    g = arb("0.12")
    check(ball(A_LOW) - 5 > 1 / g, "decreasing heavy exponential at a")
    check(exposure_curvature_tail(ball(A_LOW), g) < ball(small_heavy),
          "heavy-heavy curvature at both centers")
    projection = Fraction("0.724")

    # Conservative rational bounds using exp(-x) >= 1-x and exp(-x) <= 1/(1+x).
    i0_floor = (1 - A_HIGH * S_HIGH - 1 / (1 + B * S_LOW)) / S_HIGH
    ratio_ceiling = 1 + A_HIGH * S_HIGH
    check(i0_floor > Fraction("1.99e6") and ratio_ceiling < Fraction("1.000448"),
          "finite-window moment bounds")
    center_light_margin = 1 - projection * ratio_ceiling - 4 * S_HIGH / (Fraction("1.54") - S_HIGH)
    check(center_light_margin > 0, "center light curvature sign")
    curvature_floor = (32 / PI_HIGH) * (4 * i0_floor * center_light_margin - 5 * small_heavy)
    check(curvature_floor > Fraction("2.2355e7"), "center F'' lower bound")

    # q_*(w)^2 k_w(tau) <= 32 tau^2 k_w(2 tau) / pi^4.
    heat_fourth = 256 * 32 * TRACE_CAP / 4
    check(heat_fourth < 8400, "fourth heat derivative coefficient")
    fourth = 5576 * 8400 * (T**2 - A_LOW**2) / (8 * PI_LOW)
    check(fourth < 2 * 10**22 and A_HIGH < T < B, "truncated fourth derivative")
    g = arb("4.9e-7")
    check(T - 5 > 1 / g, "decreasing tail exponential at T")
    tail_second = (200 / arb.pi()) * exposure_curvature_tail(arb(T), g)
    tail_cap = Fraction("1e-10")
    check(tail_second < ball(tail_cap), "uniform tail F''")

    final_floor = curvature_floor / 2 - fourth * ANGLE**2 / 24 - tail_cap
    check(final_floor > Fraction("1.109e7") > Fraction("1.1e7"),
          "finite-angle Taylor comparison")
    check(Fraction("1.1e7") / 8 == Fraction("1.375e6") and
          Fraction("1.375e6") * ANGLE**2 < SPREAD, "spread bound even above the spread screen")
    print("F''(half-turn) > 2.2355e7 on the screened band")
    print("truncated |F''''| < 2e22; tail |F''| < 1e-10")
    print("F > 1.109e7 delta^2 at screened nonzero angles; Delta >= 1.375e6 delta^2")


def main():
    ctx.prec, ctx.threads = 256, 1
    for name, digest in SOURCES.items():
        check(sha256((HERE / name).read_bytes()).hexdigest() == digest, f"source SHA-256: {name}")
    print(f"verified {len(SOURCES)} source SHA-256 hashes")
    a, target = gauge_inputs()
    heat_bounds()
    screen_spectrum(a, target)
    curvature_bounds()


if __name__ == "__main__":
    main()
