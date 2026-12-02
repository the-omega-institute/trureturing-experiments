#!/usr/bin/env python3
"""Certify full-top crossing boxes and compare their one-loop angular costs."""

from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE = "ch39-fixed-mass-split-wilson-crossings.py"
SOURCE_SHA = "af7d0647a1341c7393604e7c78f7051736253e58630ebf691ae381d81a640a36"
CURVATURE = "ch39-two-fixed-mass-cross-background-angle-cost.py"
CURVATURE_SHA = "d7fc8ca7d4a6c8dfd6f9ca82c3c524832945ad916a36bebc36e8eccebb9fc8ed"
Y = ("0.8573", "0.8659")
# Angle endpoints in nan turns, common time endpoints, local reference
# times for the angle faces, left sign, and strict face margins.
BOXES = (
    (("2.230", "2.241"), ("26.6240", "26.6252"), ("26.62465", "26.62450"),
     1, "0.0003", "0.00005", ("25.36", "25.57")),
    (("6.817", "6.833"), ("26.6500", "26.6516"), ("26.65070", "26.65095"),
     -1, "0.0005", "0.00001", ("25.60", "25.81")),
    (("93.38", "93.45"), ("26.9023", "26.9041"), ("26.90322", "26.90320"),
     1, "0.0006", "0.00001", ("27.55", "27.76")),
)
REFERENCE_BAND = (F("93.325e-9"), F("93.49e-9"))
ENERGY_CAPS = (
    ("8.52e-17", "4.83e-17", "0.00461", "0.000585", "2.95e51", "1.31e52"),
    ("7.92e-16", "4.49e-16", "0.0428", "0.00544", "2.83e51", "1.30e52"),
)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def load(name, expected):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == expected, f"source digest: {name}")
    return run_path(str(path))


def certify_flow(source):
    make = source["setup"]()
    ball, box = source["ball"], source["box"]
    y_range = box(*Y)
    require(source["top"]["Y_TOP"][::2] == Y, "the published top input range")
    for angles, times, centers, left_sign, t_margin, angle_margin, coupling in BOXES:
        t_low, t_high = map(ball, times)
        require(0 < t_low < t_high < source["LIMIT"], "time box in covered heat window")
        require(0 < ball(angles[0]) < ball(angles[1]) < ball(105), "angle box in covered heat window")
        whole = make(box(*angles), "top")
        whole.initial_top = 2*y_range.log()
        low, high = whole.evolve((t_low, t_high))
        print("P time faces", angles, low[3].lower().str(11), high[3].upper().str(11), flush=True)
        require(low[3] > ball(t_margin) and high[3] < -ball(t_margin),
                f"strict time face margins for {angles}")
        _, tube, _ = whole.tube(t_low, t_high-t_low, low)
        require(ball(coupling[0]) < tube[2] < ball(coupling[1]), "common inverse coupling bounds")
        print("common A3 range", tube[2].lower().str(10), tube[2].upper().str(10),
              "scale in GeV", (1000*t_low.exp()).str(10), (1000*t_high.exp()).str(10), flush=True)
        for angle, reference, sign in zip(angles, centers, (left_sign, -left_sign), strict=True):
            center = ball(reference)
            half_width = ball("0.0004")
            local_low, local_high = center-half_width, center+half_width
            require(t_low < local_low < local_high < t_high, "endpoint time interval")
            flow = make(ball(angle), "top")
            flow.initial_top = 2*y_range.log()
            at_low, at_center, at_high = flow.evolve((local_low, center, local_high))
            require(at_low[3] > 0 > at_high[3], f"endpoint root bracket at {angle}")
            _, _, speed = flow.tube(local_low, local_high-local_low, at_low)
            forcing = arb(0, flow.tail)
            p_rate, r_rate = (speed[index]+forcing for index in (3, 4))
            require(p_rate < 0, "strictly decreasing P on local time tube")
            # Along the common time interval from c to the P root,
            # R(t*) = R(c) - P(c) times the ratio of the average rates.
            d12 = -at_center[4] + at_center[3]*r_rate/p_rate
            print("D12 at P root", angle, d12.lower().str(11), d12.upper().str(11), flush=True)
            require(sign*d12 > ball(angle_margin), f"strict angle face margin at {angle}")


def certify_energy(curvature, fields):
    curvature["main"]()
    mass = curvature["M"]
    require(mass == 2*10**16, "physical KK scale")
    require(curvature["SCALARS"] == tuple((q, w*c, n, m) for q, w, c, n, m in fields),
            "curvature and gauge flow scalar field tables agree")
    require(curvature["FERMIONS"] == tuple((q, w*c) for q, w, c, _, _ in fields[:5]),
            "curvature and gauge flow Dirac field tables agree")
    require(curvature["INNER"] == REFERENCE_BAND[0] and curvature["OUTER"] == REFERENCE_BAND[1],
            "public comparison band")
    require(all(F(b[0][1]) < F(c[0][0]) for b, c in zip(BOXES, BOXES[1:])),
            "three disjoint positive angle intervals")
    require(all(0 < F(left)*F("1e-9") < F(right)*F("1e-9") <= REFERENCE_BAND[1]
                for (left, right), *_ in BOXES), "curvature domain covers the crossing boxes")

    pi_low, pi_high = curvature["pi_bounds"]()
    denominator, cutoff = 10**20, 12
    sqrt_tick = isqrt(5*denominator**2)
    k_low = F(3, 2)/(F(sqrt_tick+1, denominator)*pi_high**6)
    k_high = F(3, 2)/(F(sqrt_tick, denominator)*pi_low**6)
    shell, full_upper, max_q, _ = curvature["winding_bounds"](cutoff)
    mass_ratio = F(10**9, mass)
    weight_min = 1 - mass_ratio**2*pi_high**2*max_q/3
    phase_max = 2*pi_high*cutoff*6*REFERENCE_BAND[1]
    scalar_lower = k_low*(60+1194*weight_min)*shell*(1-phase_max**2/12)
    scalar_upper = k_high*1254*full_upper
    fermion_upper = k_high*960*full_upper
    require(scalar_lower > F("18.95") and scalar_upper < F("19.20")
            and fermion_upper < F("14.70"), "separate scalar and Dirac angular coefficients")

    total_lower, total_upper = F("4.2566196"), F("33.888472")
    old_min, old_max = REFERENCE_BAND
    old_total = total_lower*old_min**2/2
    old_scalar = F("18.95")*old_min**2/2
    require(old_total > F("1.853e-14") and old_scalar > F("8.25e-14"),
            "reference band minimum costs")
    for case, caps in zip(BOXES[:2], ENERGY_CAPS, strict=True):
        new_max = F(case[0][1])*F("1e-9")
        total = total_upper*new_max**2/2
        scalar = F("19.20")*new_max**2/2
        total_cap, scalar_cap, total_ratio, scalar_ratio, total_gap, scalar_gap = map(F, caps)
        require(total < total_cap and scalar < scalar_cap, f"angular cost in {case[0]}")
        require(total/old_total < total_ratio and scalar/old_scalar < scalar_ratio,
                f"angular cost ratios in {case[0]}")
        require((old_total-total)*mass**4 > total_gap
                and (old_scalar-scalar)*mass**4 > scalar_gap, f"energy difference in {case[0]}")
        print("Energy limits", case[0], caps, flush=True)
    require(total_upper*old_max**2/2 < F("1.482e-13"), "reference band total upper bound")


def main():
    source = load(SOURCE, SOURCE_SHA)
    ctx.prec, ctx.threads = 128, 1
    certify_flow(source)
    certify_energy(load(CURVATURE, CURVATURE_SHA), source["FIELDS"])


if __name__ == "__main__":
    main()
