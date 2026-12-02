#!/usr/bin/env python3
"""Replay the five-tower spread bound over the entire small-clock band."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
MODEL = "ch39-trivial-flat-boundary-physical-gauge-intersection"
WINDOW = "ch39-uniform-collision-gauge-window-on-interior"
GRAM = "ch39-equivariant-low-spectrum-spin-gauge-obstruction"
SPECTRUM = "ch39-instantonic-collision-twist-spectrum"
SOURCE_HASHES = {
    f"{MODEL}.py": "2a319e29e8f9eb836a949e5e07430d3a492f784b573cb3f40cb3f13fab418b95",
    f"{WINDOW}.py": "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    f"{GRAM}.py": "27337663c0f79c8432ba108128189807ec4353e1e97d672705e5029b6f574037",
    f"{SPECTRUM}.py": "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    "ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.md":
        "7a7694eaf8102367156ae71a6333667d2ff992c93427ba429a7a32387259a6d6",
    "ch39-cyclic-unbroken-standard-model-universal-multiplets.md":
        "6eb88103934b1f1072f62d6b6ca14bbe4f0722774c775463ace70a281e7df698",
}


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def ball(value):
    rational = F(value)
    return arb(rational.numerator) / rational.denominator


def verify_source(name, digest):
    require(sha256((HERE / name).read_bytes()).hexdigest() == digest, name)


def gap_and_exposure_bound(max_charge):
    gram = run_path(str(HERE / f"{GRAM}.py"))
    spectrum = run_path(str(HERE / f"{SPECTRUM}.py"))
    window = run_path(str(HERE / f"{WINDOW}.py"))
    direction = spectrum["SHORT"]
    norm_squared = spectrum["norm_squared"](direction)
    require(norm_squared == 2, "Q[e] = 2")
    h = gram["to_steps"](tuple(F(entry, 2) for entry in direction))
    for sign in (-1, 1):
        lift = gram["combine"](h, 2, sign)
        coordinate_floor = sum(spectrum["balanced"](x)**2 for x in lift)
        require(sum(lift) == 0 and coordinate_floor == sum(x*x for x in lift) == 1,
                "the rotated scalar Gram lines have squared gap 1")

    _, momentum = window["lattice_shells"]()

    def theta_upper(time):
        rate = arb(time)
        finite = sum(count * (-rate * q).exp() for q, count in momentum.items())
        return finite + window["gaussian_cube_tail"](rate)

    gap_at_h = ball("0.12")
    gram_ceiling = (3 * gap_at_h).exp() * theta_upper(3) + 4 * gap_at_h
    require(gram_ceiling < ball("1.985"), "Gram inequality excludes s(h) <= 0.12")

    radius = ball(F(1, 1000))
    root_shift = max_charge * radius * ball(norm_squared).sqrt()
    require(root_shift < gap_at_h.sqrt(), "the shifted square root stays positive")
    gap = (gap_at_h.sqrt() - root_shift)**2
    require(gap > ball("0.11419"), "whole-band gap > 0.11419")

    theta_one = (1 + 2 / (arb(1).exp() - 1))**4
    require(theta_one < 25, "Theta_0(1) < 25")
    theta_five = ball("1.025")
    trace_five = 4 * theta_five
    require(theta_upper(5) < theta_five,
            "Theta_0(5) < 1.025 and K_theta(5) < 4.1")

    pi = arb.pi()
    sqrt_five = arb(5).sqrt()
    minimum_winding = ball(F(4, 5))
    early = (2 / sqrt_five) * (1 + 1 / (pi**2 * minimum_winding)) * (
        sqrt_five * 25 / pi**2 - 1
    )
    middle = (4 * 25 + 55 * theta_five) / pi**2
    late = trace_five * (-55 * gap).exp() / (60 * gap)
    exposure = 4 * pi**2 * (max_charge * radius)**2 * (early + middle) + late
    eta = ball("0.030319")
    require(exposure < eta, "uniform single-tower exposure difference < 0.030319")
    print(f"band squared gap formula = {gap.str(18)} > 0.11419")
    print(f"winding integral upper bounds on (0,1] and [1,60] = "
          f"{early.str(18)}, {middle.str(18)}")
    print(f"late exposure bound = {late.str(18)}")
    print(f"combined exposure bound = {exposure.str(18)} < 0.030319")
    return eta


def check_gauge_bound(model, weights, eta):
    dot = model["dot"]
    j = model["J_PROJECTOR"]
    beta = model["SM"]
    span = beta[0] - beta[2]
    require(span > 0 and j == (beta[1] - beta[2], -span, beta[0] - beta[1]),
            "the source scalar projection and the spread normalization agree")
    require(sum(j) == dot(j, beta) == 0, "the scalar projection kills shifts and running")
    totals = tuple(map(sum, zip(*weights, strict=True)))
    require(totals == (F(8, 3),) * 3 and all(w >= 0 for row in weights for w in row),
            "the five Dirac weights in each gauge component sum to 8/3")

    pi = arb.pi()
    a1, a2, a3 = (4 * pi / ball(g)**2 for g in model["GAUGE_INPUT"])
    j0 = dot(tuple(map(ball, j)), (a1, a2, a3))
    require(j0 < 0, "the pure-SM scalar projection is negative")
    reference_spread = -j0 / ball(span)
    require(ball("3.656027090197569") < reference_spread < ball("3.656027090197570"),
            "published exact-degeneracy spread is reproduced")

    log_crossing = 2 * pi * (a1 - a3) / ball(span)
    mu = model["MU0"] * log_crossing.exp()
    require(ball("239515599633069") < mu < ball("239515599633072"),
            "the exact-degeneracy optimal scale is reproduced")

    spread_floor = reference_spread - 8 * eta / (3 * pi)
    require(spread_floor > ball("3.63029"), "the common-shift error leaves spread > 3.63029")
    projected_weight = sum(abs(dot(j, row)) for row in weights)
    require(projected_weight == F(536, 15), "sum of absolute projected Dirac weights")
    projected_floor = reference_spread - ball(projected_weight / span) * eta / (2 * pi)
    require(projected_floor > ball("3.6404"), "the direct projection leaves spread > 3.6404")
    print(f"published d=0 spread = {reference_spread.str(21)}")
    print(f"published d=0 optimal mu/GeV = {mu.str(21)}")
    print(f"band spread floor, common-shift bound = {spread_floor.str(18)} > 3.63029")
    print(f"band spread floor, direct projection = {projected_floor.str(18)} > 3.6404")


def main():
    for name, digest in SOURCE_HASHES.items():
        verify_source(name, digest)
    ctx.prec = 192
    ctx.threads = 1
    model = run_path(str(HERE / f"{MODEL}.py"))
    weights = [model["dirac_weights"](q, color, weak)
               for _, q, color, weak in model["FIELDS"]]
    max_charge = max(abs(q) for _, q, _, _ in model["FIELDS"])
    require(max_charge == 6 and len(weights) == 5, "the original five-tower field table")
    check_gauge_bound(model, weights, gap_and_exposure_bound(max_charge))


if __name__ == "__main__":
    main()
