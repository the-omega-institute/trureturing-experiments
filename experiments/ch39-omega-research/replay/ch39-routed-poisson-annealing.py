"""Lift the fixed all-angle finite-height certificate to outer Poisson bounds."""

import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
CIRCLE = "ch39-609-prefix-circle-gap.json"
SIEVE = "ch39-routed-two-prime-energy-gap.json"
POISSON = "ch39-centered-poisson-gauge-windows.json"
DIGESTS = {
    CIRCLE: "b939479f78cb6afd153bdb0b8e12a68ebfb766515000cc3301726c98bdfdbe69",
    SIEVE: "f7b5961eec2ffdb1f3670c5969c9d2fce8c63cb3aa85945086ce23eb6c69d5b6",
    POISSON: "037b2aa25cc23b72d1a3f8480bac81927cb080546488ea25c663c9f2e963f6cc",
}
HEIGHT = 10**10
PREFIX = 32130158315
DELTA = "1.1257e-21"
ALPHA = "1.617614666e-8"
REFERENCE_MASS_GEV = 2 * 10**16


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def pinned(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == DIGESTS[name], f"fixed input: {name}")
    return path


def lower_ticks(value, scale):
    return int((value * scale).lower().floor().unique_fmpz())


def upper_ticks(value, scale):
    return int((value * scale).upper().ceil().unique_fmpz())


def arithmetic():
    sieve = json.loads(pinned(SIEVE).read_bytes())
    require(sieve["height_limit"] == HEIGHT and sieve["height_limit_count_with_multiplicity"] == PREFIX
            and sieve["angle_limit_turns"] == "20e-9" and sieve["sieve"]["phase_gate_turns"] == "0.001"
            and sieve["unresolved"] == [] and len(sieve["boxes"]) == 707, "finite two-prime sieve")
    poisson = json.loads(pinned(POISSON).read_bytes())["probability"]
    tail = poisson["29_over_21_with_two_prime_gate"]
    ends = tail["endpoints_height_and_exact_count"]
    require(ends[0] == [HEIGHT, PREFIX] and poisson["center"] == 0 and poisson["width"] == "1/2",
            "common height cutoff and centered preparation")
    expected_heights = [HEIGHT] + [
        HEIGHT * 2**band * (16 + step) // 16
        for band in range(7) for step in range(1, 17)
    ]
    require([height for height, _ in ends] == expected_heights, "exact grid coverage")
    grid = arb(0)
    for (lo, left_count), (_, right_count) in zip(ends[:-1], ends[1:], strict=True):
        require(right_count >= left_count, "nondecreasing pinned counts")
        grid += arb(right_count - left_count) / (arb(1) / 4 + lo**2)
    cutoff, cutoff_count = ends[-1]
    s = arb(cutoff) + arb(1) / 2
    remainder = (1 / s + 1 / (s - 1) + (s / (2 * arb.pi())).log() / 2) / cutoff
    remainder -= arb(cutoff_count) / cutoff**2
    normalizer = 1 + arb.const_euler() / 2 - (4 * arb.pi()).log() / 2
    tail_upper = (grid + remainder) / normalizer
    require(0 < tail_upper < arb(ALPHA), "full Poisson tail from the pinned count grid")
    return {
        "height_inclusive": HEIGHT,
        "prefix_with_multiplicity": PREFIX,
        "excluded_double_gate_boxes": len(sieve["boxes"]),
        "tail_grid_count_endpoints": len(ends),
        "tail_upper_ticks_1e20": upper_ticks(tail_upper, 10**20),
        "tail_probability_strict_upper": ALPHA,
    }


def prefix_gap():
    result = json.loads(pinned(CIRCLE).read_bytes())
    model = result["wall_model"]
    arithmetic = result["arithmetic_input"]
    require(model["marks_per_source_and_receiver"] == 609
            and model["sources"] == 21 and model["receivers"] == 29
            and model["lambda"] == "5e-8" and model["primes_and_weights"] == [[2, "1/2"], [3, "1/2"]]
            and model["reference_kk_scale_GeV"] == REFERENCE_MASS_GEV, "original wall model")
    require(arithmetic["height_limit_inclusive"] == HEIGHT
            and arithmetic["positive_zeros_counted_with_multiplicity"] == PREFIX
            and arithmetic["certificate_sha256"] == DIGESTS[SIEVE], "common finite arithmetic input")
    require(arb(result["threshold"]["dimensionless_strict_lower"]) > arb(DELTA),
            "published full-circle floor exceeds the preparation threshold")
    scale = result["energy_scale"] * result["ticks_per_scaled_energy_unit"]
    cells = result["exterior_closed_cells"]
    require(len(cells) == 16, "closed exterior cover")
    margin = min(cell["combined_minus_trial_lower_tick"] for cell in cells)
    bracket_left = Fraction(result["local"]["stationary_bracket_nanoturns"][0])
    t = arb(bracket_left.numerator) / (bracket_left.denominator * 10**9)
    coupling = arb(model["lambda"])
    sources = model["sources"]
    u0 = (1 - (2 * arb.pi() / 1000).cos()) / 2
    x = 2 * (arb.pi() * t).sin() / coupling
    penalty = -coupling**2 * (-sources * x * u0).expm1() / (19 * sources)
    slope = 2 * arb.pi() * coupling * u0 / 19
    inner_floor = penalty - slope**2 / (2 * arb("2.3049"))
    require(inner_floor > arb("1.1257436007990e-21"), "inner curvature and phase combination")
    require(all(arb(ticks) / scale > arb(DELTA) for ticks in (
        margin, result["boundary_17_25_minus_trial_lower_tick"],
        result["nonnegative_far_zone_minus_trial_lower_tick"],
    )), "published outer margins")
    return sources * model["marks_per_source_and_receiver"], coupling, {
        "gap_strict_lower": DELTA,
        "inner_floor_lower_ticks_1e34": lower_ticks(inner_floor, 10**34),
        "exterior_cells": len(cells),
        "energy_tick_denominator": scale,
        "min_exterior_margin_lower_ticks": margin,
        "unpenalized_boundary_lower_ticks": result["boundary_17_25_minus_trial_lower_tick"],
        "far_zero_minus_trial_lower_ticks": result["nonnegative_far_zone_minus_trial_lower_tick"],
    }


def preparation(n, coupling):
    delta, alpha = arb(DELTA), arb(ALPHA)
    mass_scale = REFERENCE_MASS_GEV**4
    mean = (1 - alpha) * delta
    examples = {}
    for name, theta in (("lambda_squared_over_N", coupling**2 / n),
                        ("delta", delta), ("delta_over_100", delta / 100)):
        floor = -theta * ((1 - alpha) * (-delta / theta).expm1()).log1p()
        require(0 < floor < mean, f"positive finite-temperature bound at {name}")
        examples[name] = lower_ticks(floor, 10**34)
    require(mean * mass_scale > arb("1.80e44") and delta * mass_scale > arb("1.80e44"),
            "reference density conversion")
    return {
        "number_of_route_marks": n,
        "reference_mass_GeV": REFERENCE_MASS_GEV,
        "Q0_in_GeV4": mass_scale,
        "prefix_mass_strict_lower": "0.99999998382385334",
        "mean_gap_strict_lower_ticks_1e34": lower_ticks(mean, 10**34),
        "mean_gap_GeV4_strict_lower": "1.80e44",
        "annealed_gap_strict_lower_ticks_1e34": examples,
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    arithmetic_result = arithmetic()
    n, coupling, angle_result = prefix_gap()
    result = {
        "arb_precision_bits": ctx.prec,
        "arithmetic": arithmetic_result,
        "all_angle": angle_result,
        "preparation": preparation(n, coupling),
    }
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
