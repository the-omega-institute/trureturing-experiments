#!/usr/bin/env python3
"""Enclose the fixed-kernel Wilson and flavor Haar volumes with rational arithmetic."""

from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path

import flint
from flint import arb, ctx


HERE = Path(__file__).resolve().parent
ARC_FILE = "ch39-frozen-two-prime-ckm-phase-arcs.json"
RETURN_FILE = "ch39-frozen-natural-coherent-kernel-first-return.json"
PUBLISHED_SHA256 = {
    ARC_FILE: "0188516e93e6ae0a282fa21fd118a9d8c8a553ac653e7bf7f83f460ae475a628",
    RETURN_FILE: "188c9b591d76d0cb4a6cd422772617c03e8b6a0be9b8e5f4e249fcbe3e61e434",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_published(name):
    data = (HERE / name).read_bytes()
    require(sha256(data).hexdigest() == PUBLISHED_SHA256[name], f"changed input: {name}")
    return json.loads(data)


def atan_bounds(x, terms):
    """Even partial sum and the next odd partial sum."""
    require(0 < x < 1 and terms > 0 and terms % 2 == 0, "invalid arctan series")
    partial = sum((-1)**k * x**(2*k + 1) / (2*k + 1) for k in range(terms))
    return partial, partial + x**(2*terms + 1) / (2*terms + 1)


def pi_bounds():
    a_low, a_high = atan_bounds(Fraction(1, 5), 26)
    b_low, b_high = atan_bounds(Fraction(1, 239), 26)
    return 16*a_low - 4*b_high, 16*a_high - 4*b_low


def half_angle_width_bounds(arc):
    a, b = map(Fraction, arc)
    require(0 < a < b < 1, "arc must lie inside the first chart")
    return atan_bounds((b - a) / (1 + a*b), 8)


def outward_ticks(bounds, scale):
    low, high = bounds
    return [floor(low*scale), ceil(high*scale)]


def measures(density, nzeros):
    low, high = density
    require(0 < low < high, "density must have strictly positive lower bound")
    return {
        "density_ticks_1e30": outward_ticks(density, 10**30),
        "reciprocal_ticks_1e3": outward_ticks((1/high, 1/low), 10**3),
        "haar_volume_times_nzeros_ticks_1e21": outward_ticks(
            (nzeros*low, nzeros*high), 10**21
        ),
    }


def compute_case(arc, first_return, pi, nzeros, stable_length):
    require(
        arc["ordinal"] == first_return["calibration_ordinal"]
        and arc["pair"] == first_return["pair"]
        and arc["fixed_kernel"] == first_return["fixed_kernel"]
        and arc["outer_arc_rational_t"] == first_return["outer_arc_rational_t"],
        "the phase arc and angle window must use the same fixed kernel",
    )
    inner = arc["inner_arc_rational_t"]
    outer = arc["outer_arc_rational_t"]
    a_out, b_out = map(Fraction, outer)
    a_in, b_in = map(Fraction, inner)
    require(0 < a_out < a_in < b_in < b_out < 1, "expected strict arc nesting")
    atan_low, _ = half_angle_width_bounds(inner)
    _, atan_high = half_angle_width_bounds(outer)
    pi_low, pi_high = pi
    phase_length = (atan_low/pi_high, atan_high/pi_low)

    d_low, d_high = map(Fraction, first_return["abs_d_turns_closed"])
    require(0 < d_low < d_high < Fraction(1, 2), "invalid reflected Wilson window")
    d_length = 2*(d_high - d_low)
    density = tuple(d_length * bound for bound in phase_length)
    return {
        "pair": arc["pair"],
        "published_first_return_ordinal": arc["ordinal"],
        "log_gauge_scale": first_return["log_gauge_scale"],
        "absolute_d_window_turns": first_return["abs_d_turns_closed"],
        "reflected_wilson_length_turns": str(d_length),
        "phase_inner_half_angle_chart": inner,
        "phase_outer_half_angle_chart": outer,
        "phase_length_turns_ticks_1e21": outward_ticks(phase_length, 10**21),
        "all_first_clock": measures(density, nzeros),
        "with_stable_first_clock_window": measures(
            tuple(stable_length * bound for bound in density), nzeros
        ),
    }


def main():
    arcs = read_published(ARC_FILE)
    first = read_published(RETURN_FILE)
    require(
        arcs["angle_box"] == first["angles_closed"]
        and arcs["rho_box"] == first["rho_closed"],
        "expected the same five flavor windows",
    )
    ctx.prec = 192
    height = 10**10
    count_ball = arb(height).zeta_nzeros()
    count = count_ball.unique_fmpz()
    require(count is not None and count_ball == arb(count), "N(T) must be exact")
    nzeros = int(count)
    stable_wall_distance = Fraction(1, 50)
    stable_length = 1 - 4*stable_wall_distance
    pi = pi_bounds()
    rows = [
        compute_case(arc, first_return, pi, nzeros, stable_length)
        for arc, first_return in zip(arcs["cases"], first["cases"], strict=True)
    ]
    low, middle = sorted(
        tuple(map(Fraction, row["absolute_d_window_turns"])) for row in rows
    )
    require(low[1] < middle[0], "same-index exclusivity requires disjoint Wilson windows")
    result = {
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "input_sha256": PUBLISHED_SHA256,
        "height": height,
        "nzeros_at_height_counted_with_multiplicity": nzeros,
        "nzeros_python_flint_version": flint.__version__,
        "nzeros_precision_bits": ctx.prec,
        "stable_first_clock_minimum_wall_distance_turns": str(stable_wall_distance),
        "stable_first_clock_length_turns": str(stable_length),
        "same_index_intersection_empty": True,
        "cases": rows,
    }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
