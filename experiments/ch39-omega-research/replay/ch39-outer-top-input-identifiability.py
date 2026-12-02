#!/usr/bin/env python3
"""Replay the flavor backgrounds and the outer gauge test at the same zero."""

import json
import sys
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

SOURCES = {
    "ch39-outer-actual-zero-exact-gauge.py":
        "d7bb1df1514b3441820859ecd08380d30524cf5d4feb330502957dec4fe278c4",
    "ch39-2852211511-two-prime-ckm.py":
        "a5938b4877c1ad27dc3835041f40b2e09d30c89e69c10a34a1fd5b696266fa6e",
    "ch39-six-edge-algebraic-quark-observables.py":
        "3c1483973ce257459e6f6c8e123f8f91e6f49779e2fabbbfb9285ac91dba7bd7",
}
ORDINAL = 2_852_211_511
CENTER_TOP = "0.8616"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def load(name):
    path = Path(__file__).with_name(name)
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"source digest: {name}")
    return run_path(str(path))


def gauge_certificate(outer, two_prime):
    ctx.prec, ctx.threads = 160, 1
    prior = run_path(str(outer["source"](outer["FLOW"])))
    with redirect_stdout(sys.stderr):
        flow, fixed = prior["setup"]()
    ball, ticks = outer["ball"], prior["ticks"]
    shift = max(abs(q) for q, *_ in flow.fields) * arb(2).sqrt() * ball(Fraction("93.45") / 10**9)
    half_gap = ball("0.12").sqrt()
    require(shift < half_gap and (half_gap - shift)**2 > ball("0.11999")
            and shift < 1 and (1 - shift)**2 > ball("0.99"), "outer spectral tail domain")
    flow.eps += 1000 * ball(outer["HEAT_ERROR"])
    data = json.loads(outer["source"](outer["WITNESSES"]).read_text(encoding="utf-8"))
    row, = (row for row in data["outer_rows"] if row["ordinal"] == ORDINAL)
    _, u, d, arithmetic = outer["clocks"](fixed, row, ball(prior["ETA"]))
    ctx.prec = 192
    prime_d, eta, prime_zero = two_prime["zero_clocks"]()
    require(prime_zero["ordinal"] == ORDINAL and prime_d.overlaps(d), "same actual zero and angle")

    ctx.prec = 160
    absolute_d = abs(d) * 10**9
    masses = outer["absolute_angle"](flow, absolute_d.lower(), absolute_d.upper())
    time_ticks, gap_ticks = outer["TIME_TICKS"], outer["GAP_TICKS"]

    def record(top):
        root, gap, left, right, rate = prior["evolve"](flow, masses, top, outer["CENTER"])
        result = {
            "D12_root_time_ticks": ticks(root, time_ticks),
            "D12_root_scale_gev": ticks(flow.mu0 * root.exp(), 1),
            "D23_at_D12_root_ticks": ticks(gap, gap_ticks),
            "left_D12_ticks": ticks(left, gap_ticks),
            "right_D12_ticks": ticks(right, gap_ticks),
            "physical_D12_rate_upper_ticks": ticks(rate, time_ticks)[1],
        }
        require(result["left_D12_ticks"][0] > 0 > result["right_D12_ticks"][1]
                and result["physical_D12_rate_upper_ticks"] < 0, "directed full-window root check")
        return result

    lo, hi = outer["TIGHT_TOP"]
    center, left, right = (record(ball(y)) for y in (CENTER_TOP, lo, hi))
    require(center["D23_at_D12_root_ticks"][0] > 0, "no crossing at the external center")
    require(left["D23_at_D12_root_ticks"][0] > 0 > right["D23_at_D12_root_ticks"][1],
            "strict signs at the published crossing endpoints")
    return d, eta, {
        "ordinal": ORDINAL,
        "arithmetic": arithmetic,
        "clock_tick_denominator": outer["CLOCK_TICKS"],
        "first_clock_ticks": ticks(u, outer["CLOCK_TICKS"]),
        "signed_nanoturn_ticks": ticks(d * 10**9, outer["CLOCK_TICKS"]),
        "physical_scale_window_gev": prior["MU"],
        "boundary_scale_gev": flow.mu0,
        "time_and_rate_tick_denominator": time_ticks,
        "gap_tick_denominator": gap_ticks,
        "time_faces": [str(outer["CENTER"] - prior["HALF_WIDTH"]),
                       str(outer["CENTER"] + prior["HALF_WIDTH"])],
        "step_cap": str(prior["STEP"]),
        "finite_grid_heat_tolerance": str(outer["HEAT_ERROR"]),
        "fixed_center_case": {CENTER_TOP: center},
        "crossing_case": {
            "open_top_interval": [lo, hi],
            "endpoints": {lo: left, hi: right},
            "whole_interval": record(ball(lo).union(ball(hi))),
        },
    }


def flavor_certificate(d, eta, two_prime, six_edge):
    ctx.prec = 192
    load_prime = two_prime["load"]
    central = two_prime["central_fit"](
        eta, load_prime("ch39-two-prime-schur-ckm.py"),
        load_prime("ch39-frozen-prime-amplitude-holdouts.py"),
        load_prime("ch39-integer-prime-clock-ckm.py"),
    )

    model = run_path(str(Path(__file__).with_name("ch39-cp-ensemble-test.py")))
    ctx.prec, ctx.cap = 256, 3
    flavor = model["flavor"]
    factor = six_edge["geometric_factor"](flavor["geom"])
    matrix = flavor["reference_matrix"]()
    phase = model["two"]["invariant"]["phase"]
    readings = model["matrix_readings"]
    require(abs(d) < arb("1e-7"), "actual angle in the thirteen-reading certificate")
    probabilities, eigenvalues, signed_j = readings(matrix, phase(factor * (2 * arb.pi() * d).cos()))
    _, reference = flavor["singlet"](11661)
    p0, e0, j0 = readings(matrix, phase(reference))
    require(len(probabilities) == 9 and len(eigenvalues) == 3 and j0 > 0,
            "nine CKM probabilities, three down eigenvalues and positive reference J")
    require(all(abs(p / ref - 1) < arb(".000885")
                for p, ref in zip(probabilities, p0, strict=True)), "nine CKM probability bounds")
    require(all(abs((value / ref).sqrt() - 1) < arb("1.57e-7")
                for value, ref in zip(eigenvalues, e0, strict=True)), "down singular value bounds")
    require(abs(signed_j / j0 - 1) < arb(".000541"), "signed J bound")
    ticks = two_prime["ticks"]
    return {
        "tick_denominator": two_prime["SCALE"],
        "two_prime_center_readings": central["readout"],
        "six_edge_at_same_angle": {
            "calibration_zero_ordinal": 11661,
            "CKM_moduli_squared_by_column": list(map(ticks, probabilities)),
            "down_singular_values": [ticks(value.sqrt()) for value in eigenvalues],
            "signed_J": ticks(signed_j),
        },
    }


def main():
    outer, two_prime, six_edge = (
        load(name) for name in SOURCES
    )
    d, eta, gauge = gauge_certificate(outer, two_prime)
    flavor = flavor_certificate(d, eta, two_prime, six_edge)
    print(json.dumps({"sources_sha256": SOURCES, "gauge": gauge, "flavor": flavor},
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
