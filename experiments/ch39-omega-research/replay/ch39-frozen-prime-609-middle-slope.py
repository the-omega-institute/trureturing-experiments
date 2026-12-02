#!/usr/bin/env python3
"""Certify the fixed-prime 609 radial slope throughout the middle gauge window."""

from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
import json
import sys
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

TRACE_SHA = "304ca5086b82e639bd7426455423d953a688a1edfe4845e049a6b675280272eb"
MODEL_SHA = "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9"
HEIGHT_TICKS = (919286174487318177514880508036996436907071,
                919286174487318177514880508036996437312074)
HEIGHT_SCALE = 2**108
EDGES = tuple(map(Fraction, ("6.718", "6.809", "6.90")))
PHASE_CELLS = 12
SECANT = "0.25"


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def load(name, digest):
    file = Path(__file__).with_name(name)
    require(sha256(file.read_bytes()).hexdigest() == digest, f"published source digest: {name}")
    return run_path(str(file))


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def outward(value, places):
    scaled = value * 10**places
    lower = scaled.lower().floor().unique_fmpz()
    upper = scaled.upper().ceil().unique_fmpz()
    require(lower is not None and upper is not None, "integer outward endpoints")
    return [int(lower), int(upper)]


def phase_secants(trace, marks, x, radius, pi):
    """Bound all fixed-direction secants at x using angular semiconvexity."""
    h = ball(SECANT)
    step = pi / PHASE_CELLS
    w = [radius * acb(0, k * step).exp() for k in range(PHASE_CELLS + 1)]
    below = [trace(marks, x, direction) for direction in w]
    above = [trace(marks, x+h, direction) for direction in w]
    require(below[-1] < below[0] and above[-1] < above[0], "strict energy endpoint order")

    # For b(psi)=L(x,psi)+rx psi^2/2, b'' >= 0. Reflection supplies
    # the extra sample past each end of [0,pi].
    extended = [below[1], *below, below[-2]]
    quadratic_difference = radius * x * step**2
    differences = [
        left - 2*middle + right + quadratic_difference
        for left, middle, right in zip(extended[:-2], extended[1:-1], extended[2:], strict=True)
    ]
    require(all(delta >= 0 for delta in differences), "nonnegative convex second differences")
    caps = []
    for i, (d_a, d_b) in enumerate(zip(differences[:-1], differences[1:], strict=True)):
        # The chord defect is bounded by min(s*d_a, (1-s)*d_b),
        # with maximum at their intersection for s in [0,1].
        d_a, d_b = d_a.upper(), d_b.upper()
        defect = d_a * d_b / (d_a + d_b)
        chord_cap = max((above[i]-below[i]).upper(), (above[i+1]-below[i+1]).upper())
        caps.append((chord_cap + defect + radius * h * step**2 / 8) / h)
    return caps


def certificate():
    ctx.prec, ctx.threads = 160, 1
    model = load("ch39-finite-routed-wilson-trace.py", MODEL_SHA)
    trial = load("ch39-routed-actual-zero-trial.py", TRACE_SHA)
    senders, receivers = (model[key] for key in ("SENDERS", "RECEIVERS"))
    marks = senders * receivers
    require((marks, senders, receivers) == (trial["MARKS"], trial["SOURCES_COUNT"], trial["RECEIVERS"])
            == (609, 21, 29), "original finite 609 routing")
    require(model["LAMBDA"] == trial["LAMBDA"] == Fraction("5e-8")
            and model["GAUGE_WINDOW"] == (EDGES[0], EDGES[-1]), "original scale and gauge window")
    # The imported near-wall bound includes the flat wall, the 1e-6
    # curvature tolerance and the published short-line variation.
    lower_stiffness, upper_stiffness = model["STIFFNESS"]
    require(lower_stiffness == Fraction("18.212591575"), "published near-wall floor")
    with redirect_stdout(sys.stderr):
        model["matter_bounds"]()
    pi, coupling = arb.pi(), ball(model["LAMBDA"])
    low, high = (arb(tick) / HEIGHT_SCALE for tick in HEIGHT_TICKS)
    eta_real = ((low.union(high)) * (arb(3)/2).log()).cos()
    radius = ((1 + eta_real) / 2).sqrt()
    require(ball("0.19823917309451767") < eta_real < ball("0.19823917309451768")
            and ball("0.77402815617215039") < radius < ball("0.77402815617215040"),
            "radius from the published critical-line calibration interval")

    # Check the shared positive convolution against the original aligned trace.
    trace = trial["log_trace"]
    x_reference = model["tilt"](EDGES[0])
    require(abs(trace(marks, x_reference, acb(1)) - model["trace"](marks, x_reference)[0])
            < ball("1e-30"), "independent aligned two-weight control")

    rows = []
    for a, b in zip(EDGES[:-1], EDGES[1:], strict=True):
        x = model["tilt"](b)
        t_lower = ball(a) / 10**9
        caps = phase_secants(trace, marks, x, radius, pi)
        radial = max(cap.upper() for cap in caps)
        require(radial > 0, "positive uniform response ceiling")
        angular = pi * radius * x
        restoring_scale = 2*pi*coupling
        k_cap = (restoring_scale * radial + coupling**2 * angular) / t_lower
        slope_floor = (ball(lower_stiffness) - k_cap.upper()) * t_lower
        require(k_cap < ball("16.9") and slope_floor > ball("8.81e-9"),
                f"strict inward force on angle cell {a} to {b}: K_req < {k_cap}")
        rows.append({
            "nanoturn_endpoints": [str(a), str(b)],
            "x_upper_endpoint_ticks_1e12": outward(x, 12)[1],
            "phase_box_R_upper_ticks_1e12": [outward(cap, 12)[1] for cap in caps],
            "phase_chain_K_upper_ticks_1e12": outward(coupling**2 * angular / t_lower, 12)[1],
            "total_K_upper_ticks_1e9": outward(k_cap, 9)[1],
            "outward_slope_lower_ticks_1e18": outward(slope_floor, 18)[0],
        })
    return {
        "working_precision_bits": ctx.prec,
        "trace_sha256": TRACE_SHA,
        "angle_window_nanoturns": [str(EDGES[0]), str(EDGES[-1])],
        "cover": {"phase_step": f"pi/{PHASE_CELLS}", "reflect": True, "x_secant_step": SECANT,
                  "angle_cells": rows},
        "calibration_height_dyadic_endpoints": [str(tick) for tick in HEIGHT_TICKS],
        "calibration_height_denominator": HEIGHT_SCALE,
        "frozen_relative_phase_real_ticks_1e17": outward(eta_real, 17),
        "radius_ticks_1e17": outward(radius, 17),
        "matter_stiffness_enclosure": [str(lower_stiffness), str(upper_stiffness)],
        "lambda": str(model["LAMBDA"]),
        "kk_scale_GeV": 2 * 10**16,
        "marks": marks,
        "senders": senders,
        "receivers": receivers,
        "strict_uniform_K_req_upper": "16.9",
        "strict_uniform_outward_slope_lower": "8.81e-9",
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
