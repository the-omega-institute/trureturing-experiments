#!/usr/bin/env python3
"""Interval replay for the periodic-spin five-tower exclusion."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
HEAT_REPLAY = "ch39-uniform-collision-gauge-window-on-interior.py"
SOURCES = {
    HEAT_REPLAY: "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    "ch39-uniform-collision-gauge-window-on-interior.md":
        "c0fb8d8266de7a706451937fea380ec3ac4065c50f611620eaadb5fdd7322255",
    "ch39-instantonic-collision-twist-spectrum.md":
        "ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f",
    "ch39-global-finite-energy-dirac-threshold-window.md":
        "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
}
FIELDS = {
    "Q": (1, 3, 2), "U": (-4, 3, 1), "D": (2, 3, 1),
    "L": (-3, 1, 2), "E": (6, 1, 1),
}
FLOW = {("Q", "D"): F(88, 15), ("Q", "U"): F(92, 15),
        ("L", "U"): F(42, 15), ("L", "E"): F(46, 15)}
C = F(63, 100)
SATURATION = F(1, 5)
CENTRAL_RADIUS = F(1, 12)
RESONANT_ROLE_RADIUS = F(1, 400)


def verify_projection(ball):
    b12, b23 = F(109, 15), F(23, 6)
    projected = {}
    for name, (charge, color, weak) in FIELDS.items():
        b1 = F(charge**2 * color * weak, 45)
        b2 = F(2 * color, 3) if weak == 2 else 0
        b3 = F(2 * weak, 3) if color == 3 else 0
        projected[name] = b23 * (b1 - b2) - b12 * (b2 - b3)
    assert all(flow > 0 and projected[src] < 0 < projected[dst]
               for (src, dst), flow in FLOW.items())
    assert all(weight == sum(flow for (_, dst), flow in FLOW.items() if dst == name)
               - sum(flow for (src, _), flow in FLOW.items() if src == name)
               for name, weight in projected.items())
    positive = sum(FLOW.values())
    assert positive == F(268, 15)

    # The minimum required correction lies at (g1 low, g2 high, g3 low).
    center = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
    widths = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
    corner = (center[0] - widths[0], center[1] + widths[1], center[2] - widths[2])
    weights = (b23, -(b12 + b23), b12)
    required = [-4 * arb.pi() * ball(sum(w / g**2 for w, g in zip(weights, point)))
                for point in (center, corner)]
    return positive, *required


def verify_rotation():
    short = (0, 0, 1, -1, 0)
    rotated = short[2:] + short[:2]
    assert all(a * b == 0 for a, b in zip(short, rotated))
    for sign in (-1, 1):
        role = [a + sign*b for a, b in zip(short, rotated)]
        assert sorted(role) == [-1, -1, 0, 1, 1]
    assert sum(short) == 0 and sum(x*x for x in short) == 2


def light_bound(ratios, ball):
    # Four modes, a factor of two for ratios of square masses, and 1/(4 pi).
    return 2 / arb.pi() * sum(
        ball(flow) * (1 + arb(2).sqrt() * ball(ratios[pair])).log()
        for pair, flow in FLOW.items()
    )


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads, ctx.prec = 1, 192
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    heat = SimpleNamespace(**run_path(str(HERE / HEAT_REPLAY)))
    ball, certify = heat.ball, heat.certify
    verify_rotation()
    positive, center, required = verify_projection(ball)
    certify("Required Delta J at 1 TeV center", center, "40.58190070", "40.58190071")
    certify("Minimum required Delta J in input box", required, "40.06000838", "40.06000839")

    winding, momentum = heat.lattice_shells()
    short, trace3, short_tail, trace_tail = heat.trace_bounds(F(3), winding, momentum)
    assert short_tail < ball("1e-15") and trace_tail < ball("1e-15")
    certify("S(3)", short, "0.991543", "0.991544")
    certify("Rank-four heat majorant at 3", trace3, "4.199041", "4.199042")
    _, trace4, _, _ = heat.trace_bounds(F(4), winding, momentum)
    theta4 = trace4 / 4
    certify("Theta(4)", theta4, "1.006712", "1.006713")
    overlap_b2 = ball(4 * SATURATION**2).exp() * ball("1.007")
    assert theta4 < ball("1.007") and 1 - overlap_b2/2 > ball(C**2)

    uv = 2 * ball(positive) / (4 * arb.pi()) * ball("0.991544")
    heat_cap = ball("4.2")
    e5_bound = (5 / heat_cap).log() / 3
    certify("Uniform lower bound for E5", e5_bound, "0.05811779", "0.05811780")
    x = 3 * ball("0.055")
    assert trace3 < heat_cap and e5_bound > x/3
    tail = ball(positive) / (4 * arb.pi()) * heat_cap * x.exp() * x.expint(1)
    certify("UV bound", uv, "2.819523", "2.819524")
    certify("IR upper-tail bound", tail, "9.740317", "9.740318")

    assert F("0.027") < CENTRAL_RADIUS
    assert max(abs(q) for q, _, _ in FIELDS.values()) * CENTRAL_RADIUS == F(1, 2)
    assert max(C * abs(FIELDS[src][0]) * CENTRAL_RADIUS for src, _ in FLOW) < SATURATION
    central = {
        (src, dst): abs(abs(FIELDS[src][0]) - abs(FIELDS[dst][0])) / (C * abs(FIELDS[src][0]))
        for src, dst in FLOW
    }
    central_light = light_bound(central, ball)
    certify("Central four-mode bound", central_light, "15.677330", "15.677331")
    certify("Central total bound", uv + tail + central_light, "28.237171", "28.237172")
    assert required - (uv + tail + central_light) > ball("11.822")

    # Outside the small 3d resonances, the folded-role differences are <= 1/2.
    max_folded_ratio = F(1, 2) / SATURATION
    assert C * RESONANT_ROLE_RADIUS < SATURATION
    outer = {
        ("Q", "D"): max(1/C, max_folded_ratio),
        ("Q", "U"): max(3/C, max_folded_ratio),
        ("L", "U"): F(1, 2) / (C * RESONANT_ROLE_RADIUS),
        ("L", "E"): max(1/C, max_folded_ratio),
    }
    outer_light = light_bound(outer, ball)
    certify("Other periodic angles, four-mode bound", outer_light, "27.475935", "27.475936")
    certify("Other periodic angles, total bound", uv + tail + outer_light, "40.035776", "40.035777")
    assert required - (uv + tail + outer_light) > ball("0.024")
    assert RESONANT_ROLE_RADIUS / 3 == F(1, 1200) < CENTRAL_RADIUS
    print("Certified: |d| <= 1/12; also dist(3d, Z) >= 1/400 (full towers).")


if __name__ == "__main__":
    main()
