#!/usr/bin/env python3
"""Certify the periodic-spin satellite-arc bounds using outward intervals."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
WINDOW = "ch39-uniform-collision-gauge-window-on-interior"
COLLISION = "ch39-instantonic-collision-twist-spectrum"
BOUNDARY = "ch39-relative-dirac-boundary-scheme"
SOURCES = {
    f"{WINDOW}.md": "c0fb8d8266de7a706451937fea380ec3ac4065c50f611620eaadb5fdd7322255",
    f"{WINDOW}.py": "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    f"{COLLISION}.md": "ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f",
    f"{COLLISION}.py": "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
    f"{BOUNDARY}.py": "c75ea1a9a4c38ff72b75e57f8bae4f8a8f0fb5c847c898ec5128f2ea4a8bd708",
    "ch39-global-finite-energy-dirac-threshold-window.md":
        "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
}
V = (F(2, 3), -F(6, 5), F(8, 15))
J = (F(23, 6), -F(111, 10), F(109, 15))
RADIUS = F("0.0091")
SPLIT = F(3)
TAIL_GAP = F("0.055")
MASS_CAP = F("0.2")
GAP_FACTOR = F("0.90")
MU_MIN, MU_MAX = 10**13, 10**17


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def verify_fields(source, beta):
    fields = source["source_fields"]()
    assert tuple((name, charge) for name, charge, _ in fields) == (
        ("Q", 1), ("U", -4), ("D", 2), ("L", -3), ("E", 6), ("N", 0)
    )
    charges = tuple(charge for _, charge, _ in fields[:5])
    rows = tuple(
        (F(charge**2 * color * weak, 45),
         F(2 * color, 3) if weak == 2 else F(0),
         F(2 * weak, 3) if color == 3 else F(0))
        for charge, color, weak in zip(charges, (3, 3, 3, 1, 1), (2, 1, 1, 2, 1), strict=True)
    )
    assert tuple(map(sum, zip(*rows, strict=True))) == (F(8, 3),) * 3
    b_le = tuple(left + right for left, right in zip(*rows[3:], strict=True))
    assert b_le == (F(6, 5), F(2, 3), F(0))
    assert sum(V) == dot(V, b_le) == 0
    assert dot(V, beta) == F(14, 5)
    assert J == (beta[1] - beta[2], beta[2] - beta[0], beta[0] - beta[1])
    assert sum(J) == dot(J, beta) == 0
    assert tuple(dot(J, row) for row in rows) == (
        -12, F(134, 15), F(88, 15), -F(88, 15), F(46, 15)
    )
    weights = tuple(dot(V, row) for row in rows)
    assert weights == (-F(8, 5), F(16, 15), F(8, 15), -F(8, 15), F(8, 15))
    assert weights[0] + weights[1] + weights[2] == weights[3] + weights[4] == 0

    for anchor, partner in ((0, 1), (0, 2), (3, 4)):
        charge_sum = charges[anchor] + charges[partner]
        assert charge_sum % 3 == 0 and abs(charge_sum) == 3
    assert all(charge % 3 != 0 for charge in charges[:3])
    assert max(map(abs, charges[:3])) == 4
    assert charges[3:] == (-3, 6)
    return weights


def theta_upper(window, momentum, time):
    finite = sum(count * (-time * squared).exp() for squared, count in momentum.items())
    return finite + window["gaussian_cube_tail"](time)


def verify_satellites(source, window, winding, momentum, weights):
    ball, certify = window["ball"], window["certify"]
    short = source["SHORT"]
    assert short == (0, 0, 1, -1) and source["norm_squared"](short) == 2
    steps = (*short, -sum(short))
    rotated = steps[2:] + steps[:2]
    for sign in (-1, 1):
        coefficients = tuple(x + sign * y for x, y in zip(steps, rotated, strict=True))
        assert sorted(coefficients) == [-1, -1, 0, 1, 1]
    bound_b_squared = (4 * ball(MASS_CAP**2)).exp() * theta_upper(window, momentum, arb(4))
    assert bound_b_squared < 2 - ball(GAP_FACTOR**2)
    certify("Upper expression for B^2 at s <= 0.04", bound_b_squared, "1.1813", "1.1815")
    assert GAP_FACTOR * (F(1, 3) - 4 * RADIUS) > MASS_CAP
    assert 6 * RADIUS < F(1, 2) and GAP_FACTOR * 6 * RADIUS < MASS_CAP

    uv, trace, winding_tail, momentum_tail = window["trace_bounds"](SPLIT, winding, momentum)
    assert max(winding_tail, momentum_tail) < ball("1e-15")
    certify("S(3)", uv, "0.991543", "0.991544")
    certify("4 Theta(3)", trace, "4.199041", "4.199042")
    trace_upper = ball("4.2")
    assert (5 / trace_upper).log() / ball(SPLIT) > ball(TAIL_GAP)

    normalization = 4 * arb.pi()
    positive = sum(weight for weight in weights if weight > 0)
    assert positive == F(32, 15) and sum(map(abs, weights)) == 2 * positive
    uv_bound = ball(2 * positive) * ball("0.991544") / normalization
    x = ball(SPLIT * TAIL_GAP)
    tail_bound = ball(positive) * trace_upper * x.exp() * x.expint(1) / normalization
    quark_ratio = 1 + arb(2).sqrt() * ball(3 * RADIUS / MASS_CAP)
    lepton_ratio = 1 + arb(2).sqrt() / ball(GAP_FACTOR)
    low_bound = 8 * (ball(-weights[0]) * quark_ratio.log()
                     + ball(-weights[3]) * lepton_ratio.log()) / normalization
    certify("UV bound", uv_bound, "0.33665", "0.33666")
    certify("Long-time tail bound", tail_bound, "1.16302", "1.16303")
    certify("First four levels bound", low_bound, "0.50044", "0.50046")
    total = uv_bound + tail_bound + low_bound
    certify("Total |Delta V| bound", total, "2.00013", "2.00014")
    return total


def verify_boundary(boundary, window, total):
    ball, certify = window["ball"], window["certify"]
    g, widths, q0, beta = (boundary[key] for key in ("G", "WIDTHS", "Q0", "BETA"))
    assert q0 == 1000 and q0 < MU_MIN < MU_MAX
    assert beta == (F(41, 10), -F(19, 6), -F(7))
    assert all(g_i > width > 0 for g_i, width in zip(g, widths, strict=True))
    corner = tuple(g_i - sign * width for g_i, width, sign in zip(g, widths, (1, -1, 1), strict=True))
    center_v = 4 * arb.pi() * ball(dot(V, tuple(1 / g_i**2 for g_i in g)))
    box_v = 4 * arb.pi() * ball(dot(V, tuple(1 / g_i**2 for g_i in corner)))
    loss_per_log = ball(dot(V, beta)) / (2 * arb.pi())
    loss = loss_per_log * ball(F(MU_MIN, q0)).log()
    zero_log10 = ball(q0).log() / arb(10).log() + center_v / (loss_per_log * arb(10).log())
    certify("Center SM zero log10(mu/GeV)", zero_log10, "10.103736", "10.103737")
    certify("Min required Delta V, center", loss - center_v, "2.97188", "2.97189")
    certify("Min required Delta V, input box", loss - box_v, "2.92990", "2.92991")
    assert loss - center_v > ball("2.96")
    assert total < loss - box_v and box_v - loss + total < ball("-0.9297")
    return corner


def verify_periodic_complement(corner, window, winding, momentum):
    ball = window["ball"]
    # J has the same boundary monotonicity as V.
    j_max = 4 * arb.pi() * ball(dot(J, tuple(1 / g_i**2 for g_i in corner)))
    gap, split = F(1, 3000), F(15, 4)
    uv, trace, _, _ = window["trace_bounds"](split, winding, momentum)
    correction = window["projected_bound"](F(268, 15), uv, trace, split, gap, jensen=False)
    assert j_max + correction < ball("-0.4701")
    bound_b_squared = ball(6 * gap).exp() * theta_upper(window, momentum, arb(6))
    assert bound_b_squared < 2 and ball(gap) / (2 - bound_b_squared) < ball(F("0.01828")**2)
    assert F("0.01828") / 3 < RADIUS
    print("If both Q,L gaps >= 1/3000, J < -0.4701 throughout the input box.")
    print("Periodic complement: only 0 < dist(d,Z) < 0.01828 remains to be checked.")


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads, ctx.prec = 1, 192
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    window = run_path(str(HERE / f"{WINDOW}.py"))
    source = run_path(str(HERE / f"{COLLISION}.py"))
    boundary = run_path(str(HERE / f"{BOUNDARY}.py"))
    weights = verify_fields(source, boundary["BETA"])
    winding, momentum = window["lattice_shells"]()
    total = verify_satellites(source, window, winding, momentum, weights)
    corner = verify_boundary(boundary, window, total)
    verify_periodic_complement(corner, window, winding, momentum)
    print("Both closed periodic-spin satellite arcs excluded throughout the original high window.")


if __name__ == "__main__":
    main()
