#!/usr/bin/env python3
"""Certify three necessary arcs for the original 0011 one-loop field table."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from json import loads
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
GRAM = "ch39-equivariant-low-spectrum-spin-gauge-obstruction"
WINDOW = "ch39-uniform-collision-gauge-window-on-interior"
MODEL = "ch39-trivial-flat-boundary-physical-gauge-intersection"
SPECTRUM = "ch39-instantonic-collision-twist-spectrum"
SOURCE_HASHES = {
    f"{GRAM}.md": "53d4b53234c5c851bcf2c6b5b442be15d6e637b2f028d3abd8e56c146b407b3c",
    f"{GRAM}.py": "27337663c0f79c8432ba108128189807ec4353e1e97d672705e5029b6f574037",
    f"{WINDOW}.md": "c0fb8d8266de7a706451937fea380ec3ac4065c50f611620eaadb5fdd7322255",
    f"{WINDOW}.py": "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    f"{MODEL}.py": "2a319e29e8f9eb836a949e5e07430d3a492f784b573cb3f40cb3f13fab418b95",
    f"{SPECTRUM}.py": "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    "ch39-cyclic-serre-phase-exception-set.md":
        "cbb8022c53f5b4b7473b87b2d6752fea58cfd3f0440b1d4b5fc324f4254e9c83",
    "ch39-six-magnetic-box-frequency.md":
        "de3cc5336eaeef2f8443e80aef6c3f33a46272d40d319ece6e26c9782579cf84",
}
CENTER_RADIUS = F(3, 250)
SATELLITE_RADIUS = F(1, 10000)
ARCS = tuple((center - width, center + width) for center, width in (
    (F(1, 6), SATELLITE_RADIUS),
    (F(1, 2), CENTER_RADIUS),
    (F(5, 6), SATELLITE_RADIUS),
))
PREFIX_SHA256 = "8cbfba3003abb65be8acc1796737f40649b1811fc2358e2008507b84166f2739"


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def check_geometry(gram, spectrum):
    direction = spectrum["SHORT"]
    require(direction == (0, 0, 1, -1), "original short line")
    steps = gram["to_steps"](direction)
    spin = gram["to_steps"]((F(0), F(0), F(1, 2), F(1, 2)))
    require(all((a - F(b, 2)) % 1 == 0 for a, b in zip(spin, steps, strict=True)),
            "spin 0011 is half the original short line modulo integers")
    for sign in (-1, 1):
        lift = gram["combine"](steps, 2, sign)
        require(sorted(lift) == [-1, -1, 0, 1, 1],
                "the two rotated Gram roles have opposite pairs")
    cosines = tuple(1 - F(label, 1734) for label in (244, 724, 804))
    require(cosines == tuple(F(n, 867) for n in (745, 505, 465)),
            "original pair of clocks")
    require(all((2 * value).denominator > 1 for value in cosines),
            "each rational trace is nonintegral")
    discriminants = [867**2 - int(867 * value)**2 for value in cosines]
    require(all(isqrt(a*b)**2 != a*b for a, b in combinations(discriminants, 2)),
            "the three imaginary quadratic fields are distinct")
    old = [segment for charge in (1, -3)
           for segment in gram["arc_segments"](charge, F(1, 2), gram["GAUGE_RADIUS"])]
    require(gram["union_length"](old) == F(699, 12500), "published arc length")
    require(all(any(a < lo < hi < b for a, b in old) for lo, hi in ARCS),
            "each new arc is strictly inside a published arc")
    remaining = gram["union_length"](ARCS)
    require(remaining == sum(hi - lo for lo, hi in ARCS) == F(61, 2500),
            "three disjoint open arcs and exact total length")
    print(f"excluded Haar length = {1 - remaining} (97.56%); "
          f"increment = {F(699, 12500) - remaining} (3.152 percentage points)")


def check_projection(model, window):
    ball = window["ball"]
    beta = model["SM"]
    span = beta[0] - beta[2]
    j = model["J_PROJECTOR"]
    dot = model["dot"]
    require(j == (beta[1] - beta[2], -span, beta[0] - beta[1])
            and sum(j) == dot(j, beta) == 0
            and j[0] > 0 and j[2] > 0 and span == F(111, 10),
            "projection kills common shifts and running; spread divisor 111/10")
    require(tuple((name, q) for name, q, _, _ in model["FIELDS"]) ==
            (("Q", 1), ("U", -4), ("D", 2), ("L", -3), ("E", 6)),
            "original field charges")
    rows = [model["dirac_weights"](q, color, weak) for _, q, color, weak in model["FIELDS"]]
    require(tuple(map(sum, zip(*rows, strict=True))) == (F(8, 3),) * 3,
            "the five rows give a common zero-winding contribution")
    weights = [dot(j, row) for row in rows]
    require(weights == [-12, F(134, 15), F(88, 15), -F(88, 15), F(46, 15)],
            "signed field weights")
    positive = sum(c for c in weights if c > 0)
    require(sum(weights) == 0 and positive == F(268, 15), "balanced projected weights")
    require(model["MU0"] == 1000 and model["GAUGE_INPUT"] ==
            ("0.467453", "0.63811", "1.0583"), "original 1 TeV central input")
    j0 = dot(tuple(map(ball, j)), [4 * arb.pi() / ball(g)**2 for g in model["GAUGE_INPUT"]])
    require(j0 < ball("-40.581900"), "J0 < -40.581900")
    return positive, -weights[0], -weights[3], span


def check_heat(window, projection):
    ball = window["ball"]
    positive, cq, cl, span = projection
    split = F(15, 4)
    winding, momentum = window["lattice_shells"]()
    short, trace, short_tail, trace_tail = window["trace_bounds"](split, winding, momentum)
    require(short_tail < ball("1e-15") and trace_tail < ball("1e-15"),
            "winding and heat trace tails")
    require(short < ball("1.554608") and trace < ball("4.044284"), "short and trace ceilings")
    t = arb(6)
    theta_upper = sum(count * (-t * q).exp() for q, count in momentum.items())
    theta_upper += window["gaussian_cube_tail"](t)
    require(theta_upper < ball("1.000124"), "Theta_0(6) < 1.000124")
    print("J0 < -40.581900; S(15/4) < 1.554608; L(15/4) < 4.044284; "
          "Theta_0(6) < 1.000124")

    def phi(gap):
        z = ball(split * gap)
        return z.exp() * z.expint(1)

    # On the first segment dist(3x,Z)=3x. On the second it equals |3x-1|.
    for label, rq, rl, gq, gl, ceiling in (
        ("inner segment", CENTER_RADIUS, 3 * CENTER_RADIUS,
         F("0.00014"), F("0.00127"), "-0.1502181"),
        ("outer segments", F(1, 6), 3 * SATELLITE_RADIUS,
         F("0.02"), F("0.00000008"), "-0.2065500"),
    ):
        for tower, distance, gap in (("Q", rq, gq), ("L", rl, gl)):
            factor = 2 - (6 * ball(gap)).exp() * ball("1.000124")
            require(factor > 0 and ball(distance**2) * factor > ball(gap),
                    f"{label}: {tower} Gram gap")
        bound = ball("-40.581900") + (
            2 * ball(positive) * ball("1.554608")
            + ball("4.044284") * (ball(cq) * phi(gq) + ball(cl) * phi(gl))
        ) / (4 * arb.pi())
        require(bound < ball(ceiling), f"{label}: J ceiling")
        require(-F(ceiling) / span > F("0.0135"), f"{label}: strict spread floor")
        print(f"{label}: g_Q={gq}, g_L={gl}; J < {ceiling}; spread > 0.0135")


def check_prefix(path):
    # --rows emits the 257 published JSONL records followed by one summary.
    lines = path.read_bytes().splitlines(keepends=True)
    require(len(lines) == 258 and sha256(b"".join(lines[:-1])).hexdigest() == PREFIX_SHA256,
            "published 257-row enclosure digest")
    candidates = [[] for _ in ARCS]
    for ordinal, line in enumerate(lines[:-1], 1):
        row = loads(line)
        require(row["n"] == ordinal, "ordinal order of the certified heights")
        lo, hi = (F(value, 10**36) for value in row["actual"]["d"])
        for (left, right), hits in zip(ARCS, candidates, strict=True):
            if left < lo <= hi < right:
                hits.append(ordinal)
            else:
                require(hi < left or lo > right, f"arc endpoint unresolved at {ordinal}")
    require(candidates == [[], [12, 63, 64, 127, 128, 199], []],
            "the certified prefix candidates")
    print(f"ordinals in arcs centered at 1/6, 1/2, 5/6: {candidates}")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--prefix-rows", type=Path, help="output of the old 257-zero replay with --rows")
    args = parser.parse_args()
    ctx.threads, ctx.prec = 1, 192
    for name, expected in SOURCE_HASHES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == expected, name)
    gram, window, model, spectrum = [run_path(str(HERE / f"{source}.py"))
                                      for source in (GRAM, WINDOW, MODEL, SPECTRUM)]
    check_heat(window, check_projection(model, window))
    check_geometry(gram, spectrum)
    if args.prefix_rows:
        check_prefix(args.prefix_rows)


if __name__ == "__main__":
    main()
