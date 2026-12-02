#!/usr/bin/env python3
"""Replay the common five-tower spin screen using the published zero enclosures."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from json import loads
from pathlib import Path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
WINDOW = "ch39-uniform-collision-gauge-window-on-interior.py"
GRAM = "ch39-equivariant-low-spectrum-spin-gauge-obstruction.py"
SPECTRUM = "ch39-instantonic-collision-twist-spectrum.py"
SOURCES = {
    WINDOW: "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    GRAM: "27337663c0f79c8432ba108128189807ec4353e1e97d672705e5029b6f574037",
    SPECTRUM: "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
    "ch39-asymmetric-three-arc-gauge-exclusion.md":
        "7a6cce17464d2abfe234c485dcc000c02e1b62c4ba4c3a4e028d43e971ba2505",
    "ch39-periodic-spin-wilson-two-fifths-competitor.md":
        "76ff4520bc98b96d7d23092b3e90bd38b9d100a9fc1b8a24630cea75c8206e56",
    "ch39-actual-five-tower-matches-are-not-vacua.md":
        "d0579ee134c5a6fa53bcc7af76cdab4938267af6d1e76f848d5a7a3b1b147f1c",
    "ch39-arbitrary-matching-crossings-lose-to-zero-wilson-angle.md":
        "c7c2cdc0fc834d05dcd9feead07a889cdd4682e53f27f73a4e6d873940e042ff",
    "ch39-adjacent-serre-real-phase-separation.md":
        "fbddeb3e1028f922f18663ad0cd5fb3b03402afdff63e1073e6ad895aa0c482f",
    "ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md":
        "00b29d31b7596e9427c1d4fd21dbe6e297ae45d90a11f5140b0252a104c2dda8",
    "ch39-adjacent-pair-gauge-class-wilson-rigidity.md":
        "429c3e2a1ef97fad63d5c7ba5db10cf0479b552ced21642fcf52386591494b29",
}
PREFIX_SHA256 = "8cbfba3003abb65be8acc1796737f40649b1811fc2358e2008507b84166f2739"
PREFIX_LENGTH = 257
TICKS = 10**36
LIGHT = F(1, 3560)
PERIODIC_RADIUS = F("0.016776")
HALF_TURN_RADIUS = F(3, 250)
SATELLITE_RADIUS = F(1, 10000)
SPREAD_FACTOR = F(111, 10)
VACUUM_THRESHOLD = F("0.00235103854")
SCREEN_THRESHOLD = F("0.02589413836")
ARCS = (
    ("0000", F(0), PERIODIC_RADIUS, [34, 35, 36, 93, 94, 95, 161, 162, 163, 236, 237]),
    ("0011", F(1, 6), SATELLITE_RADIUS, []),
    ("0000", F(1, 3), SATELLITE_RADIUS, []),
    ("0011", F(1, 2), HALF_TURN_RADIUS, [12, 63, 64, 127, 128, 199]),
    ("0000", F(2, 3), SATELLITE_RADIUS, []),
    ("0011", F(5, 6), SATELLITE_RADIUS, []),
)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def ball(value):
    exact = F(value)
    return arb(exact.numerator) / exact.denominator


def load_source(name):
    source = HERE / name
    ns = {"__file__": str(source), "__name__": source.stem}
    exec(compile(source.read_bytes(), str(source), "exec", optimize=0), ns)
    return ns


def circle_distance(x, y):
    return abs((x - y + F(1, 2)) % 1 - F(1, 2))


def certify_projection():
    window, gram, spectrum = [load_source(name) for name in (WINDOW, GRAM, SPECTRUM)]
    gram["verify_spin_masks"](spectrum)
    beta = window["SM_BETA"]
    require(beta[0] - beta[2] == SPREAD_FACTOR and beta[0] > beta[1] > beta[2],
            "convex combination for the spread bound")
    positive, j0 = window["verify_sources_and_weights"]()
    require(positive == F(268, 15), "positive and negative tower weights")
    winding, momentum = window["lattice_shells"]()
    theta6 = sum(count * (-arb(6) * q).exp() for q, count in momentum.items())
    theta6 += window["gaussian_cube_tail"](arb(6))
    theta_bound = ball("1.000124")
    require(theta6 < theta_bound, "Theta_0(6)")

    def gram_factor(gap):
        return 2 - (6 * ball(gap)).exp() * theta_bound

    def projection_bound(split, gap_q, gap_l):
        short, trace, _, _ = window["trace_bounds"](split, winding, momentum)

        def phi(gap):
            arg = ball(split * gap)
            return arg.exp() * arg.expint(1)

        return j0 + (2 * ball(positive) * short
                     + trace * (12 * phi(gap_q) + ball(F(88, 15)) * phi(gap_l))) / (4 * arb.pi())

    base_split = F(15, 4)
    fixed_split_threshold = -projection_bound(base_split, LIGHT, LIGHT) / ball(SPREAD_FACTOR)
    require(ball("0.00134346228667") < fixed_split_threshold < ball("0.00134346228668"),
            "unrounded ceiling at the original split")
    require(F("0.0013") * SPREAD_FACTOR < F("0.01491"), "published strict ceiling suffices")
    require(ball(F("0.01491") / SPREAD_FACTOR) < fixed_split_threshold,
            "published rounded ceiling")
    split = F(77317, 20000)
    improved = -projection_bound(split, LIGHT, LIGHT) / ball(SPREAD_FACTOR)
    require(ball(VACUUM_THRESHOLD) < improved < ball("0.00235103855"),
            "improved split gives a strictly larger shared threshold")
    require(ball(LIGHT) < gram_factor(LIGHT) * ball(PERIODIC_RADIUS**2), "light-tower radius")
    require(ball(4 * F(1, 3000)) < gram_factor(F(1, 3000)) * ball(F(1, 8)),
            "one-step Gram obstruction for the other fourteen spin masks")
    require(-projection_bound(base_split, F(1, 3000), F(1, 3000))
            > ball(SPREAD_FACTOR * F("0.08937")), "spread floor for fourteen spin masks")

    require(PERIODIC_RADIUS >= HALF_TURN_RADIUS, "the two inner covers share their lower bounds")
    inner_q, inner_l = F("0.00014385"), F("0.0012858")
    outer_q, outer_l = F("0.02"), F("8.99e-8")
    for radius, gap in ((HALF_TURN_RADIUS, inner_q), (3 * HALF_TURN_RADIUS, inner_l),
                        (F(1, 6), outer_q), (3 * SATELLITE_RADIUS, outer_l)):
        require(ball(radius**2) * gram_factor(gap) > ball(gap), f"two-step Gram at radius {radius}")
    inner = -projection_bound(F(193, 50), inner_q, inner_l) / ball(SPREAD_FACTOR)
    outer = -projection_bound(base_split, outer_q, outer_l) / ball(SPREAD_FACTOR)
    require(ball(SCREEN_THRESHOLD) < inner < ball("0.02589413837") and outer > ball("0.03845"),
            "six-arc complement, including endpoints")

    energy_l = F("8e-8")
    require(-projection_bound(base_split, outer_q, energy_l) > ball(SPREAD_FACTOR * VACUUM_THRESHOLD),
            "original periodic satellite proof still applies at the improved threshold")
    require(ball(energy_l) < ball((3 * SATELLITE_RADIUS)**2) * gram_factor(energy_l),
            "periodic satellite radius")
    for gap, radius, energy_gap in (
        (LIGHT, PERIODIC_RADIUS, "0.00164"), (energy_l, 3 * SATELLITE_RADIUS, "5.1e-7")
    ):
        require((ball(gap).sqrt() + arb(2).sqrt() * ball(radius))**2 < ball(energy_gap),
                "same periodic spectral hypotheses as the energy replays")

    print("Equal-gap threshold at split 15/4 in (0.00134346228667, 0.00134346228668)")
    print("Equal-gap threshold at split 77317/20000 in (0.00235103854, 0.00235103855)")
    print("Six-arc screen: Delta > 0.02589413836 on the excluded spin sectors")


def certify_arcs_and_boxes():
    for (_, first, r_first, _), (_, second, r_second, _) in combinations(ARCS, 2):
        require(circle_distance(first, second) > r_first + r_second, "strictly disjoint closed arcs")
    lengths = {spin: sum(2 * radius for mask, _, radius, _ in ARCS if mask == spin)
               for spin in ("0000", "0011")}
    require(lengths == {"0000": F(1061, 31250), "0011": F(61, 2500)}, "exact arc lengths")
    excluded = 1 - sum(lengths.values())
    require(excluded == F(58853, 62500), "exact Haar exclusion")
    for _, center, radius, _ in ARCS:
        require(circle_distance(F(2, 5), center) > radius + F(1, 1000),
                "the periodic competitor arc excludes all spins")
    for source_gap in (F("0.0123"), F("0.00777")):
        require(source_gap - F("0.001") >= F("0.00677"), "shared energy margin")
    print(f"Certified exclusion density = {excluded} = 94.1648%; common energy gap > 0.00677")


def enclosure(values):
    low, high = (F(value, TICKS) for value in values)
    require(0 <= low <= high <= 1, "ordered cyclic enclosure")
    return (low + high) / 2, (high - low) / 2


def certify_prefix(path):
    lines = path.read_bytes().splitlines(keepends=True)
    require(len(lines) in (PREFIX_LENGTH, PREFIX_LENGTH + 1), "published JSONL row count")
    rows = lines[:PREFIX_LENGTH]
    require(sha256(b"".join(rows)).hexdigest() == PREFIX_SHA256, "published enclosure digest")
    candidates = [[] for _ in ARCS]
    for ordinal, line in enumerate(rows, 1):
        row = loads(line)
        require(row["n"] == ordinal, "actual zero ordinal")
        first, first_error = enclosure(row["actual"]["x"])
        require(all(circle_distance(first, singular) > first_error for singular in (F(0), F(1, 2))),
                f"stability boundary unresolved at {ordinal}")
        phase, phase_error = enclosure(row["actual"]["d"])
        for (_, center, radius, _), hits in zip(ARCS, candidates, strict=True):
            distance = circle_distance(phase, center)
            if distance + phase_error < radius:
                hits.append(ordinal)
            else:
                require(distance - phase_error > radius, f"arc boundary unresolved at {ordinal}")
    for (spin, center, _, expected), hits in zip(ARCS, candidates, strict=True):
        require(hits == expected, f"unexpected candidates for {spin} at {center}")
        print(f"{spin} at {center}: {len(hits)} candidates {hits}")
    excluded = PREFIX_LENGTH - sum(map(len, candidates))
    require(excluded == 240, "exact prefix exclusion count")
    print(f"Stable prefix of {PREFIX_LENGTH}: {excluded} excluded, {PREFIX_LENGTH - excluded} arc candidates")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--prefix-rows", type=Path, required=True, help="published 257-zero JSONL replay")
    args = parser.parse_args()
    ctx.threads, ctx.prec = 1, 192
    for name, expected in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == expected, f"source digest: {name}")
    certify_projection()
    certify_arcs_and_boxes()
    certify_prefix(args.prefix_rows)


if __name__ == "__main__":
    main()
