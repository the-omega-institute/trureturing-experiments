#!/usr/bin/env python3
"""Verify the finite inequalities in the self-dual sharp-threshold obstruction."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension"
BOUNDARY = "ch39-relative-dirac-boundary-scheme"
SOURCES = {
    EXTENSION + ".md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    EXTENSION + ".py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    BOUNDARY + ".md": "ec59ddfbf239ba9b8dd63636bb5b1828e6db63cea73ebaf3042648da9229818f",
    BOUNDARY + ".py": "c75ea1a9a4c38ff72b75e57f8bae4f8a8f0fb5c847c898ec5128f2ea4a8bd708",
    "ch39-rank-five-self-dual-stable-replacement.md":
        "a9bfd154e8a5346f713762de5dcd197fe72770ec22a1259a6e29f533470679f1",
}
PROJECTION = (5, -9, 4)
COLOR_DIMENSIONS = (3, 3, 3, 1, 1)
WEAK_DIMENSIONS = (2, 1, 1, 2, 1)
PAIRS = ((0, 1), (0, 2), (3, 4))
MIN_ENERGY = 10**13
MAX_ENERGY = 10**17
MAX_HIGGS_MASS = 130
MAX_RADIUS = Fraction(37, 10)
MIN_FLAT_LINES = 4
CERTIFIED_RANK = 8_000_000


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def verify_sources():
    for name, digest in SOURCES.items():
        if sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Source differs from recorded bytes: {name}")
    return (run_path(str(HERE / (EXTENSION + ".py"))),
            run_path(str(HERE / (BOUNDARY + ".py"))))


def check_gauge_coefficients(fields, beta):
    dirac = []
    for (_, charge, _), color, weak in zip(
        fields[:5], COLOR_DIMENSIONS, WEAK_DIMENSIONS, strict=True
    ):
        index = (
            Fraction(charge**2 * color * weak, 60),
            Fraction(color, 2) if weak == 2 else 0,
            Fraction(weak, 2) if color == 3 else 0,
        )
        dirac.append(tuple(Fraction(4, 3) * entry for entry in index))

    assert tuple(field[0] for field in fields[:5]) == ("Q", "U", "D", "L", "E")
    for (anchor, partner), expected_charge in zip(PAIRS, (-3, 3, 3), strict=True):
        assert fields[anchor][2] == -fields[partner][2]
        assert fields[anchor][1] + fields[partner][1] == expected_charge
    assert all(field[1] == 0 for field in fields[5:])
    weights = tuple(dot(PROJECTION, row) for row in dirac)
    assert weights == (-12, 8, 4, -4, 4)
    assert dot(PROJECTION, (1, 1, 1)) == 0
    assert dot(PROJECTION, beta) == 21
    assert dot(PROJECTION, (Fraction(1, 10), Fraction(1, 6), 0)) == -1
    anchor_weights = Counter()
    for anchor, partner in PAIRS:
        anchor_weights[anchor] += weights[partner]
    assert all(weight == 6 * dirac[anchor][1] for anchor, weight in anchor_weights.items())
    assert sum(anchor_weights.values()) == 16
    assert sum(row[1] for row in dirac) == Fraction(8, 3)
    return tuple(row[1] for row in dirac)


def check_lattice(reference_energy):
    radius = ball(MAX_RADIUS)
    covering_squared = max(Fraction(k * (5 - k), 5) for k in range(6))
    assert covering_squared == Fraction(6, 5)
    covering = ball(covering_squared).sqrt()
    assert 3 < MAX_RADIUS < 4
    shells = Counter()
    # If a coordinate lies outside this box, its absolute value alone exceeds R.
    for point in product(range(-3, 4), repeat=4):
        squared_norm = sum(coordinate**2 for coordinate in point) + sum(point)**2
        if squared_norm <= 14:
            shells[squared_norm] += 1
    assert shells == {0: 1, 2: 20, 4: 30, 6: 60, 8: 60, 10: 120, 12: 40, 14: 180}

    assert ball(Fraction(reference_energy, MIN_ENERGY)) < covering / radius
    assert arb(6).sqrt() + covering < radius < arb(8).sqrt() + covering
    flat_lower = sum(
        shells[squared] * (radius / (arb(squared).sqrt() + covering)).log()
        for squared in (0, 2, 4, 6)
    )

    max_shift = radius * MAX_HIGGS_MASS / MIN_ENERGY
    assert 2 * max_shift < arb(2).sqrt()
    assert arb(12).sqrt() - max_shift < radius < arb(14).sqrt() - max_shift
    assert arb(16).sqrt() - max_shift > radius
    higgs_upper = sum(
        shells[squared] * (radius / (arb(squared).sqrt() - max_shift)).log()
        for squared in (2, 4, 6, 8, 10, 12)
    )
    return flat_lower, higgs_upper


def check_bounds(boundary, weak_weights, flat_lower, higgs_upper):
    pi = arb.pi()
    corners = tuple(
        tuple(g + sign * width for g, width, sign in zip(
            boundary["G"], boundary["WIDTHS"], signs, strict=True
        ))
        for signs in product((-1, 1), repeat=3)
    )
    beta_weak = ball(boundary["BETA"][1])
    reference_energy = boundary["Q0"]
    t_min = ball(Fraction(MIN_ENERGY, reference_energy)).log()
    t_max = ball(Fraction(MAX_ENERGY, reference_energy)).log()
    flat_weak_lower = MIN_FLAT_LINES * 2 * ball(sum(weak_weights)) * flat_lower
    assert ball("16.90170") < flat_lower < ball("16.90172")
    assert ball("360.56") < flat_weak_lower < ball("360.58")
    assert ball("100.03467") < higgs_upper < ball("100.03468")

    max_weak_boundary = 8 * pi**2 / ball(min(corner[1] for corner in corners))**2
    weak_budget_max = max_weak_boundary - beta_weak * t_max
    assert ball("296.00880") < weak_budget_max < ball("296.00881") < flat_weak_lower
    chord_slope = ball(1 + Fraction(MAX_HIGGS_MASS, reference_energy)).log()
    weak_chord = 6 * chord_slope * (max_weak_boundary / t_min - beta_weak)
    assert ball("8.49815") < weak_chord < ball("8.49816")

    radius = ball(MAX_RADIUS)
    count_per_rank = 2 * arb(1).exp() * (1 + pi.sqrt() * radius)**4
    assert ball("17740.67919") < count_per_rank < ball("17740.67921")
    shift_per_rank = 16 * ball(Fraction(MAX_HIGGS_MASS, MIN_ENERGY)) * count_per_rank
    assert ball("0.00000369006") < shift_per_rank < ball("0.00000369007")

    # The running term grows in t; each boundary coordinate is monotone.
    crossing_requirements = tuple(
        21 * t_min - 8 * pi**2 * ball(dot(
            PROJECTION, tuple(1 / coupling**2 for coupling in corner)
        ))
        for corner in corners
    )
    # The maximizing corner for p . A^0 is (-, +, -), index 2 in product order.
    required = crossing_requirements[2]
    assert all(required < other for index, other in enumerate(crossing_requirements)
               if index != 2)
    assert ball("138.06839") < required < ball("138.06840")
    total_rank_nine = higgs_upper + weak_chord + 9 * shift_per_rank
    total_rank_limit = higgs_upper + weak_chord + CERTIFIED_RANK * shift_per_rank
    assert total_rank_nine < ball("108.533") < required
    assert total_rank_limit < ball("138.054") < required
    assert (weak_budget_max - flat_weak_lower) / (2 * pi) < ball("-10.27")
    assert (required - total_rank_nine) / (18 * pi) > ball("0.522")

    print("Flat exposure per scalar translate in (16.90170, 16.90172).")
    print("Four flat families cost > 360.56 against weak budget < 296.00881.")
    print("Higgs KK exposure < 100.03468; Dirac weak chord term < 8.49816.")
    print("Active count per species < 17740.67921 * rank.")
    print("Remaining Dirac shift term < 0.00000369007 * rank.")
    print("Required projection > 138.06839 throughout the high window.")
    print("Projection < 108.533 at rank 9 and < 138.054 up to rank 8000000.")
    print("At rank 9, A_2 < -10.27 for R >= 3.7, or spread > 0.522 if A_2 >= 0.")


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads, ctx.prec = 1, 192
    extension, boundary = verify_sources()
    assert extension["MU0"] == boundary["Q0"] == 1000
    weak_weights = check_gauge_coefficients(extension["FIELDS"], boundary["BETA"])
    flat_lower, higgs_upper = check_lattice(boundary["Q0"])
    check_bounds(boundary, weak_weights, flat_lower, higgs_upper)


if __name__ == "__main__":
    main()
