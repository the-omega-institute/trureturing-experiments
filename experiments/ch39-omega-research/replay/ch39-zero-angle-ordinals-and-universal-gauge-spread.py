#!/usr/bin/env python3
"""Replay the low-angle ordinal census and fixed-scale five-tower bound."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
MASS = "ch39-fixed-scale-crossing-predicts-four-light-dirac-masses"
THETA = "ch39-cyclic-serre-explicit-first-zero-theta.py"
SERRE = "ch39-metric-serre-three-charge-self-dual-bundle.py"
WINDOW = "ch39-uniform-collision-gauge-window-on-interior.py"
INPUT = "ch39-trivial-flat-boundary-physical-gauge-intersection.py"
SOURCES = {
    THETA: "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    SERRE: "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
    WINDOW: "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    INPUT: "2a319e29e8f9eb836a949e5e07430d3a492f784b573cb3f40cb3f13fab418b95",
    f"{MASS}.md": "7a7694eaf8102367156ae71a6333667d2ff992c93427ba429a7a32387259a6d6",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    "ch39-actual-zero-wilson-energy-and-gauge-spread-in-dyadic-windows.md":
        "fe8e7a0f3151a8064baa0c457a89a037900b8dcb308c53bc417d972b663ae4c8",
    "ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md":
        "65429882ec6faa4517b71b59186138f0e46561d4f76486d0c86bb3139ed6ac46",
    "ch39-instantonic-collision-twist-spectrum.py":
        "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
    "ch39-equivariant-low-spectrum-spin-gauge-obstruction.py":
        "27337663c0f79c8432ba108128189807ec4353e1e97d672705e5029b6f574037",
}
PREFIX_END = 754
THETA_FLOORS = {237: "0.1549", 315: "0.0043", 483: "0.2262", 754: "0.0198"}


def ball(value):
    return arb(str(value))


def enclose(value, lower, upper):
    assert ball(lower) < value < ball(upper), (value, lower, upper)


def certify_gauge_bound(radius):
    source = run_path(str(HERE / INPUT))
    rows = tuple(source["dirac_weights"](charge, color, weak)
                 for _, charge, color, weak in source["FIELDS"])
    charges = tuple(charge for _, charge, _, _ in source["FIELDS"])
    assert charges == (1, -4, 2, -3, 6)
    assert all(entry >= 0 for row in rows for entry in row)
    assert tuple(map(sum, zip(*rows, strict=True))) == (Fraction(8, 3),) * 3
    odd = tuple(a + b for a, b in zip(rows[0], rows[3], strict=True))
    assert odd == (Fraction(8, 15), Fraction(8, 3), Fraction(4, 3))

    two_pi = 2 * arb.pi()
    beta = source["SM"]
    sm = tuple(map(ball, beta))
    initial = tuple(2 * two_pi / ball(g)**2 for g in source["GAUGE_INPUT"])
    d12, d23 = initial[0] - initial[1], initial[1] - initial[2]
    b12, b23 = sm[0] - sm[1], sm[1] - sm[2]
    odd_projection = ((beta[1] - beta[2]) * (odd[0] - odd[1])
                      - (beta[0] - beta[1]) * (odd[1] - odd[2]))
    assert odd_projection == -Fraction(268, 15)
    target = -two_pi * (b23 * d12 - b12 * d23) / ball("268/15")
    log_ratio = (two_pi * d23 - ball(odd[1] - odd[2]) * target) / b23
    mu0 = source["MU0"]
    mu_star = mu0 * log_ratio.exp()
    kk = 2 * 10**16
    a, b = (kk / mu_star)**2, Fraction(kk, mu0)**2
    enclose(target, "14.27147027368415741", "14.27147027368415742")
    enclose(mu_star, "669943233741440.89", "669943233741440.90")
    enclose(a, "891.21806465", "891.21806466")
    assert 5 < 891 < a < ball(b) and b == 4 * 10**26
    baseline = tuple(value - slope * log_ratio / two_pi
                     for value, slope in zip(initial, sm, strict=True))
    assert baseline[1] > baseline[2] > baseline[0] > 0
    spread = baseline[1] - baseline[0]
    assert (spread - ball(odd[1] - odd[0]) * target / two_pi).contains(0)
    enclose(spread, "4.84560008372453978785814656", "4.84560008372453978785814657")

    gram = run_path(str(HERE / "ch39-equivariant-low-spectrum-spin-gauge-obstruction.py"))
    spectrum = run_path(str(HERE / "ch39-instantonic-collision-twist-spectrum.py"))
    short = spectrum["SHORT"]
    sigma = (0, 0, Fraction(1, 2), Fraction(1, 2))
    half = tuple(Fraction(entry, 2) for entry in short)
    assert all((s - h).denominator == 1 for s, h in zip(sigma, half, strict=True))
    assert spectrum["norm_squared"](short) == 2
    half_steps = gram["to_steps"](half)
    for sign in (-1, 1):
        lift = gram["combine"](half_steps, 2, sign)
        assert sum(lift) == 0
        assert sum(entry**2 for entry in lift) == 1
        assert sum(spectrum["balanced"](entry)**2 for entry in lift) == 1

    window = run_path(str(HERE / WINDOW))
    _, momentum = window["lattice_shells"]()

    def theta_upper(time):
        return (sum(count * (-time * norm).exp() for norm, count in momentum.items())
                + window["gaussian_cube_tail"](time))

    half_gap = ball("0.12")
    gram_bound = (3 * half_gap).exp() * theta_upper(arb(3)) + 4 * half_gap
    assert gram_bound < ball("1.985") < 2
    assert 4 * theta_upper(arb(5)) < ball("4.1")
    displacement = max(map(abs, charges)) * arb(2).sqrt() * radius
    assert 0 < displacement < half_gap.sqrt()
    gap = (half_gap.sqrt() - displacement)**2
    enclose(gap, "0.11419322461732037256", "0.11419322461732037257")
    exposure = ball("4.1") * (-886 * gap).exp() / (2 * 891 * gap)
    error = ball("8/3") * exposure / two_pi
    assert 0 < exposure < ball("2.315e-46")
    assert 0 < error < ball("9.83e-47")
    assert baseline[1] - baseline[2] > error
    assert baseline[2] - baseline[0] > error and baseline[0] > error
    assert spread - error > ball("4.8456")
    print("Gram bound at 0.12 =", gram_bound.str(21))
    print("W_*, mu_* [GeV], a =", target.str(30), mu_star.str(30), a.str(23))
    print("gap =", gap.str(23))
    print("uniform exposure bound =", exposure.str(23))
    print("SM spread =", spread.str(55))
    print("uniform |spread - SM spread| bound =", error.str(23))


def fractional_part(value):
    winding = value.floor().unique_fmpz()
    assert winding is not None, value
    result = value - winding
    assert 0 < result < 1, result
    return result


def scan_ordinals(radius):
    theta244, theta724, theta804 = ((1 - arb(distance) / 1734).acos()
                                  for distance in (244, 724, 804))
    two_pi = 2 * arb.pi()
    first_clock = (theta724 - theta244) / two_pi
    second_clock = (theta804 - theta244) / two_pi
    difference = (theta724 - theta804) / two_pi
    assert second_clock > first_clock > 0
    slack = arb(2)**-30
    prior_upper = arb(0)
    hits = {}
    for ordinal in range(1, PREFIX_END + 1):
        zero = acb.zeta_zero(ordinal)
        gamma = zero.imag
        assert zero.real == ball("1/2") and gamma.is_finite(), ordinal
        lower, upper = gamma - slack, gamma + slack
        assert prior_upper < lower < upper < 3 * 10**12, ordinal
        assert lower.zeta_nzeros() == ordinal - 1, ordinal
        assert upper.zeta_nzeros() == ordinal, ordinal
        prior_upper = upper

        d = fractional_part(gamma * difference + ball("1/2")) - ball("1/2")
        magnitude = abs(d)
        if magnitude < radius:
            u = fractional_part(gamma * first_clock)
            y = fractional_part(gamma * second_clock)
            reduced = fractional_part(u - y + ball("1/2")) - ball("1/2")
            assert reduced.overlaps(d), ordinal
            hits[ordinal] = (gamma, u, d)
        else:
            assert magnitude > radius, (ordinal, d)
    assert tuple(hits) == tuple(THETA_FLOORS), tuple(hits)
    gamma, u, d = hits[237]
    enclose(gamma, "451.40330844538879546", "451.40330844538879547")
    enclose(u, "0.607102471895", "0.607102471897")
    enclose(d, "0.0000217733990165", "0.0000217733990167")
    print(f"certified ordinals 1–{PREFIX_END}, strict low-angle hits = {tuple(hits)}")
    return hits


def certify_stability(hits):
    theta = run_path(str(HERE / THETA))
    serre = run_path(str(HERE / SERRE))
    x, y, steps, numerator = theta["marked_geometry"](serre)
    assert numerator == (4, 3, 2, 1)
    adjacent_pairs = tuple(tuple(a + b for a, b in zip(v, w, strict=True))
                           for v, w in zip(steps, steps[1:] + steps[:1], strict=True))
    first_pair = adjacent_pairs[0]
    assert first_pair == (1, 1, 0, 0)
    assert all(gcd(*(a - b for a, b in zip(v, w, strict=True))) == 1
               for v, w in combinations(adjacent_pairs, 2))
    tail = theta["theta_tail"](1)
    assert 0 < tail < ball("3.09e-43")
    for ordinal, (gamma, u, d) in hits.items():
        point = tuple(u * coordinate for coordinate in first_pair)
        magnitudes = []
        for j in range(5):
            translated = tuple(value - arb(j * entry) / 5
                               for value, entry in zip(point, numerator, strict=True))
            value = theta["normalized_theta"](x, y, translated, 1, (1, 1), (1, 0), tail)
            magnitude = abs(value)
            assert magnitude > ball(THETA_FLOORS[ordinal]), (ordinal, j, magnitude)
            magnitudes.append(magnitude.str(16))
        print(f"n={ordinal}, gamma={gamma.str(21)}, u={u.str(20)}, d={d.str(18)}")
        print(f"  theta moduli j=0..4 (each > {THETA_FLOORS[ordinal]}): " + ", ".join(magnitudes))


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    ctx.threads, ctx.prec = 1, 192
    for name, expected in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    radius = ball("1/1000")
    certify_gauge_bound(radius)
    certify_stability(scan_ordinals(radius))


if __name__ == "__main__":
    main()
