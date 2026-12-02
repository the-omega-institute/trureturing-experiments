#!/usr/bin/env python3
"""Certify a fixed finite circle cover by actual zero competitors."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import gcd
from pathlib import Path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
THETA = "ch39-cyclic-serre-explicit-first-zero-theta.py"
SERRE = "ch39-metric-serre-three-charge-self-dual-bundle.py"
SOURCES = {
    THETA: "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    SERRE: "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    "ch39-arbitrary-matching-crossings-lose-to-zero-wilson-angle.md":
        "c7c2cdc0fc834d05dcd9feead07a889cdd4682e53f27f73a4e6d873940e042ff",
    "ch39-small-wilson-angle-excludes-all-common-matching-windows.md":
        "7b001ea9acfdfc5a315cf0400b5eaa997287f0f4a2ea8593ef70d2607669ca62",
    "ch39-zero-angle-ordinals-and-universal-gauge-spread.md":
        "ad93aeb62bcbbeb76276f076c7b797e7060bffac25f728196a2ccbfbaacf2928",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
}
ORDINALS = (
    4603, 316, 1240, 4604, 4008, 2852, 1241, 3191, 756, 2853,
    571, 2076, 2626, 572, 2077, 1042, 34, 2962, 3194, 4365,
    397, 3774, 848, 4723, 398, 4126, 2405, 3539, 3540, 1863,
    4127, 661, 850, 1650, 3307, 2185, 4484, 1140, 3890, 5088,
    2739, 1441, 1652, 3309, 94, 3892, 4244, 3893, 483, 1969,
    1443, 484, 1754, 3079, 4846, 3080, 1239, 753, 946, 2293,
)
NEAR_MATCH_ENERGY = Fraction("0.0123")
COMPETITOR_MARGIN = Fraction("0.001")
LOW_ANGLE = Fraction(1, 40)
QUADRATIC_BOUND = Fraction("7.63")
GRID = 10**12


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def ball(value):
    rational = Fraction(value)
    return arb(rational.numerator) / rational.denominator


def load_pinned_source(name):
    path = HERE / name
    content = path.read_bytes()
    require(sha256(content).hexdigest() == SOURCES[name], f"Source changed: {name}")
    namespace = {"__name__": "pinned_replay", "__file__": str(path)}
    # The public theta implementation checks its period matrix and centered lifts with asserts.
    exec(compile(content, str(path), "exec", optimize=0), namespace)
    return namespace


def certify_winding_bound():
    cutoff = 12
    shells, squared_weights = Counter(), Counter()
    for values in product(range(cutoff + 1), repeat=5):
        if min(values) != 0 or max(values) == 0:
            continue
        shells[max(values)] += 1
        q_numerator = 5 * sum(v * v for v in values) - sum(values)**2
        k = values[2] - values[3]
        squared_weights[q_numerator] += k * k

    require(shells == {j: 20 * j**3 + 10 * j for j in range(1, cutoff + 1)},
            "The winding counts do not match the diameter shell formula")
    finite = sum(count * ball(Fraction(5, q_numerator)**4)
                 for q_numerator, count in sorted(squared_weights.items()))
    tail = Fraction(160, cutoff**2) + Fraction(40, cutoff**4)
    charges_and_multiplicities = ((1, 6), (-4, 3), (2, 3), (-3, 2), (6, 1))
    charge_weight = sum(m * q**2 for q, m in charges_and_multiplicities)
    require(charge_weight == 120, "Incorrect five-tower charge-square weight")
    factor = 6 * charge_weight / (arb(5).sqrt() * arb.pi()**6)
    finite_coefficient = factor * finite
    upper = factor * (finite + ball(tail))
    require(ball("7.2538978043") < finite_coefficient < ball("7.2538978045"),
            f"Unexpected finite winding coefficient: {finite_coefficient}")
    require(upper < ball(QUADRATIC_BOUND), f"Quadratic bound fails: {upper}")
    print(f"finite winding coefficient = {finite_coefficient.str(22)}")
    print(f"coefficient with tail < {QUADRATIC_BOUND} (upper estimate {upper.str(22)})")


def fractional_part(value):
    winding = value.floor().unique_fmpz()
    require(winding is not None, f"Integer reduction is ambiguous: {value}")
    reduced = value - winding
    require(0 < reduced < 1, f"Reduced ball touches an integer: {value}")
    return reduced


def certify_arcs(theta, serre):
    x, y, steps, shift = theta["marked_geometry"](serre)
    pairs = tuple(tuple(a + b for a, b in zip(v, w, strict=True))
                  for v, w in zip(steps, steps[1:] + steps[:1], strict=True))
    require(pairs[0] == (1, 1, 0, 0) and shift == (4, 3, 2, 1),
            "Unexpected first adjacent pair or theta translation")
    require(all(gcd(*(a - b for a, b in zip(v, w, strict=True))) == 1
                for v, w in combinations(pairs, 2)), "Orbit differences must be primitive")
    tail = theta["theta_tail"](1)
    require(0 < tail < ball("3.09e-43"), f"Invalid theta tail: {tail}")

    angle244, angle724, angle804 = ((1 - arb(distance) / 1734).acos()
                                   for distance in (244, 724, 804))
    first_clock = (angle724 - angle244) / (2 * arb.pi())
    difference_clock = (angle724 - angle804) / (2 * arb.pi())
    half = ball(Fraction(1, 2))
    slack = ball(Fraction(1, 2**30))
    arcs = []
    for n in ORDINALS:
        zero = acb.zeta_zero(n)
        gamma = zero.imag
        require(zero.real == half and gamma.is_finite(), f"Invalid critical-line zero {n}")
        lower, upper = gamma - slack, gamma + slack
        require(0 < lower < gamma < upper < 3 * 10**12, f"Invalid guards for {n}")
        require(lower.zeta_nzeros() == n - 1 and upper.zeta_nzeros() == n,
                f"Could not verify ordinal {n} by both zero counts")
        u = fractional_part(gamma * first_clock)
        d = fractional_part(gamma * difference_clock + half) - half
        require(abs(d) < ball(LOW_ANGLE), f"Low-angle condition fails for {n}: {d}")

        point = tuple(u * coordinate for coordinate in pairs[0])
        magnitudes = []
        for j in range(5):
            translated = tuple(value - arb(j * entry) / 5
                               for value, entry in zip(point, shift, strict=True))
            value = theta["normalized_theta"](x, y, translated, 1, (1, 1), (1, 0), tail)
            magnitude = abs(value)
            require(magnitude > 0, f"Theta nonvanishing not proved for {n}, translate {j}")
            magnitudes.append(magnitude)

        radius = ball(NEAR_MATCH_ENERGY - COMPETITOR_MARGIN) - ball(QUADRATIC_BOUND) * d**2
        require(0 < radius < half, f"Invalid arc radius for {n}: {radius}")
        left, right = u - radius, u + radius
        # Take the grid point strictly inside each outward endpoint enclosure.
        left_grid = int((left.upper() * GRID).floor().unique_fmpz()) + 1
        right_grid = int((right.lower() * GRID).ceil().unique_fmpz()) - 1
        require(left < ball(Fraction(left_grid, GRID)) < ball(Fraction(right_grid, GRID)) < right,
                f"Inner grid interval not certified for {n}")
        arcs.append((left_grid, right_grid, n))
        theta_floor = min(value.lower() for value in magnitudes)
        print(f"{n:4d} gamma={gamma.str(19)} u={u.str(19)} d={d.str(19)} "
              f"min|theta|>={theta_floor.str(10)} grid=({left_grid},{right_grid})")
    return arcs


def certify_cover(arcs):
    lifts = sorted((left + shift, right + shift, n)
                   for left, right, n in arcs for shift in (-GRID, 0, GRID)
                   if right + shift > 0 and left + shift < GRID)
    frontier = 0
    chain = []
    smallest_slack = GRID
    for left, right, n in lifts:
        if right <= frontier:
            continue
        require(left < frontier, f"Open intervals leave a gap at {frontier}/{GRID}")
        smallest_slack = min(smallest_slack, frontier - left)
        frontier = right
        chain.append(n)
        if frontier > GRID:
            break
    require(frontier > GRID, "Circle seam at one turn not covered")
    smallest_slack = min(smallest_slack, frontier - GRID)
    print(f"circle covered by {len(chain)} interval lifts; "
          f"minimum overlap or seam slack = {smallest_slack}/{GRID}")
    print("cover chain:", ", ".join(map(str, chain)))


def main():
    ctx.threads, ctx.prec = 1, 256
    for name, digest in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, f"Source changed: {name}")
    require(len(ORDINALS) == len(set(ORDINALS)) == 60 and min(ORDINALS) >= 1
            and max(ORDINALS) == 5088, "Unexpected fixed competitor table")
    theta, serre = load_pinned_source(THETA), load_pinned_source(SERRE)
    certify_winding_bound()
    certify_cover(certify_arcs(theta, serre))
    print("60 stable actual ordinals <= 5088; spread > 1.08486024; energy margin > 0.001")


if __name__ == "__main__":
    main()
