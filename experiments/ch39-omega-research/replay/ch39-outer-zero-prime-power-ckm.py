#!/usr/bin/env python3
"""Certify the two geometric Dirichlet columns at zeta zero 2852211511."""
import json
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ORDINAL = 2852211511
HERE = Path(__file__).resolve().parent
INPUTS = {
    "ch39-natural-coherent-prime-powers-five-zeros.py":
        "3f7630b42ecb9500c78fcabd433e7c33536563c3a315effb041f1615d3d0c805",
    "ch39-natural-coherent-two-prime-five-zeros.py":
        "7c4ae58a80ea48fe793a88141cab61993d6f6d5102fce2e79036f0674c81022d",
    "ch39-six-actual-gauge-flavor-closure.json":
        "6cd72f20609ae46d88f0e8d23a45348799585b1fcac3a2524bf893ccefffd9f9",
    "ch39-two-fixed-mass-actual-zeros.py":
        "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
}
OUTCOMES = ("endpoint_excluded", "phase_excluded", "angular_excluded", "compatible", "unresolved")


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def checked(filename):
    path = HERE / filename
    require(sha256(path.read_bytes()).hexdigest() == INPUTS[filename], filename)
    return run_path(str(path)) if path.suffix == ".py" else json.loads(path.read_bytes())


def zero_box(certificate, hardy):
    certificate, = (row["zero"] for row in certificate["outer_rows"]
                    if row["ordinal"] == ORDINAL)
    outer = tuple(arb(n) / certificate["outer_denominator"] for n in certificate["outer"])
    inner = tuple(arb(n) * arb(2)**e for n, e in certificate["inner"])
    require(all(x.is_exact() for x in (*outer, *inner)), "exact dyadic endpoints")
    require(outer[0] < inner[0] < inner[1] < outer[1], "strict interval nesting")
    require(tuple(x.zeta_nzeros() for x in outer) == (ORDINAL-1, ORDINAL),
            "full-strip cumulative counts")
    for interval in (outer, inner):
        require(tuple(map(hardy, interval)) == (-1, 1), "directed Hardy signs")
    return inner[0].union(inner[1]), certificate


def maximum_range(values):
    """Enclose the maximum of quantities in the supplied balls."""
    return max(x.lower() for x in values).union(max(x.upper() for x in values))


def distance(model, target_hulls):
    """Maximum directed component gap to fixed Arb hulls, clipped at zero."""
    return maximum_range([arb(0)] + [
        value
        for x, (lo, hi) in zip(model, target_hulls, strict=True)
        for value in (lo-x, x-hi)
    ])


def split(row):
    _, _, p, q, a, b, _ = row
    if p == q:
        return "same_prime_distinct_steps"
    return "unit_steps" if a == b == 1 else "different_primes_nonunit_step"


def entry(row, order):
    u, v, p, q, a, b, _ = row
    return {"U_V": [u, v], "p_q": [p, q], "a_b": [a, b], "permutation": order}


def angular_margin(row, order, model, height, axes, powers):
    """Certify the sharp delta-only relaxation by monotonicity in both free angles."""
    up, _, top = model
    _, t23, t13, _ = axes
    a = (1-up/t13.cos()**2).sqrt()*t23.sin()
    b = up.sqrt()*t13.tan()*t23.cos()
    require(a > 0 and b > 0 and a*a-b*b+top > 0 and b*b-a*a+top < 0,
            "cos(delta) increases in a and decreases in b over the closed rectangle")
    real = powers["real"]
    angle_box = powers["ANGLE_BOX"]
    t23_min = real(angle_box[1][0])
    t13_max = real(angle_box[2][1])
    t12, cos_min = powers["recover"](t23_min, t13_max, model)
    require(real(angle_box[0][0]) < t12 < real(angle_box[0][1]),
            "other three angles are in the closed box at the sharp corner")
    delta_min = real(angle_box[3][0])
    require(-1 < cos_min < 1 and cos_min > delta_min.cos(),
            "sharp corner still requires a smaller CKM delta")
    delta = cos_min.acos()
    bounds = powers["bounds"]
    alpha, beta = (powers["complex_source"](base, height) for base in row[:2])
    endpoint, middle = arb(1)/(row[0]*row[1]), abs(alpha+beta)**2
    norm = 1+endpoint+middle
    direct = (endpoint/norm, middle/norm, 1/norm)
    require(all(x.overlaps(direct[j]) for x, j in zip(model, order, strict=True)),
            "independent complex phase check for final candidate")
    return {
        "phase_arguments_rad": [bounds(alpha.arg()), bounds(beta.arg())],
        "corner_angles_rad": list(map(bounds, (t12, t23_min, t13_max, delta))),
        "min_cos_delta": bounds(cos_min),
        "cos_delta_gap": bounds(cos_min-delta_min.cos()),
        "minimum_delta_shortfall_rad": bounds(delta_min-delta),
    }


def scan(height, pairs, flavor, powers):
    axes = tuple(map(powers["closed"], powers["ANGLE_BOX"]))
    target = flavor["light_squared"](axes)
    require(all(x > arb(1)/powers["LIMIT"] for x in target), "complete product bound")
    hulls = tuple((x.lower(), x.upper()) for x in target)
    orders = powers["ORDERS"]
    endpoint_targets = {
        order: target[order.index(0)]/target[order.index(2)] for order in orders
    }
    bounds = powers["bounds"]
    groups = defaultdict(Counter)
    distances = defaultdict(list)
    endpoint_margins = defaultdict(list)
    phase_margins = defaultdict(list)
    candidates = []
    for row in pairs:
        u, v = row[:2]
        category = split(row)
        groups[category]["pairs"] += 1
        endpoint = arb(1)/(u*v)
        light = powers["model_squared"](u, v, height)
        for order in orders:
            model = tuple(light[j] for j in order)
            gap = distance(model, hulls)
            gaps = bounds(gap)
            endpoint_gap = powers["gap"](endpoint, endpoint_targets[order])
            if endpoint_gap > 0:
                outcome = "endpoint_excluded"
                endpoint_margins[category].append((bounds(endpoint_gap)[0], row, order))
            elif gaps[0] > 0:
                outcome = "phase_excluded"
                phase_margins[category].append((gaps[0], row, order))
            else:
                result, angles = powers["refine"](model, axes)
                if angles is not None:
                    outcome = "compatible"
                    result["witness"] = powers["reconstruct"](u, v, order, height, angles, model)
                else:
                    outcome = "unresolved" if result["unresolved_rectangles"] else "angular_excluded"
                candidates.append({**entry(row, order), "outcome": outcome,
                                   "light_squared": list(map(bounds, model)), **result})
                if outcome == "angular_excluded":
                    candidates[-1]["sharp_delta_relaxation"] = angular_margin(
                        row, order, model, height, axes, powers)
            if outcome.endswith("_excluded") and gaps[0] > 0:
                distances[category].append((*gaps, row, order))
            groups[category][outcome] += 1

    for category, counts in groups.items():
        require(sum(counts[x] for x in OUTCOMES) == len(orders)*counts["pairs"],
                "six orders per pair")
        for key in OUTCOMES:
            counts.setdefault(key, 0)
    return groups, distances, endpoint_margins, phase_margins, candidates, target


def nearest(rows, height, target, powers):
    # A strict interval separation certifies the identity as well as the distance.
    rows.sort()
    first, next_best = rows[:2]
    require(first[1] < next_best[0], "unique nearest failure in the enclosing box")
    lo, hi, row, order = first
    u, v = row[:2]
    alpha, beta = (powers["complex_source"](base, height) for base in (u, v))
    endpoint, middle = arb(1)/(u*v), abs(alpha+beta)**2
    norm = 1+endpoint+middle
    direct = tuple((endpoint/norm, middle/norm, 1/norm)[j] for j in order)
    direct_gap = distance(direct, tuple((x.lower(), x.upper()) for x in target))
    bounds = powers["bounds"]
    require(bounds(direct_gap)[0] > 0 and
            max(lo, bounds(direct_gap)[0]) <= min(hi, bounds(direct_gap)[1]),
            "independent complex phase check")
    return {**entry(row, order), "light_squared": list(map(bounds, direct)),
            "gap_to_marginal_box": [lo, hi],
            "direct_complex_gap": bounds(direct_gap),
            "next_gap_lower_bound": next_best[0]}


def minimum(rows):
    margin, row, order = min(rows)
    return {**entry(row, order), "gap_lower_bound": margin}


def main():
    ctx.prec, ctx.threads = 224, 1
    powers, flavor, old, outer = (checked(name) for name in INPUTS)
    height, zero = zero_box(old, outer["hardy_sign"])
    prefix, pairs = powers["pair_domain"]()
    require(len(prefix) == 2328 and len(pairs) == 14604, "published domain sizes")
    groups, distances, endpoints, phases, candidates, target = scan(height, pairs, flavor, powers)
    require({key: counts["pairs"] for key, counts in groups.items()} ==
            {"unit_steps": 9744, "different_primes_nonunit_step": 4776,
             "same_prime_distinct_steps": 84}, "complete pair categories")
    require(groups["unit_steps"]["endpoint_excluded"] == 58464-480 and
            groups["unit_steps"]["phase_excluded"] == 480, "reproduce original unit-step result")
    bounds = powers["bounds"]
    result = {
        "ordinal": ORDINAL, "zero_certificate": zero,
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "inputs_sha256": INPUTS, "precision_bits": ctx.prec,
        "decimal_bounds_denominator": powers["SCALE"], "product_strict_upper": powers["LIMIT"],
        "power_prefix_count": len(prefix), "rho": "1/2500",
        "angle_closed_rad": flavor["ANGLE_BOX"], "pdg_light_squared_box": list(map(bounds, target)),
        "repeated_identical_column": "rank at most one for all positive exponents",
        "categories": groups, "candidates_after_endpoint_and_phase_screens": candidates,
        "endpoint_exclusion_minimum": {key: minimum(rows) for key, rows in endpoints.items()},
        "phase_exclusion_minimum": {key: minimum(rows) for key, rows in phases.items()},
        "nearest_marginal_exclusion_by_category": {
            key: nearest(rows, height, target, powers) for key, rows in distances.items()
        },
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
