#!/usr/bin/env python3
"""Certify the all-height light-column distances of two natural Dirichlet sources."""

import json
from itertools import permutations
from math import isqrt

from flint import arb, ctx

CENTRAL = ("0.22704", "0.04275", "0.00377", "1.139")
COORDINATES = "uct"
CUTOFF = "0.00001"
DENOMINATOR = 10**30
EXPECTED_RATIO_FLOORS = {(0, 1): 18, (0, 2): 12415, (1, 2): 661}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def directed(value):
    scaled = value * DENOMINATOR
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def product_window(small, large, cutoff):
    require(small > cutoff and large > cutoff, "positive endpoint bounds")
    lower = ((large - cutoff) / (small + cutoff))**2
    upper = ((large + cutoff) / (small - cutoff))**2
    start = int(lower.lower().ceil().unique_fmpz())
    stop = int(upper.upper().floor().unique_fmpz())
    return range(max(6, start), stop + 1), [directed(lower), directed(upper)]


def factors(product):
    for a in range(2, isqrt(product) + 1):
        b, residue = divmod(product, a)
        if residue == 0 and a < b:
            yield a, b


def is_prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n) + 1))


def analytic_survivors(target, cutoff, primes_only):
    survivors = set()
    for order in permutations(range(3)):
        small, middle, large = (target[i] for i in order)
        products, _ = product_window(small, large, cutoff)
        ratio_low = (middle - cutoff) / (large + cutoff)
        ratio_high = (middle + cutoff) / (large - cutoff)
        for product in products:
            root = arb(product).sqrt()
            if abs(root * small - large) > cutoff * arb(product + 1).sqrt():
                continue
            for a, b in factors(product):
                if primes_only and not (is_prime(a) and is_prime(b)):
                    continue
                inv_a, inv_b = (1 / arb(n).sqrt() for n in (a, b))
                if inv_a + inv_b < ratio_low or ratio_high < inv_a - inv_b:
                    continue
                survivors.add(("".join(COORDINATES[i] for i in order), a, b))
    return survivors


def phase_class(a, b, middle):
    cos_phase = (middle**2 - arb(1) / a - arb(1) / b) * arb(a * b).sqrt() / 2
    log_ratio = (arb(b) / a).log()
    return {"phase_cosine": directed(cos_phase),
            "height_offset": directed(cos_phase.acos() / log_ratio),
            "height_period": directed(2 * arb.pi() / log_ratio)}


def nearest(target, a, b, order):
    small, middle, large = (target[i] for i in order)
    h = 1 / arb(a * b).sqrt()
    inv_a, inv_b = (1 / arb(n).sqrt() for n in (a, b))
    arc_low, arc_high = inv_a - inv_b, inv_a + inv_b
    projected = middle * (1 + h**2) / (large + h * small)
    candidate = projected.max(arc_low).min(arc_high)
    normal = abs(small - h * large) / (1 + h**2).sqrt()
    plane_distance = normal * (2 / (1 + (1 - normal**2).sqrt())).sqrt()

    norm = (1 + h**2 + candidate**2).sqrt()
    distance = ((small - h / norm)**2 + (middle - candidate / norm)**2
                + (large - 1 / norm)**2).sqrt()
    interior = arc_low < projected < arc_high
    if interior:
        require(distance.overlaps(plane_distance), "analytic plane distance and direct chord")
        distance = plane_distance

    return distance, candidate, {
        "bases": [a, b], "product": a * b, "order": "".join(COORDINATES[i] for i in order),
        "prime_pair": is_prime(a) and is_prime(b), "projection_interior": interior,
        "arc_middle_ratio": [directed(arc_low), directed(arc_high)],
        "projected_middle_ratio": directed(projected), "nearest_middle_ratio": directed(candidate),
        "plane_lower_bound": directed(plane_distance),
        "distance": directed(distance), "angle": directed(2 * (distance / 2).asin()),
    }


def certify_tiers(rows, count):
    tiers = []
    remaining = rows
    for _ in range(count):
        best_distance, best = min(remaining, key=lambda row: row[0].upper())
        require(best["projection_interior"], "tier winner lies inside its arc")
        # An interior projection depends only on the plane, hence on product and row order.
        tied = [row for row in remaining
                if row[1]["projection_interior"] and row[1]["order"] == best["order"]
                and row[1]["product"] == best["product"]]
        remaining = [row for row in remaining if row not in tied]
        require(all(best_distance < distance for distance, _ in remaining), "strict tier separation")
        tiers.append([row[1] for row in tied])
    return tiers


def main():
    ctx.prec, ctx.threads = 192, 1
    s12, c12 = arb(CENTRAL[0]).sin_cos()
    s23, c23 = arb(CENTRAL[1]).sin_cos()
    s13, c13 = arb(CENTRAL[2]).sin_cos()
    delta = arb(CENTRAL[3])
    x_u = c12 * c13
    v_cd, w_cd = s12 * c23, c12 * s23 * s13
    v_td, w_td = s12 * s23, c12 * c23 * s13
    x_c = (v_cd**2 + w_cd**2 + 2 * v_cd * w_cd * delta.cos()).sqrt()
    x_t = (v_td**2 + w_td**2 - 2 * v_td * w_td * delta.cos()).sqrt()
    target = (x_u, x_c, x_t)
    require(sum(x**2 for x in target).contains(1), "unit PDG light column")
    ratios = {}
    for (i, j), floor in EXPECTED_RATIO_FLOORS.items():
        square = (target[i] / target[j])**2
        require(floor < square < floor + 1, "consecutive integers strictly enclose endpoint ratio")
        ratios[COORDINATES[i] + "/" + COORDINATES[j]] = directed(square)

    cutoff = arb(CUTOFF)
    windows = {}
    all_rows = []
    all_products = set()
    for order in permutations(range(3)):
        i, _, k = order
        products, bounds = product_window(target[i], target[k], cutoff)
        all_products.update(products)
        counts = {"all": 0, "prime": 0, "within_cutoff": 0}
        for product in products:
            for a, b in factors(product):
                distance, middle, row = nearest(target, a, b, order)
                counts["all"] += 1
                counts["prime"] += row["prime_pair"]
                if distance < cutoff:
                    row.update(phase_class(a, b, middle))
                    all_rows.append((distance, row))
                    counts["within_cutoff"] += 1
                else:
                    require(distance > cutoff, "strict cutoff comparison")
        windows["".join(COORDINATES[i] for i in order)] = {
            "ratio_bounds_at_cutoff": bounds,
            "integer_range": [products.start, products.stop - 1] if products else None,
            "pairs": counts,
        }

    # Prime supports with a common integer step L >= 2 would need N=(pq)^L.
    # The same test covers integer supports with steps L >= 2.
    powers = []
    for base in range(6, isqrt(max(all_products)) + 1):
        power = base**2
        while power <= max(all_products):
            if power in all_products:
                powers.append(power)
            power *= base
    require(not powers, "no common integer skip step can compete at the cutoff")

    prime_rows = [row for row in all_rows if row[1]["prime_pair"]]
    tiers = {"prime": certify_tiers(prime_rows, 2), "integer": certify_tiers(all_rows, 3)}
    inequality_checks = {}
    for domain, thresholds in (("prime", ("4e-6", CUTOFF)),
                               ("integer", ("1e-7", "1.4e-6", "1.5e-6"))):
        found = set()
        inequality_checks[domain] = {}
        for threshold, tier in zip(thresholds, tiers[domain], strict=True):
            found.update((row["order"], *row["bases"]) for row in tier)
            survivors = analytic_survivors(target, arb(threshold), domain == "prime")
            require(survivors == found, "independent necessary inequalities give exactly the tiers")
            inequality_checks[domain][threshold] = sorted(survivors)
    leading_products = sorted({tier[0]["product"] for domain in tiers.values() for tier in domain})
    comparisons = {}
    for product in leading_products:
        comparisons[product] = [nearest(target, a, b, (2, 1, 0))[2] for a, b in factors(product)]

    # Vary only delta inside the reference box to put the light column on the winning prime arc.
    a, b = tiers["prime"][0][0]["bases"]
    box_cosine = (v_td**2 + w_td**2 - x_u**2 / (a * b)) / (2 * v_td * w_td)
    box_delta = box_cosine.acos()
    box_middle = (v_cd**2 + w_cd**2 + 2 * v_cd * w_cd * box_cosine).sqrt() / x_u
    inv_a, inv_b = (1 / arb(n).sqrt() for n in (a, b))
    require(arb("1.116") < box_delta < arb("1.162"), "delta strictly inside the reference box")
    require(inv_a - inv_b < box_middle < inv_a + inv_b, "box light column inside the prime arc")

    report = {
        "precision_bits": ctx.prec, "interval_denominator": DENOMINATOR,
        "central_angles_radians": CENTRAL, "light_column": list(map(directed, target)),
        "central_squared_ratios": ratios, "strict_chord_cutoff": CUTOFF,
        "order_windows_small_middle_large": windows, "skip_step_products_inside_windows": powers,
        "tiers": tiers, "independent_inequality_checks": inequality_checks,
        "all_factorizations_of_leading_products_in_tcu_order": comparisons,
        "all_pairs_strictly_within_cutoff": [row for _, row in sorted(
            all_rows, key=lambda pair: (pair[1]["product"], pair[1]["bases"], pair[1]["order"]))],
        "reference_box_exact_light_column": {
            "bases": [a, b], "order": "tcu", "delta": directed(box_delta),
            "middle_ratio": directed(box_middle), **phase_class(a, b, box_middle),
        },
    }
    print(json.dumps(report, separators=(",", ":"), indent=1))


if __name__ == "__main__":
    main()
