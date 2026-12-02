#!/usr/bin/env python3
"""Replay the common nineteen-site S3 offset test using exact integers."""

import json
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
from math import isqrt
from pathlib import Path


RADIUS = 609
UNIT = 4 * 10**30
REPORT_SCALE = 10**18
CASES = ((9246927185, 29, 443), (17407131733, 31, 389))
INPUTS = {
    "ch39-actual-zero-phase-windows.json": (
        "cab0a4d8aecccd6aa8d10daee7c370fcfd08454d",
        "b6d6964ff0569d9a4dada52b6f89b190df57b3c2c66a5c56b7538c7ce1624856",
    ),
    "ch39-common-offset-ckm.json": (
        "992176047c030219f220f176e0bac08d75fecb5b",
        "df74f2bc4ca085f4017fa8477e20f49d5093958ba068a715915bf91cae7bba23",
    ),
    "ch39-nineteen-shell-source-coherence.json": (
        "36736632af80a26dfe64c6f1f6afc800a1fa08c7",
        "f553e33ba942eda02322fb241f2f3ebfdbf82c6b57123099a97631e2774ef5c8",
    ),
}


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def load(name):
    raw = Path(__file__).with_name(name).read_bytes()
    require(sha256(raw).hexdigest() == INPUTS[name][1], f"pinned input {name}")
    return json.loads(raw)


def shell_orbits():
    """List sorted orbit representatives for x^2 + y^2 + z^2 = 867."""
    orbits = []
    for x in range(isqrt(867) + 1):
        for y in range(x, isqrt(867 - x * x) + 1):
            z_squared = 867 - x * x - y * y
            z = isqrt(z_squared)
            if z >= y and z * z == z_squared:
                orbit = len(set(permutations((x, y, z))))
                orbits.append({"representative": [x, y, z], "size": orbit})
    require(sorted(row["size"] for row in orbits) == [1, 3, 3, 6, 6], "nineteen-site shell")
    return orbits


def paired_phase_boxes(rows, scale):
    require(len(rows) == RADIUS + 1, "full centered prefix window")
    require(rows[0] == [[scale, scale], [0, 0]], "exact offset zero")
    yield ((2 * scale, 2 * scale), (0, 0))
    for j, (previous, current) in enumerate(zip(rows, rows[1:]), 1):
        yield tuple(
            ((2 * j + 1) * lo - (2 * j - 1) * old_hi,
             (2 * j + 1) * hi - (2 * j - 1) * old_lo)
            for (old_lo, old_hi), (lo, hi) in zip(previous, current, strict=True)
        )


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def subtract(u, v):
    return tuple(x - y for x, y in zip(u, v, strict=True))


def center_and_radius(box, scale):
    require(UNIT % scale == 0, "common integer scale")
    multiplier = UNIT // scale
    require(all(lo <= hi for lo, hi in box), "ordered endpoints")
    centers = tuple((lo + hi) * multiplier // 2 for lo, hi in box)
    radii = tuple(max(center - lo * multiplier, hi * multiplier - center)
                  for center, (lo, hi) in zip(centers, box, strict=True))
    squared = dot(radii, radii)
    root = isqrt(squared)
    return centers, root + (root * root < squared)


def less(left, right):
    return left[0] * right[1] < right[0] * left[1]


def distance_to_edge(length_squared, projection, start_squared, end_squared):
    if projection <= 0:
        return start_squared, 1
    if projection >= length_squared:
        return end_squared, 1
    return start_squared * length_squared - projection * projection, length_squared


def distance_to_triangle(aa, ab, bb, determinant, qa, qb, qq, qaa, qbb):
    s = bb * qa - ab * qb
    t = aa * qb - ab * qa
    if determinant > 0 and s >= 0 and t >= 0 and s + t <= determinant:
        return qq * determinant - s * qa - t * qb, determinant
    distances = (
        distance_to_edge(aa, qa, qq, qaa),
        distance_to_edge(bb, qb, qq, qbb),
        distance_to_edge(aa + bb - 2 * ab, qb - qa + aa - ab, qaa, qbb),
    )
    nearest = distances[0]
    for distance in distances[1:]:
        if less(distance, nearest):
            nearest = distance
    return nearest


def distance_interval(distance, error):
    numerator, denominator = distance
    require(numerator >= 0 and denominator > 0, "nonnegative squared distance")
    root = isqrt(numerator // denominator)
    upper = root + (root * root * denominator < numerator)
    return [max(0, root - error) * REPORT_SCALE // UNIT,
            ((upper + error) * REPORT_SCALE + UNIT - 1) // UNIT]


def projection_weights(a, b, q):
    aa, ab, bb = dot(a, a), dot(a, b), dot(b, b)
    determinant = aa * bb - ab * ab
    qa, qb = dot(q, a), dot(q, b)
    s, t = bb * qa - ab * qb, aa * qb - ab * qa
    require(determinant > 0 and min(s, t, determinant - s - t) > 0,
            "nearest midpoint projection is strictly interior")
    return [str(Fraction(n, determinant)) for n in (determinant - s - t, s, t)]


def scan(vertices, targets, vertex_error):
    # Work relative to V_0 and precompute each target's products with each vertex.
    basis = [subtract(vertex, vertices[0]) for vertex in vertices]
    norms = [dot(v, v) for v in basis]
    probes = []
    for name, (center, radius) in targets.items():
        q = subtract(center, vertices[0])
        qq = dot(q, q)
        products = [dot(q, v) for v in basis]
        residuals = [qq - 2 * qv + norm for qv, norm in zip(products, norms, strict=True)]
        probes.append((name, q, radius + vertex_error, qq, products, residuals))

    top = [[None, None] for _ in probes]
    count = 0
    for a, b in combinations(range(len(vertices)), 2):
        aa, ab, bb = norms[a], dot(basis[a], basis[b]), norms[b]
        determinant = aa * bb - ab * ab
        for (_, _, _, qq, products, residuals), leaders in zip(probes, top, strict=True):
            squared = distance_to_triangle(aa, ab, bb, determinant,
                                           products[a], products[b], qq, residuals[a], residuals[b])
            entry = (squared, (a, b))
            best, second = leaders
            if best is None or less(squared, best[0]):
                leaders[:] = [entry, best]
            elif second is None or less(squared, second[0]):
                leaders[1] = entry
        count += 1

    require(count == 185745, "all distinct unordered offset pairs including zero")
    results = {}
    for (name, q, error, _, _, _), (best, second) in zip(probes, top, strict=True):
        closest, (a, b) = best
        runner_up, next_pair = second
        center_range = distance_interval(closest, vertex_error)
        lower, upper = distance_interval(closest, error)
        next_lower, _ = distance_interval(runner_up, error)
        require(lower > 0, f"strict positive distance for {name}")
        results[name] = {
            "minimum_distance_lower_numerator": lower,
            "closest_triangle_to_center": [a, b],
            "second_triangle_to_center": list(next_pair),
            "next_triangle_distance_lower_numerator": next_lower,
            "minimum_distance_to_center_interval": center_range,
            "midpoint_projection_weights": projection_weights(basis[a], basis[b], q),
        }
        if name != "complete_ckm_rectangles":
            require(upper < next_lower, f"unique closest triangle for {name}")
            results[name]["minimum_distance_interval"] = [lower, upper]
            results[name]["closest_triangle_certified_for_target"] = True
            results[name]["zero_ordinals_at_offsets_minus_a_plus_a_minus_b_plus_b"] = [
                [n - a, n + a, n - b, n + b] for n, _, _ in CASES
            ]
    return count, results


def main():
    upstream, fixed, tight = map(load, INPUTS)
    require(upstream["maximum_window_radius"] == RADIUS, "upstream radius")
    require(upstream["exponential"] == "exp(+i*(gamma_(n+j)-gamma_n)*log(q/p))",
            "positive exponent convention")
    require(upstream["kernel_coordinate"] == "K_pq/sqrt(K_pp*K_qq), S_0p=S_0q=1",
            "normalization and orientation of the upstream coordinate")
    require(upstream["spectrum"] == ["0", "1/2500", "1"]
            and fixed["rho"] == tight["rho"] == "1/2500", "matching spectrum")
    require(upstream["ckm_closed_angles_radians"] == tight["angle_box_closed"]
            == fixed["angle_box_closed"], "matching closed CKM angle box")
    windows = upstream["results"]
    require(tuple((row["ordinal"], *row["primes"]) for row in windows) == CASES, "anchor order")
    by_number = {row["ordinal"]: row for row in tight["results"]}
    bounds = [by_number[n] for n, _, _ in CASES]
    require(all((row["p"], row["q"], row["permutation"]) == (p, q, [2, 1, 0])
                for (_, p, q), row in zip(CASES, bounds, strict=True)), "CKM source order")
    phases = [paired_phase_boxes(row["prefixes_re_im"], upstream["outward_denominator"])
              for row in windows]
    centers_and_radii = [center_and_radius(first + second, 2 * upstream["outward_denominator"])
                         for first, second in zip(*phases, strict=True)]
    centers, vertex_radii = zip(*centers_and_radii, strict=True)
    require(len(centers) == RADIUS + 1 and centers[0] == (UNIT, 0, UNIT, 0)
            and vertex_radii[0] == 0, "all paired vertices and exact anchor")
    fixed_rows = fixed["fixed_published_witnesses"]["source_parameters"]
    require([row["theta23_theta13"] for row in fixed_rows]
            == [row["witness"]["theta23_theta13"] for row in bounds], "fixed witness identifiers")
    require(fixed["bounds_denominator"] == tight["bounds_denominator"], "fixed witness scale")
    for witness, bound in zip(fixed_rows, bounds, strict=True):
        for (lo, hi), key in zip(witness["C"], ("Re_C", "Im_C"), strict=True):
            source_lo, source_hi = bound["witness"]["measurements"][key]
            require(source_lo <= lo <= hi <= source_hi, "fixed witness enclosed by both sources")
    raw_targets = {
        "fixed_published_witnesses": (
            [component for row in fixed_rows for component in row["C"]],
            fixed["bounds_denominator"],
        ),
        "complete_ckm_rectangles": (
            [row["all_compatible"][key] for row in bounds for key in ("Re_C", "Im_C")],
            tight["bounds_denominator"],
        ),
        "alternate_cab0a4d8_interior_witnesses": (
            [component for row in windows for component in row["ckm_interior_witness_re_im"]],
            upstream["outward_denominator"],
        ),
    }
    targets = {name: center_and_radius(box, scale) for name, (box, scale) in raw_targets.items()}
    error = max(vertex_radii)
    count, results = scan(centers, targets, error)
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "inputs": {name: {"commit": commit, "sha256": digest}
                   for name, (commit, digest) in INPUTS.items()},
        "joint_coordinates": ["Re_C1", "Im_C1", "Re_C2", "Im_C2"],
        "anchors_ordinal_p_q": CASES,
        "anchor_height_intervals_numerators": [row["anchor"] for row in windows],
        "anchor_height_denominator": upstream["outward_denominator"],
        "shell_orbits": shell_orbits(),
        "maximum_offset": RADIUS,
        "distinct_unordered_pairs_checked": count,
        "repeated_offset_pairs_covered_by_zero_offset_segments": RADIUS + 1,
        "distance_denominator": REPORT_SCALE,
        "integer_scale": UNIT,
        "vertex_error_upper_numerator_at_integer_scale": error,
        "tests": {
            name: {**result, "target_lo_hi_numerators": raw_targets[name][0],
                   "target_denominator": raw_targets[name][1],
                   "target_ball_radius_upper_numerator_at_integer_scale": targets[name][1]}
            for name, result in results.items()
        },
    }, indent=2))


if __name__ == "__main__":
    main()
