#!/usr/bin/env python3
"""Certify the shortest centered actual-zero windows for two fixed CKM witnesses."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
CP_SOURCE = "ch39-natural-two-source-cp-phase.py"
CP_SHA = "7f63fbd627256f5de2ec7ad89fde7fa038778c83431aa077b7424d78d87bc287"
CASES = ((9246927185, 29, 443), (17407131733, 31, 389))
RADIUS = 9  # Also tests the centered window of 19 distinct equal-weight zeros.
TRIANGLE = (-3, -2, 3)
MAX_DEPTH = 24


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def dyadic(pair):
    mantissa, exponent = pair
    return arb(mantissa) * arb(2)**exponent


def actual_window(n, anchor):
    """Use indexed zeros and certify the multiplicity by full-strip counts."""
    first = n - RADIUS
    offsets = range(-RADIUS, RADIUS + 1)
    heights = {}
    for j, zero in zip(offsets, acb.zeta_zeros(first, len(offsets)), strict=True):
        require(zero.is_finite() and zero.real == arb(1)/2 and zero.imag > 0,
                f"critical-line root enclosure at {n+j}")
        heights[j] = zero.imag

    ordered = list(heights.values())
    require(all(a < b for a, b in zip(ordered, ordered[1:])), "strictly ordered zero boxes")
    ends = ordered[0].lower() - arb(1)/1024, ordered[-1].upper() + arb(1)/1024
    require(all(endpoint.is_exact() for endpoint in ends), "exact full-strip count endpoints")
    counts = tuple(endpoint.zeta_nzeros().unique_fmpz() for endpoint in ends)
    require(counts == (first - 1, n + RADIUS), f"complete strip count at {n}")
    lo, hi = map(dyadic, anchor)
    require(lo.is_exact() and hi.is_exact() and lo < hi, "published dyadic anchor bounds")
    require(heights[0].overlaps(lo.union(hi)), "zeta_zeros intersects published anchor")
    indexed_anchor = heights[0]
    heights[0] = indexed_anchor.intersection(lo.union(hi))
    return heights, indexed_anchor, tuple(map(int, counts)), ends


def orient(a, b, c):
    """Signed planar determinant det(b - a, c - a)."""
    return ((b - a).conjugate() * (c - a)).imag


def triangle_coordinates(vertices, target):
    determinant = orient(*vertices)
    require(determinant > 0, "counterclockwise nondegenerate triangle")
    return tuple(orient(vertices[(i + 1) % 3], vertices[(i + 2) % 3], target) / determinant
                 for i in range(3))


def first_triangle(target, phases, outward):
    require(target.real < 1, "radius zero excludes the fixed target with Re C < 1")
    exclusions = [{"radius": 0, "one_minus_Re_C": outward(1 - target.real)}]
    for radius in range(1, RADIUS + 1):
        # Midpoints propose a cyclic order. All orientations certify it.
        offsets = sorted(range(-radius, radius + 1), key=lambda j: phases[j].arg().mid())
        edges = list(zip(offsets, offsets[1:] + offsets[:1]))
        signs = []
        for a, b in edges:
            others = [orient(phases[a], phases[b], phases[j])
                      for j in offsets if j not in (a, b)]
            require(all(value > 0 for value in others), f"strict support edge {a,b}")
            signs.append((a, b, orient(phases[a], phases[b], target),
                          min(value.lower() for value in others)))
        separating = next((edge for edge in signs if edge[2] < 0), None)
        if separating is not None:
            a, b, signed, inside = separating
            exclusions.append({"radius": radius, "edge_offsets": [a, b],
                               "signed_target": outward(signed),
                               "other_vertex_side_lower": outward(inside)[0]})
            continue
        require(all(signed > 0 for _, _, signed, _ in signs),
                f"strictly inside radius {radius} polygon")
        require(all(abs(j) <= radius for j in TRIANGLE), "chosen triangle within first window")
        vertices = tuple(phases[j] for j in TRIANGLE)
        weights = triangle_coordinates(vertices, target)
        require(all(weight > 0 for weight in weights), "positive exact barycentric weights")
        require(sum(weights).contains(1) and sum(w*z for w, z in zip(weights, vertices)).overlaps(target),
                "barycentric identity enclosure")
        pair_determinants = []
        for a, b in combinations(sorted(offsets), 2):
            side = orient(phases[a], phases[b], target)
            require(not side.contains(0), f"target off the line through {a,b}")
            pair_determinants.append({"offsets": [a, b], "signed_target": outward(side)})
        return radius, exclusions, signs, weights, pair_determinants
    raise ArithmeticError("no certified triangle in indexed window")


def cover_domain(parent, cp, evaluate, model, phases, equal19):
    """Cover every compatible point, including boundary points, by closed cells."""
    axes = [parent["interval"](axis) for axis in parent["ANGLE_BOX"]]
    axes[3] = axes[3].cos()
    domain = tuple(tuple(map(Fraction, parent["ANGLE_BOX"][i])) for i in (1, 2))
    pending = [(domain, 0)]
    counts, terminal_depths = Counter(), Counter()
    ranges = [(arb.pos_inf(), arb.neg_inf())] * 10
    vertices = tuple(phases[j] for j in TRIANGLE)
    small_weight = arb(1)/1000
    weight_floor = arb(1)/50
    other_offsets = set(range(-3, 4)) - set(TRIANGLE)
    # These affine coordinates allow all seven weights to be strictly positive too.
    corrections = tuple(small_weight * sum(coordinate) for coordinate in zip(*(
        triangle_coordinates(vertices, phases[j]) for j in sorted(other_offsets)
    )))
    while pending:
        bounds, depth = pending.pop()
        counts["examined"] += 1
        angles, rejected_by = cp["cover"](
            bounds, model, axes, parent["eliminated_angles"], parent["interval"]
        )
        if rejected_by:
            counts[f"excluded_{rejected_by}"] += 1
            terminal_depths[depth] += 1
            continue
        result = evaluate(angles)
        if result is not None:
            coherence, _ = result
            weights = triangle_coordinates(vertices, coherence)
            full_weights = tuple(w - c for w, c in zip(weights, corrections, strict=True))
            side = orient(phases[2], phases[-2], coherence)
            modulus = abs(coherence)
            positive = all(w > weight_floor for w in (*weights, *full_weights))
            if positive and side < 0 and modulus > abs(equal19):
                counts["certified"] += 1
                terminal_depths[depth] += 1
                values = (coherence.real, coherence.imag, *weights, side, modulus,
                          *full_weights)
                ranges = cp["update_ranges"](ranges, values)
                continue
        require(depth < MAX_DEPTH, f"unresolved closed cell {bounds}")
        counts["split"] += 1
        axis = depth % 2
        lo, hi = bounds[axis]
        mid = (lo + hi)/2
        for segment in ((lo, mid), (mid, hi)):
            child = list(bounds)
            child[axis] = segment
            pending.append((tuple(child), depth + 1))

    require(counts["certified"] > 0 and counts["examined"] == 2*counts["split"]+1,
            "closed-cover accounting")
    require(sum(Fraction(count, 2**depth) for depth, count in terminal_depths.items()) == 1,
            "all exact closed cells accounted for")
    outward = parent["outward"]
    real, imag, w0, w1, w2, side, modulus, w0_full, w1_full, w2_full = (
        [outward(lo)[0], outward(hi)[1]] for lo, hi in ranges
    )
    return {
        "counts": {**counts, "unresolved": 0},
        "terminal_depth_counts": dict(sorted(terminal_depths.items())),
        "C": [real, imag],
        "triangle_weights": [w0, w1, w2],
        "radius_two_edge_offsets": [2, -2],
        "radius_two_signed_side": side,
        "abs_C": modulus,
        "all_seven_other_weight_each": "1/1000",
        "all_seven_triangle_weights_after_correction": [w0_full, w1_full, w2_full],
    }


def scan(case, published, parent, cp, matrix):
    n, p, q = case
    row = next(entry for entry in published["ordinals"] if entry["ordinal"] == n)
    fit = next(entry for entry in row["component_survivors"]
               if (entry["p"], entry["q"], entry["status"]) == (p, q, "inside"))
    permutation = tuple(fit["permutation"])
    require(permutation == (2, 1, 0), "published character order")
    anchor = row["zero"]["height"]
    heights, indexed_anchor, counts, ends = actual_window(n, anchor)
    a, b, left, light, model, _ = cp["source_data"](heights[0], p, q, permutation)
    rho = arb(1)/2500
    log_ratio = (arb(q)/p).log()
    phases = {j: acb(0, (height - heights[0])*log_ratio).exp() if j else acb(1)
              for j, height in heights.items()}
    equal19 = sum(phases.values())/len(phases)

    def evaluate(angles):
        _, kernel, _ = cp["kernel_enclosure"](angles, left, light, model, rho, matrix)
        if kernel is None:
            return None
        kpp, re_kpq, im_kpq, kqq = kernel
        return acb(re_kpq, im_kpq)/(kpp*kqq).sqrt(), kernel

    coordinates = fit["free_coordinates"]
    theta23, theta13 = map(parent["rational"], coordinates)
    theta12, cosine = parent["eliminated_angles"](theta23, theta13, model)
    angles = theta12, theta23, theta13, cosine.acos()
    reconstructed = parent["reconstruct"](a, b, permutation, angles, matrix)
    outward = parent["outward"]
    bounds = parent["complex_bounds"]
    dyadic_bounds = parent["dyadic_bounds"]
    target, kernel = evaluate(angles)
    radius, exclusions, edges, weights, pair_sides = first_triangle(target, phases, outward)
    require(radius == max(map(abs, TRIANGLE)), "whole-box triangle is in the optimal window")
    require(exclusions[-1]["edge_offsets"] == [2, -2], "certified radius-two edge")
    return {
        "ordinal": n, "p": p, "q": q, "permutation": permutation,
        "zero_count_endpoints": [parent["dyadic"](endpoint) for endpoint in ends],
        "full_strip_counts": counts,
        "published_anchor_dyadic_bounds": anchor,
        "indexed_anchor_dyadic_bounds": dyadic_bounds(indexed_anchor),
        "zeros": [
            {"offset": j, "ordinal": n+j, "height_dyadic_bounds": dyadic_bounds(height),
             "phase": bounds(phases[j])} for j, height in heights.items()
        ],
        "fixed_witness": {
            "theta23_theta13": coordinates, "C": bounds(target),
            "K_pp_Re_K_pq_Im_K_pq_K_qq": list(map(outward, kernel)),
            "direct_gram_readout": reconstructed,
            "minimum_radius": radius,
            "prefix_exclusions": exclusions,
            "first_hull_edges": [
                {"offsets": [a, b], "signed_target": outward(signed),
                 "other_vertex_side_lower": outward(inside)[0]} for a, b, signed, inside in edges
            ],
            "triangle_offsets": TRIANGLE,
            "triangle_ordinals": [n+j for j in TRIANGLE],
            "triangle_signed_double_area": outward(orient(*(phases[j] for j in TRIANGLE))),
            "triangle_weights": list(map(outward, weights)),
            "all_pair_line_determinants": pair_sides,
        },
        "whole_compatible_box": cover_domain(parent, cp, evaluate, model, phases, equal19),
        "fixed_19_consecutive_equal_weight_C": bounds(equal19),
        "fixed_19_consecutive_equal_weight_abs_C": outward(abs(equal19)),
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    require(sha256((ROOT / CP_SOURCE).read_bytes()).hexdigest() == CP_SHA, "pinned CP replay")
    cp = run_path(str(ROOT / CP_SOURCE))
    parent = run_path(str(cp["checked_file"](".py", cp["PARENT_CODE_SHA"])))
    published = json.loads(cp["checked_file"](".json", cp["PARENT_DATA_SHA"]).read_text())
    matrix = parent["source"](*parent["SOURCES"][1])["matrix"]
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "coherent_kernel_source_sha256": cp["PARENT_DATA_SHA"],
        "precision_bits": ctx.prec, "bounds_denominator": parent["SCALE"],
        "angle_box_closed": parent["ANGLE_BOX"], "rho": "1/2500",
        "phase_convention": "p<q, unit constant terms, C=K_pq/sqrt(K_pp K_qq), exp(+i delta_gamma log(q/p))",
        "results": [scan(case, published, parent, cp, matrix) for case in CASES],
    }, indent=2))


if __name__ == "__main__":
    main()
