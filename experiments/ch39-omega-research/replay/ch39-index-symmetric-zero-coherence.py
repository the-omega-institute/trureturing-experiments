#!/usr/bin/env python3
"""Certify the closed CKM reachability cut for two actual-zero phase blocks."""

import json
from bisect import bisect_left
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

import flint
from flint import arb, ctx


PHASE_DATA = "ch39-actual-zero-phase-windows.json"
PHASE_SHA = "b6d6964ff0569d9a4dada52b6f89b190df57b3c2c66a5c56b7538c7ce1624856"
CKM_REPLAY = (
    ("ch39-natural-two-source-cp-phase.py",
     "7f63fbd627256f5de2ec7ad89fde7fa038778c83431aa077b7424d78d87bc287"),
    ("ch39-natural-coherent-two-prime-five-zeros.py",
     "7c4ae58a80ea48fe793a88141cab61993d6f6d5102fce2e79036f0674c81022d"),
    ("ch39-two-prime-schur-ckm.py",
     "7a3fe3882623062a9b5577b31d585a7380dcbac56f16c377a3b9e1bc4da68cf9"),
)
H = 379
CUT = (379, 115)
POLYGON = (208, 118, 265, 143, 281, 224, 200, 86, 379, 115, 318, 0,
           187, 301, 57, 163, 342, 171, 277, 261, 8, 220, 195, 77)


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def checked_file(name, digest):
    path = Path(__file__).with_name(name)
    require(sha256(path.read_bytes()).hexdigest() == digest, f"input digest {name}")
    return path


def minus(a, b):
    return (a[0] - b[1], a[1] - b[0])


def times(a, b):
    products = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(products), max(products))


def orientation(a, b, z):
    """Integer enclosure of the signed double area, divided by the scale squared."""
    return minus(times(minus(b[0], a[0]), minus(z[1], a[1])),
                 times(minus(b[1], a[1]), minus(z[0], a[0])))


def increase_scale(box):
    return tuple((2 * lo, 2 * hi) for lo, hi in box)


def pair_boxes(windows, scale):
    # Keep division by two in the common denominator. Each linear combination
    # uses independent outward endpoints of the two consecutive prefix boxes.
    require(windows[0] == [[scale, scale], [0, 0]], "exact anchor character")
    pairs = [increase_scale(windows[0])]
    for h, (previous, current) in enumerate(zip(windows, windows[1:]), 1):
        current_factor = 2 * h + 1
        previous_factor = 2 * h - 1
        pairs.append(tuple(
            minus(times((current_factor, current_factor), now),
                  times((previous_factor, previous_factor), old))
            for old, now in zip(previous, current, strict=True)
        ))
    return pairs


def projection(normal, box):
    x, y = (times((a, a), axis) for a, axis in zip(normal, box, strict=True))
    return (x[0] + y[0], x[1] + y[1])


def separator(pairs, target, normal, threshold, scale):
    supports = [projection(normal, box)[1] for box in pairs]
    index = max(range(len(supports)), key=supports.__getitem__)
    upper = supports[index]
    lower = projection(normal, target)[0]
    require(Fraction(upper, scale) < threshold < Fraction(lower, scale),
            "strict rational line between prefix hull and full CKM outer box")
    return {"radius": len(pairs) - 1, "normal": normal, "threshold": str(threshold),
            "max_upper_vertex": index, "hull_support_upper": upper,
            "ckm_support_lower": lower, "gap_lower": lower - upper}


def support_margins(pairs, edge):
    a, b = edge
    return [orientation(pairs[a], pairs[b], point)[0]
            for i, point in enumerate(pairs) if i not in edge]


def height_reflection_gap(row, radius):
    """Certify that even different offsets never have opposite actual displacements."""
    heights = row["heights"]
    require(all(a[1] < b[0] for a, b in zip(heights, heights[1:])),
            "source heights are strictly ordered")
    anchor = heights[radius]
    right = heights[radius + 1:]
    right_upper = [hi for _, hi in right]
    minimum = None
    for lo, hi in heights[:radius]:
        reflected = (2 * anchor[0] - hi, 2 * anchor[1] - lo)
        i = bisect_left(right_upper, reflected[0])
        gaps = []
        if i > 0:
            gaps.append(reflected[0] - right[i-1][1])
        if i < len(right):
            gaps.append(right[i][0] - reflected[1])
        gap = min(gaps)
        require(gap > 0, "strict separation from reflected actual heights")
        minimum = gap if minimum is None else min(minimum, gap)
    return minimum


def arb_box(endpoints, scale):
    lo, hi = (arb(x) / scale for x in endpoints)
    return lo.union(hi)


def outward(value, scale):
    require(value.is_finite(), "finite enclosure")
    return [int((value * scale).lower().floor().unique_fmpz()),
            int((value * scale).upper().ceil().unique_fmpz())]


def ckm_point(row, angles_box, source_scale, pair_scale, free):
    cp, parent, schur = (run_path(str(checked_file(*entry))) for entry in CKM_REPLAY)
    require(tuple(tuple(axis) for axis in angles_box) == parent["ANGLE_BOX"], "original CKM box")
    angle_intervals = tuple(tuple(map(Fraction, axis)) for axis in angles_box)
    require(all(lo <= coordinate <= hi for (lo, hi), coordinate
                in zip(angle_intervals[1:3], free, strict=True)), "closed free rectangle")
    height = arb_box(row["anchor"], source_scale)
    _, _, left, light, model, _ = cp["source_data"](height, *row["primes"], (2, 1, 0))
    rational = parent["rational"]
    theta23, theta13 = map(rational, free)
    def derived_inside(first, second):
        derived = parent["eliminated_angles"](first, second, model)
        if derived is None:
            return None
        theta12, cosine = derived
        delta = cosine.acos()
        for index, value in ((0, theta12), (3, delta)):
            lo, hi = map(rational, angle_intervals[index])
            if not lo < value < hi:
                return None
        return theta12, delta

    derived = derived_inside(theta23, theta13)
    require(derived is not None, "derived angles strictly inside their original axes")
    theta12, delta = derived
    angles = (theta12, theta23, theta13, delta)
    phase, entries, _ = cp["kernel_enclosure"](
        angles, left, light, model, arb(1)/2500, schur["matrix"])
    require(phase is not None, "positive kernel diagonals")
    pp, real, _, qq = entries
    normalized = (outward(real/(pp*qq).sqrt(), pair_scale), outward(phase, pair_scale))
    # A compatible continuous path from the fixed point to this excluded
    # corner certifies that the cutting line itself is attained.
    start = tuple(map(Fraction, row["ckm_interior_witness_theta23_theta13"]))
    require(all(lo <= t <= hi for (lo, hi), t
                in zip(angle_intervals[1:3], start, strict=True)), "closed path start")
    pending = [(Fraction(0), Fraction(1))]
    certified = 0
    while pending:
        lo, hi = pending.pop()
        free_boxes = [parent["interval"]((a + (b - a) * lo, a + (b - a) * hi))
                      for a, b in zip(start, free, strict=True)]
        if derived_inside(*free_boxes) is not None:
            certified += 1
            continue
        require(hi - lo > Fraction(1, 2**18), "closed compatible path cover")
        mid = (lo + hi) / 2
        pending.extend(((lo, mid), (mid, hi)))
    return {"theta23_theta13": [str(x) for x in free],
            "angles": [outward(x, pair_scale) for x in angles],
            "normalized_kernel": normalized,
            "certified_path_segments_from_fixed_witness": certified}


def certify_second(row, pairs, target, witness, angles_box, source_scale, scale):
    prior = separator(pairs[:H], target, (53853672, -162309854),
                      Fraction(71, 100) * 10**8, scale)
    first_polygon = list(zip(POLYGON, (*POLYGON[1:], POLYGON[0]), strict=True))
    polygon = []
    for edge in first_polygon:
        a, b = edge
        nonincident_margin = min(support_margins(pairs[:H+1], edge))
        require(nonincident_margin > 0, "strict CCW hull edge")
        all_ckm_margin = orientation(pairs[a], pairs[b], target)[0]
        if edge != CUT:
            require(all_ckm_margin > 0, "whole CKM outer box strictly inside other edges")
        polygon.append({"edge": edge, "nonincident_vertex_margin_lower": nonincident_margin,
                        "ckm_margin_lower": all_ckm_margin})

    min_cut = min(support_margins(pairs, CUT))
    require(min_cut > 0, "cut remains a strict supporting edge through the final radius")
    a, b = CUT
    included = orientation(pairs[a], pairs[b], witness)
    require(included[0] > 0, "fixed witness strictly inside the cut")
    excluded = ckm_point(row, angles_box, source_scale, scale, (Fraction("0.04317"), Fraction("0.00385")))
    excluded_margin = orientation(pairs[a], pairs[b], excluded["normalized_kernel"])
    require(excluded_margin[1] < 0, "compatible original closed-box endpoint is out")

    # Every one-vertex representation would lie on a line through a second vertex.
    pair_margin = min(
        max(lo, -hi) for i, j in combinations(range(len(pairs)), 2)
        for lo, hi in (orientation(pairs[i], pairs[j], witness),)
    )
    require(pair_margin > 0, "no one- or two-vertex representation through the final radius")

    # The simplex with anchor and the two cut vertices attains the supporting
    # inequality. Its exact barycentric coordinates are ratios of double areas.
    support = (0, a, b)
    determinant = orientation(*(pairs[i] for i in support))
    require(determinant[0] > 0, "positive oriented anchor triangle")
    numerators = (
        included,
        orientation(pairs[b], pairs[0], witness),
        orientation(pairs[0], pairs[a], witness),
    )
    weights = [arb_box(numerator, 1) / arb_box(determinant, 1) for numerator in numerators]
    require(all(weight > 0 for weight in weights), "strictly positive weights")
    require(arb(25)/361 < weights[0] < arb(7)/19, "shell mass comparisons")
    all_ckm_numerator = orientation(pairs[a], pairs[b], target)[1]
    all_ckm_upper = Fraction(all_ckm_numerator, determinant[0])
    require(all_ckm_upper < Fraction(7, 19), "one-shell mass excluded for the entire CKM set")
    weight_scale = 10**18
    return {
        "predecessor_separation": prior, "fixed_witness_first_radius": H,
        "any_compatible_first_radius": H, "whole_compatible_through_max_radius": False,
        "minimal_orbit_support": 3, "minimal_individual_zero_support": 5,
        "all_two_vertex_lines_abs_margin_lower": pair_margin,
        "first_radius_hull_edges_counterclockwise": polygon,
        "complete_compatible_set_cut": {
            "radii_inclusive": [H, len(pairs)-1], "edge": CUT,
            "rule": "orient(P_379, P_115, CKM) >= 0",
            "nonincident_vertex_margin_lower_through_max_radius": min_cut,
            "fixed_witness_margin": included, "excluded_compatible_point": excluded,
            "excluded_point_margin": excluded_margin,
        },
        "max_anchor_mass_at_fixed_witness": {
            "radii_inclusive": [H, len(pairs)-1], "orbit_support": support,
            "weights_denominator": weight_scale,
            "weights": [outward(weight, weight_scale) for weight in weights],
            "alpha_below": "7/19", "alpha_above": "25/361",
            "whole_ckm_set_alpha_upper": str(all_ckm_upper),
        },
    }


def main():
    ctx.prec = 192
    data = json.loads(checked_file(PHASE_DATA, PHASE_SHA).read_text())
    source_scale = data["outward_denominator"]
    pair_scale = 2 * source_scale
    radius = data["maximum_window_radius"]
    angles_box = data["ckm_closed_angles_radians"]
    rows = data["results"]
    require(data["exponential"] == "exp(+i*(gamma_(n+j)-gamma_n)*log(q/p))",
            "fixed positive exponent convention")
    require(data["spectrum"] == ["0", "1/2500", "1"] and radius == 609 and
            [(row["ordinal"], row["primes"]) for row in rows] ==
            [(9246927185, [29, 443]), (17407131733, [31, 389])], "original model and anchors")
    results = []
    for row in rows:
        require(len(row["heights"]) == 2*radius+1 and
                len(row["prefixes_re_im"]) == radius+1, "complete finite input")
        pairs = pair_boxes(row["prefixes_re_im"], source_scale)
        target = increase_scale(row["whole_ckm_set_re_im_outer"])
        witness = increase_scale(row["ckm_interior_witness_re_im"])
        if row["ordinal"] == 9246927185:
            conclusion = {
                "full_radius_separation": separator(
                    pairs, target, (59684787, -146764642), Fraction(94, 100)*10**8, pair_scale),
                "fixed_witness_first_radius": None, "any_compatible_first_radius": None,
                "whole_compatible_through_max_radius": False,
            }
        else:
            conclusion = certify_second(row, pairs, target, witness, angles_box,
                                        source_scale, pair_scale)
        results.append({"ordinal": row["ordinal"], "primes": row["primes"],
                        "fixed_witness_re_im": witness,
                        "height_reflection_gap_lower": height_reflection_gap(row, radius),
                        "all_mirror_pair_re_im": pairs, **conclusion})
    return {"source_commit": "cab0a4d8aecccd6aa8d10daee7c370fcfd08454d",
            "input_sha256": PHASE_SHA, "phase_convention": data["exponential"],
            "python_flint": flint.__version__, "flint": flint.__FLINT_VERSION__,
            "precision_bits": ctx.prec,
            "maximum_radius": radius, "phase_coordinate_denominator": pair_scale,
            "area_denominator": pair_scale**2, "height_denominator": source_scale,
            "ckm_closed_angles_radians": angles_box, "results": results}


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
