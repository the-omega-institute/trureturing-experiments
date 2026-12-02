#!/usr/bin/env python3
"""Replay the anchored S3 sign-law obstruction using exact rational arithmetic."""

import json
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations
from math import ceil, floor, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CKM = "ch39-nineteen-shell-source-coherence.json"
ZEROS = "ch39-adjacent-zero-coherent-kernel.json"
INPUTS = {
    CKM: "f553e33ba942eda02322fb241f2f3ebfdbf82c6b57123099a97631e2774ef5c8",
    ZEROS: "81ea7205d11d4aef08f6826823d78c2089c2a0a0a5ef585c82398881259e4d6a",
}
STATES, FIXED = 19, 7
ANCHOR = Q(FIXED, STATES)
RADIUS = 1 - ANCHOR
TRANSPOSE = ((1, 0, 2), (2, 1, 0), (0, 2, 1))


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def load(name):
    raw = (ROOT / name).read_bytes()
    require(sha256(raw).hexdigest() == INPUTS[name], f"SHA-256: {name}")
    return json.loads(raw)


def permute(point, order):
    return tuple(point[i] for i in order)


def shell_certificate():
    representatives = [
        h for h in combinations_with_replacement(range(isqrt(867) + 1), 3)
        if sum(value**2 for value in h) == 867
    ]
    orbits = [set(permutations(h)) for h in representatives]
    states = set.union(*orbits)
    fixed_sets = [{h for h in states if permute(h, p) == h} for p in TRANSPOSE]
    require(sorted(map(len, orbits)) == [1, 3, 3, 6, 6], "five S3 orbits")
    require(len(states) == STATES and len(set.union(*fixed_sets)) == FIXED,
            "nineteen states, seven in the union of transposition fixed sets")
    require([len(s) for s in fixed_sets] == [3, 3, 3]
            and all(a & b == {(17, 17, 17)} for a, b in combinations(fixed_sets, 2)),
            "each pair of distinct transpositions has only the pole in common")
    cycles = {min(h, h[1:] + h[:1], h[2:] + h[:2]) for h in states}
    require(len(cycles) == 7, "seven C3 orbits")
    tensor = []
    for copies in (1, 2, 3):
        count = 3 * 3**copies - 2
        free_orbits = Q(STATES**copies - count, 6)
        require(free_orbits.denominator == 1, "free S3 orbits have six states")
        tensor.append({"copies": copies, "forced_anchor_states": count,
                       "anchor_mass_floor": Q(count, STATES**copies),
                       "free_six_state_orbits": int(free_orbits)})
    return {
        "S3_orbit_representatives_and_sizes": [
            [h, len(orbit)] for h, orbit in zip(representatives, orbits, strict=True)
        ],
        "transposition_fixed_sets": [sorted(s) for s in fixed_sets],
        "C3_orbit_representatives": sorted(cycles),
        "diagonal_tensor": tensor,
        "mixture_of_uniform_single_shells_floor": ANCHOR,
    }


def rectangle(row, scale):
    return tuple(tuple(Q(v, scale) for v in row[key]) for key in ("Re_C", "Im_C"))


def sqrt_bounds(value):
    scale = 10**18
    n = isqrt(floor(value * scale**2))
    return Q(n, scale), Q(n + 1, scale)


def alpha(x, y):
    return (1 - x*x - y*y) / (2 * (1 - x))


def certify_rectangle(box):
    (xl, xh), (yl, yh) = box
    require(xl <= xh < 0 and yl <= yh < 0, "southwest rectangle")
    require(xl*xl + yl*yl < 1 and -yl < 1 - xh, "unit disk and increasing alpha")
    alpha_lo, alpha_hi = alpha(xl, yl), alpha(xh, yh)
    require(0 < alpha_lo <= alpha_hi < ANCHOR, "strict anchor mass obstruction")

    # The northeast corner minimizes the squared distance to the disk center.
    wx, wy = xh - ANCHOR, yh
    near_sq = wx*wx + wy*wy
    far_sq = (xl - ANCHOR)**2 + yl**2
    require(near_sq > RADIUS**2, "strict integer/rational disk separation")
    near_lo, near_hi = sqrt_bounds(near_sq)
    _, far_hi = sqrt_bounds(far_sq)
    support_upper = RADIUS * near_hi
    require(support_upper < near_sq, "rational gap in supporting direction")
    # For any target w·(C-anchor) >= near_sq. The disk has w·(C-anchor) <= R||w||.
    cutoff = (support_upper + near_sq) / 2

    reassign = tuple(FIXED - STATES*a for a in (alpha_hi, alpha_lo))
    delete = tuple((FIXED - STATES*a)/(1 - a) for a in (alpha_hi, alpha_lo))
    return {
        "rectangle": box,
        "alpha_max_exact_rectangle_range": (alpha_lo, alpha_hi),
        "anchor_mass_reduction_range": (ANCHOR - alpha_hi, ANCHOR - alpha_lo),
        "minimum_reassign_if_19_retained_range": tuple(map(ceil, reassign)),
        "minimum_delete_and_renormalize_range": tuple(map(ceil, delete)),
        "min_squared_distance_from_anchor_center": near_sq,
        "max_squared_distance_from_anchor_center": far_sq,
        "distance_from_disk_enclosure": (near_lo - RADIUS, far_hi - RADIUS),
        "separator": {"normal": (wx, wy), "cutoff_relative_to_center": cutoff,
                      "disk_projection_upper": support_upper,
                      "rectangle_projection_min": near_sq},
    }


def value_range(boxes, axis):
    values = [box[axis] for box in boxes]
    return min(lo for lo, _ in values), max(hi for _, hi in values)


def weighted_box(phases, weights):
    require(sum(weights.values()) == 1 and all(v >= 0 for v in weights.values()),
            "phase weights form a probability")
    return tuple(tuple(sum(weight * phases[j][axis][side] for j, weight in weights.items())
                       for side in (0, 1)) for axis in (0, 1))


def add_weight(weights, offset, weight):
    weights[offset] = weights.get(offset, Q(0)) + weight


def local_certificate(row, scale, target):
    n = row["ordinal"]
    require(row["full_strip_counts"] == [n-10, n+9], "full-strip counts from replay")
    phases = {}
    for zero in row["zeros"]:
        j = zero["offset"]
        if abs(j) <= 3:
            require(zero["ordinal"] == n + j and j not in phases, "indexed phase")
            phases[j] = tuple(tuple(Q(v, scale) for v in axis) for axis in zero["phase"])
    require(sorted(phases) == list(range(-3, 4)) and phases[0] == ((1, 1), (0, 0)),
            "seven consecutive phases with exact unit anchor")

    bijections = {
        j: weighted_box(phases, {k: Q(1 if k == j else 3, STATES) for k in phases})
        for j in sorted(phases)
    }
    sign_points = []
    for a, b in combinations_with_replacement(range(4), 2):
        weights = {0: ANCHOR}
        for j in (a, -a, b, -b):
            add_weight(weights, j, Q(3, STATES))
        sign_points.append({"radii": (a, b), "C": weighted_box(phases, weights)})

    pair_boxes = {0: phases[0]}
    for j in range(1, 4):
        pair_boxes[j] = weighted_box(phases, {j: Q(1, 2), -j: Q(1, 2)})

    sign_y = value_range([entry["C"] for entry in sign_points], 1)
    bijection_y = value_range(bijections.values(), 1)
    reflection_y = value_range(pair_boxes.values(), 1)
    target_y = target[1]
    require(all(interval[0] > target_y[1] for interval in
                (sign_y, bijection_y, reflection_y)), "three strict signed-imaginary separations")

    positive = row["whole_compatible_box"]
    require(positive["counts"]["unresolved"] == 0 and
            all(lo > 0 for lo, _ in positive["all_seven_triangle_weights_after_correction"]),
            "positive seven-phase comparison certificate")
    return {
        "phases": dict(sorted(phases.items())),
        "C3_bijection_by_singleton_offset": bijections,
        "C3_bijection_imaginary_enclosure": bijection_y,
        "S3_sign_law_cases": sign_points,
        "S3_sign_law_imaginary_enclosure": sign_y,
        "pair_means_by_radius": pair_boxes,
        "all_symmetric_weights_imaginary_enclosure": reflection_y,
        "all_symmetric_weights_imaginary_gap_lower": reflection_y[0] - target_y[1],
        "positive_seven_phase_anchor_weight": Q(positive["all_seven_other_weight_each"]),
    }


def case_key(row):
    return row["ordinal"], row["p"], row["q"]


def encode(value):
    if isinstance(value, Q):
        return str(value)
    raise TypeError(f"cannot encode {type(value)}")


def main():
    ckm, window = load(CKM), load(ZEROS)
    for key in ("angle_box_closed", "rho"):
        require(ckm[key] == window[key], f"same CKM inputs: {key}")
    shell = shell_certificate()
    local_cases = {case_key(row): row for row in window["results"]}
    results = []
    for row in ckm["results"]:
        n, p, q = case_key(row)
        require(sum(Q(v, 2**int(k)) for k, v in row["terminal_depth_counts"].items()) == 1,
                "original complete closed free-coordinate cover")
        full = rectangle(row["all_compatible"], ckm["bounds_denominator"])
        witness = rectangle(row["witness"]["measurements"], ckm["bounds_denominator"])
        require(all(lo <= a <= b <= hi for (lo, hi), (a, b) in zip(full, witness, strict=True)),
                "published witness lies in published rectangle")
        entry = {"ordinal": n, "p": p, "q": q, "whole_rectangle": certify_rectangle(full),
                 "fixed_witness": certify_rectangle(witness)}
        alpha_lo, alpha_hi = entry["whole_rectangle"]["alpha_max_exact_rectangle_range"]
        two_copy_floor = shell["diagonal_tensor"][1]["anchor_mass_floor"]
        require(two_copy_floor < alpha_lo, "two-copy forced anchor mass below whole-box alpha")
        if n == 1:
            entry["first_zero_control"] = {
                "exact_C_under_sign_law": [1, 0],
                "minimum_equivariance_violators_at_19_from_n_plus_offset_positive_range":
                    [ceil(STATES * (1 - a)) for a in (alpha_hi, alpha_lo)],
            }
        else:
            indexed = local_cases.pop(case_key(row))
            require(indexed["published_anchor_dyadic_bounds"] == row["zero"]["height"],
                    "matching CKM and finite-window anchor height")
            entry["radius_three"] = local_certificate(indexed, window["bounds_denominator"], full)
        results.append(entry)
    require(not local_cases and len(results) == 3, "all three published cases")
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "pinned_sha256": INPUTS,
        "angle_box_closed": ckm["angle_box_closed"],
        "rho": ckm["rho"],
        "shell": shell,
        "disk_center": ANCHOR,
        "disk_radius": RADIUS,
        "cases": results,
    }, default=encode, indent=2))


if __name__ == "__main__":
    main()
