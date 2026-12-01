"""Replay exact torus inradii and rational bounds with real double-clock exclusions."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import groupby, pairwise, product
import json
from pathlib import Path
import runpy


SOURCE = Path(__file__).with_name("ch39-actual-phase-covering-radius.py")
SOURCE_SHA = "46730332b4be9661e943b3916deb2dbc54fde39e1aa9c5ccaae2647154b7f3a6"
CENTERS_SHA = "af58abaa2efe5a9048d04912e24e22560a4aa1c9f949ccac8a52fe8b4bc71741"
DEPTH3_SHA = "e378ecff967ba74329ca95277b8393a012e8627a25a1c99444332f6d9a2c62b4"
PERIOD = 1 << 96
RECTANGLE_GRID = 32768


def area(boxes):
    return sum((right - left) * (top - bottom) for left, right, bottom, top in boxes)


def complement_cells(boxes, period):
    """Closures of open arrangement cells outside the rectangle union."""
    cuts = sorted({0, period} | {x for left, right, _, _ in boxes for x in (left, right)})
    cells = []
    for left, right in pairwise(cuts):
        height = 0
        spans = sorted((bottom, top) for a, b, bottom, top in boxes if a <= left and right <= b)
        for bottom, top in spans:
            if height < bottom:
                cells.append((left, right, height, bottom))
            height = max(height, top)
        if height < period:
            cells.append((left, right, height, period))
    return cells


def periodic_copies(boxes, period):
    return [(a + dx, b + dx, c + dy, d + dy)
            for dx, dy in product((-period, 0, period), repeat=2)
            for a, b, c, d in boxes]


def near(box, candidates, radius):
    a, b, c, d = box
    return [(left, right, bottom, top) for left, right, bottom, top in candidates
            if a - radius <= right and left <= b + radius
            and c - radius <= top and bottom <= d + radius]


def uncovered(box, obstacles, radius, range_tree):
    """Return the doubled-tick midpoint of a gap, or a closed-cover sweep count."""
    left, right, bottom, top = box
    events = [(left, 0, bottom, bottom), (right, 0, bottom, bottom)]
    heights = {bottom, top}
    for a, b, c, d in obstacles:
        x0, x1 = max(left, a - radius), min(right, b + radius)
        y0, y1 = max(bottom, c - radius), min(top, d + radius)
        if x0 < x1 and y0 < y1:
            heights.update((y0, y1))
            events.extend(((x0, 1, y0, y1), (x1, -1, y0, y1)))
    heights = sorted(heights)
    rank = {y: i for i, y in enumerate(heights)}
    tree = range_tree(len(heights) - 1)
    previous, strips = left, 0
    for x, group in groupby(sorted(events), key=lambda event: event[0]):
        if previous < x:
            strips += 1
            if tree.minimum[1] == 0:
                i = tree.empty_leaf()
                return (previous + x, heights[i] + heights[i + 1]), strips
        for _, change, lo, hi in group:
            if change:
                tree.add(rank[lo], rank[hi], change, 1, 0, tree.size)
        previous = x
    assert previous == right and tree.minimum[1] == 0
    return None, strips


def box_distance(witness, copies):
    """Distance from a doubled-tick center to the periodic closed complement."""
    x, y = witness
    return min(max(2 * a - x, x - 2 * b, 2 * c - y, y - 2 * d, 0)
               for a, b, c, d in copies)


def snap_center(witness):
    quarter_grid = 2 * PERIOD // (4 * RECTANGLE_GRID)
    return tuple((value + quarter_grid // 2) // quarter_grid * quarter_grid for value in witness)


def search(sweeps, ceiling, range_tree):
    """Find consecutive integer radii with a gap and with closed coverage."""
    best, witness = 0, None
    for box, obstacles in sweeps:
        gap, _ = uncovered(box, obstacles, best, range_tree)
        if gap is None:
            continue
        lo, hi = best, ceiling
        assert uncovered(box, obstacles, hi, range_tree)[0] is None
        while hi - lo > 1:
            mid = (lo + hi) // 2
            current_gap, _ = uncovered(box, obstacles, mid, range_tree)
            if current_gap is None:
                hi = mid
            else:
                lo, gap = mid, current_gap
        best, witness = hi, gap
    assert witness is not None
    return best, witness


def verify_cover(sweeps, radius, range_tree):
    strips = 0
    for box, obstacles in sweeps:
        gap, count = uncovered(box, obstacles, radius, range_tree)
        assert gap is None, (box, radius, gap)
        strips += count
    return strips


def certify_exact_joint(boxes, copies, clocks, index, error, radius, center, source):
    """Try a geometric-radius witness with the worst allowed clock displacement."""
    center = snap_center(center)
    point_distance, nearest = source["witness_distance"](center, clocks)
    if box_distance(center, copies) != 2 * radius or point_distance - 2 * error <= 2 * radius:
        return {}

    strips = 0
    point_radius = radius - error
    for box in boxes:
        padded = [(a - radius, b + radius, c - radius, d + radius)
                  for a, b, c, d in near(box, copies, radius)]
        padded.extend((x - point_radius, x + point_radius, y - point_radius, y + point_radius)
                      for x, y in index.near(box, point_radius))
        gap, count = uncovered(box, padded, 0, source["MinimumCover"])
        if gap is not None:
            return {}
        strips += count
    return {
        "exact_inradius": 2 * radius,
        "exact_open_square_center": center,
        "exact_center_nominal_point_distance": point_distance,
        "exact_center_nominal_nearest_indices": nearest,
        "robustly_covered_open_strips": strips,
    }


def certify(boxes, clocks, index, error, source):
    complement = complement_cells(boxes, PERIOD)
    assert area(boxes) + area(complement) == PERIOD**2
    copies = periodic_copies(complement, PERIOD)
    range_tree = source["MinimumCover"]

    ceiling = PERIOD // 8
    geometry = [(box, near(box, copies, ceiling)) for box in boxes]
    inradius, geometry_center = search(geometry, ceiling, range_tree)
    # A near-maximal gap can be clipped by a candidate rectangle's shared edge.
    geometry_center = snap_center(geometry_center)
    assert box_distance(geometry_center, copies) == 2 * inradius, (inradius, geometry_center)
    geometry_strips = verify_cover(geometry, inradius, range_tree)

    joint = []
    point_visits = 0
    for box, _ in geometry:
        points = [(x, x, y, y) for x, y in index.near(box, inradius)]
        joint.append((box, near(box, copies, inradius) + points))
        point_visits += len(points)
    nominal, joint_center = search(joint, inradius, range_tree)
    joint_strips = verify_cover(joint, nominal, range_tree)

    geometry_distance = box_distance(joint_center, copies)
    point_distance, nearest = source["witness_distance"](joint_center, clocks)
    assert 2 * (nominal - 1) < min(geometry_distance, point_distance) <= 2 * nominal
    lower = min(geometry_distance, point_distance - 2 * error) - 1
    upper = min(2 * inradius, 2 * (nominal + error)) + 1
    assert 0 < lower < upper
    assert all(0 <= value <= 2 * PERIOD for value in (*geometry_center, *joint_center))
    return {
        "rectangles": len(boxes),
        "area": str(Fraction(area(boxes), PERIOD**2)),
        "complement_cells": len(complement),
        "geometry": {
            "exact_inradius": 2 * inradius,
            "witness_center": geometry_center,
            "covered_open_strips": geometry_strips,
        },
        "joint": {
            "strict_lower": lower,
            "strict_upper": upper,
            "nominal_closed_cover_radius": 2 * nominal,
            "witness_center": joint_center,
            "witness_closed_square_radius": lower,
            "witness_complement_distance": geometry_distance,
            "witness_nominal_point_distance": point_distance,
            "witness_nominal_nearest_indices": nearest,
            "covered_open_strips": joint_strips,
            "periodic_point_visits_at_geometry_radius": point_visits,
            **certify_exact_joint(boxes, copies, clocks, index, error, nominal, joint_center, source),
        },
    }


def restore_depth3(path, refined, original, pinned):
    _, *records, summary = map(json.loads, pinned(path, DEPTH3_SHA).splitlines())
    assert summary["coordinate_denominator"] == 8192 and len(records) == summary["boxes"] == 3755
    scale = PERIOD // 8192
    leaves = [(i * scale, (i + side) * scale, j * scale, (j + side) * scale)
              for i, j, side, label, _, _ in (row["box"] for row in records) if label == 2]
    assert len(leaves) == 1420
    reflected = [(PERIOD - b, PERIOD - a, PERIOD - d, PERIOD - c) for a, b, c, d in leaves]
    restored = leaves + reflected
    assert Fraction(area(restored), PERIOD**2) == Fraction(11161, 33554432)
    assert all(any(c <= a < b <= d and g <= e < f <= h for c, d, g, h in original)
               for a, b, e, f in restored)
    return refined + restored


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--heights", type=Path, default=SOURCE.with_name("ch39-prime-two-zero-heights.u96be"))
    parser.add_argument("--extension", type=Path, help="pinned extension, otherwise reconstruct with Arb")
    parser.add_argument("--cover", type=Path, required=True, help="pinned 862-cell gauge cover JSONL")
    parser.add_argument("--refined-cover", type=Path, required=True, help="pinned 494-rectangle JSONL")
    parser.add_argument("--depth3", type=Path, help="pinned depth-three mask, used to restore all its net-two leaves")
    args = parser.parse_args()

    assert sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_SHA
    source = runpy.run_path(str(SOURCE))
    assert source["PERIOD"] == PERIOD
    clocks, error, slopes = source["clock_centers"](args.heights, args.extension)
    packed = b"".join(value.to_bytes(12, "big") for point in clocks for value in point)
    centers_digest = sha256(packed).hexdigest()
    assert (len(clocks), error, centers_digest) == (77152, 2441, CENTERS_SHA)
    index = source["PeriodicCenters"](clocks)
    original = source["original_boxes"](args.cover)
    refined = source["refined_boxes"](args.refined_cover)
    domains = {"joint_494_rectangles": refined, "gauge_862_cells": original}
    if args.depth3 is not None:
        domains["joint_with_depth3_restored"] = restore_depth3(args.depth3, refined, original, source["pinned"])
    print(json.dumps({
        "denominator": 2 * PERIOD,
        "clock_count": len(clocks),
        "point_error": 2 * error,
        "center_sha256": centers_digest,
        "slope_floors_at_2_to_144": slopes,
        "covers": {name: certify(boxes, clocks, index, error, source) for name, boxes in domains.items()},
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
