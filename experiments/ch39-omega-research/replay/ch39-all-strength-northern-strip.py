"""Replay the full-strength joint exclusion on the twelve northern-strip cells."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import runpy
import sys


ROOT = Path(__file__).resolve().parent
DIAGONAL = "ch39-all-strength-diagonal-sixteen.py"
DIAGONAL_SHA = "7a7c09f3dec8c6cefc2ed270d212c312a544c1d0b7a3bcd01a431920aee2a3b7"
REFINER = "ch39-all-strength-refined-joint-cells.py"
TARGETS = tuple((x, y, 4) for x, y in product(range(248, 272, 4), (776, 780)))
PARAMETER_DEPTH = 3


def load(name, fingerprint):
    path = ROOT / name
    assert sha256(path.read_bytes()).hexdigest() == fingerprint, name
    return runpy.run_path(str(path))


def closed_rectangle(tile, scale):
    x, y, width = tile
    return [scale*x, scale*(x+width), scale*y, scale*(y+width)]


def intersection(a, b):
    left, right = max(a[0], b[0]), min(a[1], b[1])
    bottom, top = max(a[2], b[2]), min(a[3], b[3])
    if left <= right and bottom <= top:
        return [left, right, bottom, top]
    return None


def tile_area(rectangles):
    return sum((b-a)*(d-c) for a, b, c, d in rectangles)


def input_rows(path, diagonal, refiner):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == diagonal["INPUT_SHA"]
    report = json.loads(raw.splitlines()[-1])
    assert report["schema"] == "ch39-all-strength-refined-joint-cells-v1"
    grid, fine, ticks = (diagonal[k] for k in ("GRID", "FINE", "TICKS"))
    assert (report["angle_denominator"], report["rectangle_denominator"],
            report["parameter_denominator"]) == (grid, fine, ticks)
    assert report["strength_parts"] == 2
    assert tuple(map(Fraction, report["strength"])) == diagonal["FULL"]
    rows = report["remaining"]
    assert refiner["digest"](rows) == report["remaining_sha256"] == diagonal["GEOMETRY_SHA"]
    all_rows = {tuple(row["target"]): row for row in rows}
    assert len(all_rows) == len(rows) == 68
    scale = fine//grid
    all_rectangles = []
    for tile, row in all_rows.items():
        x, y, width = tile
        assert width == 4 and 0 <= x < x+width <= grid//2
        assert 0 <= y < y+width <= grid
        bounds = closed_rectangle(tile, scale)
        rectangles = row["target_closed_rectangles"]
        assert rectangles and all(intersection(bounds, rect) == rect and tile_area([rect]) > 0
                                  for rect in rectangles)
        all_rectangles.extend(rectangles)
    assert len(all_rectangles) == report["representative_closed_rectangles"] == 195
    for a, b in combinations(all_rectangles, 2):
        overlap = intersection(a, b)
        assert overlap is None or tile_area([overlap]) == 0
    assert Fraction(2*tile_area(all_rectangles), fine**2) == Fraction(report["target_area_upper"])

    expected = {((a, b, 64), slab) for a, b in product(range(0, grid, 64), repeat=2)
                for slab in (("0", "1/2"), ("1/2", "1"))}
    selected = {tile: all_rows[tile] for tile in TARGETS}
    for row in selected.values():
        branches = row["reference_parameter_branches"]
        assert len(branches) == len(expected)
        assert {(tuple(ref), tuple(slab)) for ref, _, slab in branches} == expected
        assert all(len(box) == 2 and all(type(lo) is type(hi) is int and lo <= hi
                                         for lo, hi in box) for _, box, _ in branches)
    assert sum(len(row["target_closed_rectangles"]) for row in selected.values()) == 15
    return report, selected


def check_target(target, rectangles, box, diagonal, gauge, magnetic):
    param_cover = diagonal["param_cover"]
    reference, strength = diagonal["REFERENCE"], diagonal["FULL"]
    scale = diagonal["FINE"]//diagonal["GRID"]
    trace = []
    pending = param_cover(gauge, target, reference, box, strength, PARAMETER_DEPTH, trace)
    result = {"kind": "target", "target": target, "parent_rectangles": rectangles,
              "parameter_trace": trace, "parameter_remainder_e12": pending,
              "children": [], "covered_rectangles": rectangles, "remaining_rectangles": []}
    if not pending:
        result["decision"] = "gauge"
        return result

    from flint import ctx

    with ctx.workprec(128):
        excluded, _ = magnetic.check(target)
    result["magnetic"] = magnetic.trace[-1]
    if excluded:
        result["decision"] = "magnetic"
        return result

    result["decision"] = "target-subdivision"
    result["covered_rectangles"] = []
    x, y, width = target
    half = width//2
    for dx, dy in product((0, half), repeat=2):
        child = (x+dx, y+dy, half)
        bounds = closed_rectangle(child, scale)
        clipped = [overlap for rect in rectangles
                   if (overlap := intersection(rect, bounds)) is not None]
        if not clipped:
            continue
        child_trace = []
        unresolved = [image for seed in pending for image in param_cover(
            gauge, child, reference, seed, strength, 0, child_trace)]
        result["children"].append(dict(target=child, rectangles=clipped,
                                       parameter_trace=child_trace, unresolved_e12=unresolved))
        key = "remaining_rectangles" if unresolved else "covered_rectangles"
        result[key].extend(clipped)

    assert tile_area(rectangles) == sum(tile_area(result[key]) for key in
                                        ("covered_rectangles", "remaining_rectangles"))
    return result


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cover", type=Path)
    args = parser.parse_args()
    diagonal = load(DIAGONAL, DIAGONAL_SHA)
    refiner = load(REFINER, diagonal["REFINER_SHA"])
    report, rows = input_rows(args.cover, diagonal, refiner)
    upstream = load(refiner["SOURCE"], refiner["SOURCE_SHA"])
    from flint import ctx

    with redirect_stdout(sys.stderr):
        gauge, pins = refiner["local_gauge"](upstream, report["source_sha256"])
        with ctx.workprec(128):
            magnetic = upstream["Magnetic"](len(rows), 0)
    emit = diagonal["emit"]
    results = []
    traces = []
    for target, row in rows.items():
        hull = refiner["parameter_hull"]([(ref, box) for ref, box, _ in
                                          row["reference_parameter_branches"]])
        result = check_target(target, row["target_closed_rectangles"], hull,
                              diagonal, gauge, magnetic)
        results.append(result)
        traces.extend(result["parameter_trace"])
        for child in result["children"]:
            traces.extend(child["parameter_trace"])
        emit(result)

    fine = diagonal["FINE"]
    remaining = [rec for rec in results if rec["remaining_rectangles"]]
    old = sum(tile_area(rec["parent_rectangles"]) for rec in results)
    cut = sum(tile_area(rec["covered_rectangles"]) for rec in results)
    left = sum(tile_area(rec["remaining_rectangles"]) for rec in remaining)
    assert old == 171008 == cut+left
    area = Fraction(2*cut, fine**2)
    parent_area = Fraction(report["target_area_upper"])
    emit({"kind": "summary", "schema": "ch39-all-strength-northern-strip-v1",
          "input_sha256": diagonal["INPUT_SHA"], "parent_geometry_sha256": diagonal["GEOMETRY_SHA"],
          "source_sha256": {DIAGONAL: DIAGONAL_SHA, REFINER: diagonal["REFINER_SHA"],
                            refiner["SOURCE"]: refiner["SOURCE_SHA"], **pins},
          "angle_denominator": diagonal["GRID"], "rectangle_denominator": fine,
          "parameter_denominator": diagonal["TICKS"], "reference": diagonal["REFERENCE"],
          "strength": list(map(str, diagonal["FULL"])), "parameter_depth": PARAMETER_DEPTH,
          "covered_targets": [rec["target"] for rec in results if rec not in remaining],
          "remaining_targets": [rec["target"] for rec in remaining],
          "parent_strip_area_both_signs": str(Fraction(2*old, fine**2)),
          "removed_area_per_sign": str(area/2), "removed_area_both_signs": str(area),
          "remaining_area_both_signs_upper": str(Fraction(2*left, fine**2)),
          "parent_target_area_upper": str(parent_area),
          "global_target_area_upper": str(parent_area-area),
          "gauge_tests": len(traces), "magnetic_tests": len(magnetic.trace),
          "minimum_gauge_gap_e12": min((rec["gap_e12"] for rec in traces
                                         if rec["output_e12"] is None), default=None),
          "minimum_inverse_alpha_lower_e12": gauge.minimum_inverse})


if __name__ == "__main__":
    main()
