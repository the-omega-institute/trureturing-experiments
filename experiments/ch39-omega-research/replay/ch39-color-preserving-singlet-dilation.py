"""Replay the weak-singlet obstruction on the frozen closed target domains."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
BASE = 1024
TICKS = 10**12
SOURCES = {
    "ch39-newton-remainder-magnetic.py":
        "c2c79b17f2c0aa5e5075a9ce63814624d9288a1bdfb5af3a6e20e3b40482765c",
    "ch39-complete-height-magnetic-box-census.py":
        "fed56d1e9fa5340e0cd680fff4939d8827736d1abf91797c07ad994009a1c0f9",
    "ch39-free-reference-real-zero-candidates.py":
        "4ec4bc044d4617e66412498c8dea3b44b04304764ae1656ef3b3114891319d34",
}
HIGH_GUARDS = {
    89706: (1140766285607, 3),
    897428: (9123941984651, 0),
    1117804: (11148924823945, 3),
    1558711: (15111670643967, 3),
}


def source(name):
    path = ROOT / name
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], path
    return run_path(str(path))


def emit(record):
    print(json.dumps(record, sort_keys=True, separators=(",", ":")), flush=True)


def double_rectangle(sides, denominator):
    """Endpoints in BASE units, using one integral lift on each entire side."""
    result = []
    for lo, hi in sides:
        wraps = 2 * lo // denominator
        start = 2 * lo - wraps * denominator
        stop = 2 * hi - wraps * denominator
        assert 0 <= start < stop <= denominator, (sides, denominator)
        result.append((Fraction(BASE * start, denominator), Fraction(BASE * stop, denominator)))
    return tuple(result)


def enclosed(inner, outer):
    return all(a <= c <= d <= b for (a, b), (c, d) in zip(outer, inner, strict=True))


def positive_overlap(left, right):
    return all(max(a, c) < min(b, d)
               for (a, b), (c, d) in zip(left, right, strict=True))


def area(rectangle):
    (a, b), (c, d) = rectangle
    return (b - a) * (d - c)


def cell_rectangle(i, j):
    return ((i, i + 1), (j, j + 1))


def reflect(rectangle):
    return tuple((BASE - hi, BASE - lo) for lo, hi in rectangle)


def check_box(kernel, rectangle):
    (a, b), (c, d) = rectangle
    return kernel.certificate((a, c, b - a, d - c))


def split_side(bounds):
    lo, hi = bounds
    mid = (lo + hi) / 2
    return (lo, mid), (mid, hi)


def norm_cover(kernel, rectangle, depth, certificate):
    if certificate is not None and certificate[2] == "norm":
        index, ticks, _ = certificate
        assert index == 0 and ticks > 0, (rectangle, certificate)
        return [(rectangle, ticks)]
    assert depth < 6, ("uncertified rectangle", rectangle, certificate)
    leaves = []
    for child in product(*(split_side(side) for side in rectangle)):
        leaves.extend(norm_cover(kernel, child, depth + 1, check_box(kernel, child)))
    return leaves


def record_box(rectangle, schur_ticks):
    schur = Fraction(schur_ticks, TICKS)
    wilson = 1 / (10 + 100 * (20 + 400 / schur))
    return {"image_in_1024_units": [[str(v) for v in side] for side in rectangle],
            "index": 0, "schur_gap_lower_ticks_e12": schur_ticks,
            "full_wilson_gap_lower": str(wilson)}


def geometry(old, census, newton_path, cover_path):
    reps = old["inputs"](newton_path)
    cells = reps | {(BASE - i - 1, BASE - j - 1) for i, j in reps}
    source_envelope = tuple((min(axis), max(axis) + 1) for axis in zip(*reps))
    envelope = double_rectangle(source_envelope, BASE)
    assert envelope == ((490, 536), (490, 534))
    for i, j in cells:
        image = double_rectangle(cell_rectangle(i, j), BASE)
        assert enclosed(image, envelope) or enclosed(image, reflect(envelope))
    census["verify_cover"](cover_path)
    grid, boxes = census["FINE"], census["BOXES"]
    assert grid == 32 * BASE
    scaled_cells = [tuple((32 * lo, 32 * hi) for lo, hi in cell_rectangle(i, j))
                    for i, j in cells]
    assert all(not positive_overlap(cell, box) for cell, box in product(scaled_cells, boxes))
    closed_cell_density = Fraction(len(cells), BASE**2)
    six_box_density = Fraction(sum(map(area, boxes)), grid**2)
    assert six_box_density == Fraction(17, 67108864)
    return cells, envelope, boxes, closed_cell_density, six_box_density


def known_points(old, census, cells, boxes):
    zeros = source("ch39-free-reference-real-zero-candidates.py")
    arb = census["arb"]
    with old["ctx"].workprec(192):
        codes = zeros["frozen_codes"]()
        extra, endpoints = zeros["extension_codes"]()
        assert endpoints == [72152, 77152]
        assert sha256(b"".join(q.to_bytes(12, "big") for q in extra)).hexdigest() == (
            "845ab8056696d8f11d5fdd8d7128e34f872135925b8698263e564eb612ccf15b")
        codes.extend(extra)
        assert len(codes) == 77152
        clocks, _ = census["shell_clocks"]()
        indices = []
        for n, code in enumerate(codes, 1):
            h = zeros["height_ball"](code)
            cell = tuple(zeros["arb_cell"](h*clock*BASE, n, chord) % BASE
                         for clock, chord in zip(clocks, (724, 804), strict=True))
            if cell in cells:
                indices.append(n)
        assert len(indices) == 59 and old["digest"](indices) == (
            "c95966330fa9d6107b19dec208a703d0a63e74c06700763bdb75e174ce979a4b")
        rows = []
        for n in sorted(set(indices) | HIGH_GUARDS.keys() | {34, 38, 76291}):
            if n in HIGH_GUARDS:
                guard, _ = HIGH_GUARDS[n]
                lo, hi = arb(guard) / 2**24, arb(guard + 1) / 2**24
                assert census["integer_count"](lo) == n - 1
                assert census["integer_count"](hi) == n
                height = lo.union(hi)
            else:
                height = zeros["height_ball"](codes[n - 1])
            phases = [height * clock for clock in clocks]
            fine = tuple(int((phase * census["FINE"]).floor().unique_fmpz()) % census["FINE"]
                         for phase in phases)
            coarse = tuple(v // 32 for v in fine)
            box_ids = [i for i, box in enumerate(boxes) if enclosed(
                cell_rectangle(*fine), box)]
            if n in HIGH_GUARDS:
                assert box_ids == [HIGH_GUARDS[n][1]]
            if n in indices:
                assert coarse in cells
            rows.append({"index": n, "fine_cell": fine, "newton_cell": coarse in cells,
                         "magnetic_boxes": box_ids})
    return rows


def power_count(ratio):
    half = Fraction(1, 2)
    return len({1, 2, 3, half * (1 + ratio), half * abs(1 - ratio),
                half * abs(3 - ratio), half * (3 + ratio)})


def power_classification():
    # Twice the nonnegative doublet powers on the three open sign intervals.
    affine = (
        (0, 1, ((1, 1), (-1, 1), (-1, 3), (1, 3))),
        (1, 3, ((1, 1), (1, -1), (-1, 3), (1, 3))),
        (3, None, ((1, 1), (1, -1), (1, -3), (1, 3))),
    )
    collisions = {Fraction(0)}
    for lo, hi, forms in affine:
        forms = (*forms, (0, 2), (0, 4), (0, 6))
        for i, (slope, intercept) in enumerate(forms):
            for other_slope, other_intercept in forms[i + 1:]:
                assert (slope, intercept) != (other_slope, other_intercept)
                if slope != other_slope:
                    root = Fraction(other_intercept - intercept, slope - other_slope)
                    if lo < root and (hi is None or root < hi):
                        collisions.add(root)
    table = {str(ratio): power_count(ratio) for ratio in sorted(collisions)}
    assert table == {"0": 5, "2": 6, "5": 4, "7": 5, "9": 6}
    return {"ratio_to_distinct_abs_powers": table, "other_admissible_ratios": 7,
            "forbidden_zero_power_ratios": [1, 3], "minimum_distinct_abs_powers": 4,
            "minimizing_signed_ratios": [-5, 5], "minimizing_abs_powers_over_abs_h": [1, 2, 3, 4]}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("newton", type=Path, help="frozen Newton JSONL")
    parser.add_argument("magnetic", type=Path, help="frozen magnetic-cover JSONL")
    args = parser.parse_args()
    old = source("ch39-newton-remainder-magnetic.py")
    census = source("ch39-complete-height-magnetic-box-census.py")
    cells, envelope, boxes, p_cells, p_six = geometry(old, census, args.newton, args.magnetic)
    old["ctx"].prec, old["ctx"].threads = 128, 1
    kernel = old["Kernel"](old["prepare"]())
    parent = check_box(kernel, envelope)
    leaves = norm_cover(kernel, envelope, 0, parent)
    assert sum(area(box) for box, _ in leaves) == area(envelope)
    assert all(enclosed(box, envelope) for box, _ in leaves)
    for box, ticks in leaves:
        emit({"newton_envelope_leaf": record_box(box, ticks)})
    six = []
    for n, box in enumerate(boxes):
        image = double_rectangle(box, census["FINE"])
        result = check_box(kernel, image)
        assert result is not None, (n, image)
        index, ticks, method = result
        assert index == 0 and method == "norm" and ticks > 0
        six.append(ticks)
        emit({"magnetic_box": n, "source_in_32768_units": box, **record_box(image, ticks)})
    actual = known_points(old, census, cells, boxes)
    for row in actual:
        emit({"actual_point_h1": row})
    combined = p_cells + p_six
    emit({"closed_newton_cells": len(cells), "closed_magnetic_boxes": len(boxes),
          "raw_parent_certificate": parent, "newton_envelope_leaves": len(leaves),
          "newton_minimum": record_box(envelope, min(ticks for _, ticks in leaves)),
          "six_box_minimum_schur_ticks_e12": min(six),
          "density_newton": str(p_cells), "density_six": str(p_six),
          "density_union": str(combined), "eventual_prefix_rate_lower_bound": str(combined / 2),
          "actual_points_in_newton": sum(row["newton_cell"] for row in actual),
          "actual_points_in_magnetic_boxes": sum(bool(row["magnetic_boxes"]) for row in actual),
          "actual_points_checked": len(actual), "power_classification": power_classification()})


if __name__ == "__main__":
    main()
