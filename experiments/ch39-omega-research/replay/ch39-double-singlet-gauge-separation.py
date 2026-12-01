"""Exact zero-number densities for the published magnetic boxes outside the gauge cover."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


GRID = 128
SOURCE_GRID = 1024
SOURCE_CELL = SOURCE_GRID // GRID
TICKS = 196608
CELL_TICKS = TICKS // GRID
BOX = (72183, 72201, 166135, 166153)
COVER_SHA256 = "b1c27ece9fad151e1bdfe71785e17838d16aa15542c6b7d114ca99fddd7a1bf9"
DOUBLE_SHA256 = "7a953b807276314cc44ceb29de343f5a5c6c0227e3fca120ae3fc5287cc63a10"
REPRESENTATIVES_SHA256 = "26c239a3a3b8b7a2defbafc3b3eed2a925a42fd2589339b68cc425855d6fe26a"

# Exact projection of the fixed cover output, for replay from the ZIP alone.
# Each key is a first-axis cell index. Each (a, b) lists second-axis indices a through b-1.
REPRESENTATIVE_RUNS = {
    0: ((0, 6), (30, 34), (57, 71), (94, 98), (122, 128)),
    1: ((0, 7), (30, 34), (58, 72), (94, 98), (122, 128)),
    2: ((0, 7), (59, 72), (123, 128)),
    3: ((0, 7), (59, 72), (124, 128)),
    4: ((0, 7), (60, 72), (125, 128)),
    5: ((0, 7), (62, 72), (126, 128)),
    6: ((0, 6), (63, 71)),
    7: ((65, 70),),
    29: ((93, 97),),
    30: ((0, 2), (30, 34), (62, 65), (93, 98), (126, 128)),
    31: ((0, 2), (30, 34), (62, 66), (93, 99), (126, 128)),
    32: ((0, 2), (30, 35), (62, 66), (93, 99), (126, 128)),
    33: ((0, 2), (30, 35), (63, 66), (94, 99), (126, 128)),
    34: ((32, 34), (95, 99)),
    56: ((122, 127),),
    57: ((0, 1), (58, 63), (121, 128)),
    58: ((0, 2), (57, 65), (120, 128)),
    59: ((0, 4), (57, 67), (120, 128)),
    60: ((0, 5), (57, 68), (120, 128)),
    61: ((0, 5), (57, 69), (120, 128)),
    62: ((0, 6), (30, 33), (57, 69), (94, 97), (120, 128)),
    63: ((0, 7), (30, 34), (58, 70), (94, 98), (121, 128)),
}


def source_tile(cell):
    i, j = cell
    return i * SOURCE_CELL, j * SOURCE_CELL, SOURCE_CELL


def reflect_box(box):
    x0, x1, y0, y1 = box
    return TICKS - x1, TICKS - x0, TICKS - y1, TICKS - y0


def checked_lines(path, digest):
    raw = path.read_bytes()
    actual = sha256(raw).hexdigest()
    if actual != digest:
        raise ValueError(f"{path}: expected SHA-256 {digest}, got {actual}")
    return raw.splitlines()


def verify_sources(cover_path, double_path, representatives, boxes):
    cover = json.loads(checked_lines(cover_path, COVER_SHA256)[-1])
    assert cover["schema"] == "ch39-all-strength-feedback-cover-v1"
    slab, = cover["slabs"]
    assert slab["strength"] == ["0", "1"] and slab["grid"] == SOURCE_GRID
    assert cover["target_area_upper_all_strengths"] == "431/8192"
    assert sorted(map(tuple, slab["target_partition"]["remaining"])) == representatives

    _, witness_line, _, _ = checked_lines(double_path, DOUBLE_SHA256)
    witness = json.loads(witness_line)
    assert witness["coordinate_denominator"] == TICKS
    assert tuple(map(tuple, witness["witness_boxes"])) == boxes
    assert [(row["power"], row["index"]) for row in witness["magnetic_contracts"]] == [
        (1, 3), (2, 3), (3, 0)
    ]
    assert all(Fraction(row["wilson_gap_lower"]) > 0 for row in witness["magnetic_contracts"])


def interval_gap(a, b, c, d):
    return min(max(0, a - d - shift, c + shift - b) for shift in (-TICKS, 0, TICKS))


def distance_to_cover(box, cells):
    x0, x1, y0, y1 = box
    gaps = {
        (i, j): (
            interval_gap(x0, x1, i * CELL_TICKS, (i + 1) * CELL_TICKS),
            interval_gap(y0, y1, j * CELL_TICKS, (j + 1) * CELL_TICKS),
        )
        for i, j in sorted(cells)
    }
    distance = min(map(max, gaps.values()))
    closest = [cell for cell, pair in gaps.items() if max(pair) == distance]
    return distance, closest, [gaps[cell] for cell in closest]


def extra_preimages(i, r, u):
    """Excess over q for any image phase in the open grid interval u."""
    return ((i + 1) * r - u - 1) // GRID - (i * r - u - 1) // GRID


def fiber_coefficients(cells, u, v, r):
    pairs = [(extra_preimages(i, r, u), extra_preimages(j, r, v)) for i, j in cells]
    assert all(a in (0, 1) and b in (0, 1) for a, b in pairs)
    return sum(a + b for a, b in pairs), sum(a * b for a, b in pairs)


def preimage_overlap_lengths(lo, hi, m):
    """Compute axis lengths in units of 1/(TICKS*m) by intersecting lifted intervals."""
    step = CELL_TICKS * m
    lengths = []
    for i in range(GRID):
        left, right = i * step, (i + 1) * step
        first = (left - hi) // TICKS + 1
        last = (right - lo - 1) // TICKS
        lengths.append(sum(
            min(right, hi + k * TICKS) - max(left, lo + k * TICKS)
            for k in range(first, last + 1)
        ))
    return lengths


def preimage_overlap_area(box, m, cells):
    x0, x1, y0, y1 = box
    x = preimage_overlap_lengths(x0, x1, m)
    y = preimage_overlap_lengths(y0, y1, m)
    return sum(x[i] * y[j] for i, j in cells)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cover", type=Path, help="fixed all-strength cover output")
    parser.add_argument("--double", type=Path, help="fixed double-singlet certificate output")
    parser.add_argument("--h", type=int, action="append", help="nonzero winding (repeatable)")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run without -O to retain the certificate checks")
    if (args.cover is None) != (args.double is None):
        parser.error("--cover and --double must be supplied together")
    if args.h and 0 in args.h:
        parser.error("each --h must be nonzero")

    representatives = {
        (i, j) for i, runs in REPRESENTATIVE_RUNS.items() for lo, hi in runs for j in range(lo, hi)
    }
    tiles = sorted(map(source_tile, representatives))
    assert len(tiles) == 431
    assert sha256(json.dumps(tiles, separators=(",", ":")).encode()).hexdigest() == REPRESENTATIVES_SHA256
    cells = representatives | {(GRID - 1 - i, GRID - 1 - j) for i, j in representatives}
    assert len(cells) == 2 * len(tiles)
    boxes = BOX, reflect_box(BOX)
    if args.cover is not None:
        try:
            verify_sources(args.cover, args.double, tiles, boxes)
        except (OSError, ValueError) as exc:
            parser.error(str(exc))

    distance, closest, gaps = distance_to_cover(BOX, cells)
    assert distance == 18167 and closest == [(58, 120)] and closest[0] in representatives
    assert gaps == [(16887, 18167)]
    reflected_distance, reflected_closest, _ = distance_to_cover(boxes[1], cells)
    assert reflected_distance == distance and reflected_closest == [(69, 7)]

    x0, x1, y0, y1 = BOX
    u0, u1 = x0 // CELL_TICKS, x1 // CELL_TICKS
    v = y0 // CELL_TICKS
    split = u1 * CELL_TICKS
    assert u1 == u0 + 1 and x0 + x1 == 2 * split
    assert x0 < split < x1 and x0 % CELL_TICKS and x1 % CELL_TICKS
    assert v * CELL_TICKS < y0 < y1 < (v + 1) * CELL_TICKS
    box_area_ticks = (x1 - x0) * (y1 - y0)
    box_union_area = Fraction(2 * box_area_ticks, TICKS**2)
    assert box_union_area == Fraction(9, 536870912)

    # P_r(q) counts lifts in G in the two equal-area halves of B.
    quadratic = 2 * len(cells)
    coefficients = []
    for r in range(GRID):
        left = fiber_coefficients(cells, u0, v, r)
        right = fiber_coefficients(cells, u1, v, r)
        coefficients.append(tuple(a + b for a, b in zip(left, right)))

    # 2*(128*q+r)^2 - 9*P_r(q) has nonnegative coefficients.
    margin_quadratic = 2 * GRID**2 - 9 * quadratic
    margin_linear = [4 * GRID * r - 9 * linear for r, (linear, _) in enumerate(coefficients)]
    margin_constant = [2 * r**2 - 9 * constant for r, (_, constant) in enumerate(coefficients)]
    assert margin_quadratic == 17252
    assert margin_linear[0] == 0 and min(margin_linear[1:]) == 512
    assert min(margin_constant) == 0
    assert [r for r, margin in enumerate(margin_constant) if margin == 0] == [0, 3]
    assert min(margin for margin in margin_constant if margin > 0) == 2

    # Three positive m values in every residue class cross-check the quadratic.
    for m in range(1, 3 * GRID + 1):
        q, r = divmod(m, GRID)
        linear, constant = coefficients[r]
        count = quadratic * q * q + linear * q + constant
        for box in boxes:
            assert 2 * preimage_overlap_area(box, m, cells) == box_area_ticks * count, (m, box)

    limit = box_union_area * (1 - Fraction(len(cells), GRID**2))
    minimum = box_union_area * Fraction(8, 9)
    rows = []
    for h in args.h or [1, 2, 3, 5, 10, 128]:
        m = abs(h)
        q, r = divmod(m, GRID)
        linear, constant = coefficients[r]
        inside = Fraction(quadratic * q * q + linear * q + constant, 2 * m * m)
        rows.append({
            "h": h, "conditional_inside": str(inside),
            "number_density_outside": str(box_union_area * (1 - inside)),
        })

    result = {
        "input_sha256": {"cover": COVER_SHA256, "double": DOUBLE_SHA256},
        "full_inputs_checked": args.cover is not None,
        "representative_tiles_sha256": REPRESENTATIVES_SHA256,
        "gauge_cover": {"representatives": len(tiles), "full_cells": len(cells),
                        "area": str(Fraction(len(cells), GRID**2))},
        "box_endpoint_denominator": TICKS,
        "boxes": boxes,
        "box_union_density": str(box_union_area),
        "h1_distance": {"turns": str(Fraction(distance, TICKS)),
                        "closest_representative": source_tile(closest[0]),
                        "axis_gaps_in_ticks": gaps[0]},
        "fiber_polynomials": {"quadratic": quadratic,
                              "linear_constant_by_residue": coefficients},
        "sharpness": {"margin_quadratic": margin_quadratic,
                      "min_linear_for_positive_residue": min(margin_linear[1:]),
                      "zero_constant_residues": [0, 3],
                      "min_positive_constant": min(v for v in margin_constant if v > 0),
                      "conditional_outside_min": "8/9",
                      "density_min": str(minimum), "attaining_h": [-3, 3]},
        "number_density_at_multiples_of_128_and_limit": str(limit),
        "direct_area_checked_m": [1, 3 * GRID],
        "requested_densities": rows,
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
