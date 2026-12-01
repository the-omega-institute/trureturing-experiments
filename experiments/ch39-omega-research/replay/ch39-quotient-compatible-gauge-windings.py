"""Replay the rational boxes for a quotient-compatible winding of all gauge towers."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from itertools import product
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path

prior = import_module("ch39-positive-gauge-double-singlet-winding")

GAUGE_SHA = "eda4ed46849bf92b58a37bec26e17bcaa5b1e22780c47ed94ec1d51c33027fec"
MAGNETIC_SHA = "9514e065edbcde912623fd3e11a66c4a4af3160304b45d343dad2bb608f46a03"
DIVISORS = (1, 2, 3, 6)
REFERENCE_DENSITY = Fraction(9, 2**32)


def checked_bytes(path, expected):
    raw = path.read_bytes()
    digest = sha256(raw).hexdigest()
    if digest != expected:
        raise ValueError(f"{path}: expected SHA-256 {expected}, got {digest}")
    return raw


def read_inputs(gauge_path, magnetic_path, codes, slopes):
    gauge = json.loads(checked_bytes(gauge_path, GAUGE_SHA))
    for key, expected in (("target", prior.X), ("reference", prior.Y)):
        tower = gauge[key]
        ticks = tuple(tick for axis in tower["endpoints"] for tick in axis)
        assert prior.grid_box(ticks, tower["denominator"]) == expected
    assert gauge["contraction_upper_e12"] < 10**12
    assert all(margin > 0 for axis in gauge["strict_inward_margins_e12"] for margin in axis)

    boxes = prior.boxes24(codes, slopes)
    raw = checked_bytes(magnetic_path, MAGNETIC_SHA)
    recorded = []
    for row in map(json.loads, raw.splitlines()):
        if "boxes" in row:
            contracts = row["contracts"]
            assert [(c["power"], c["index"]) for c in contracts] == [(1, 3), (2, 3), (3, 0)]
            assert all(Fraction(c["wilson_gap_lower"]) > 0 for c in contracts)
            recorded.extend(tuple(map(Fraction, box)) for box in row["boxes"])
    assert recorded == list(map(prior.rational_box, boxes))
    return boxes


def area_ticks(h, box):
    """Area numerator of box intersect [h]^-1 X at denominator (GRID*h)^2."""
    lengths = []
    for i in (0, 2):
        lo, hi = prior.X[i:i + 2]
        start, stop = box[i:i + 2]
        lengths.append(prior.periodic_prefix(h * stop, lo, hi)
                       - prior.periodic_prefix(h * start, lo, hi))
    return lengths[0] * lengths[1]


def intersections(h, box, closed=False):
    """Independent lift calculation, with an optional boundary-only check."""
    axes = []
    for i in (0, 2):
        lo, hi = prior.X[i:i + 2]
        start, stop = box[i:i + 2]
        first = h * start - hi
        last = h * stop - lo
        if closed:
            lower, upper = -(-first // prior.GRID), last // prior.GRID
        else:
            lower, upper = first // prior.GRID + 1, -(-last // prior.GRID) - 1
        axes.append([(k, max(h * start, lo + k * prior.GRID),
                      min(h * stop, hi + k * prior.GRID))
                     for k in range(lower, upper + 1)])
    for (kx, a, b), (ky, c, d) in product(*axes):
        yield (kx, ky), (a, b, c, d)


def density(h, numerator):
    target = Fraction(numerator, (prior.GRID * h)**2)
    return {"target": str(target), "reference": str(REFERENCE_DENSITY),
            "ordered_pairs": str(target * REFERENCE_DENSITY)}


def first_and_eventual(boxes, period_threshold):
    areas = [sum(area_ticks(h, box) for box in boxes) for h in range(1, period_threshold)]
    first = next(h for h, area in enumerate(areas, 1) if area)
    assert all((next(intersections(h, box, closed=True), None) is not None)
               == (h == first and area_ticks(h, box) != 0)
               for h in range(1, first + 1) for box in boxes)
    assert (first - 1) % 6 == 0
    hits = []
    for number, box in enumerate(boxes, 1):
        for periods, rectangle in intersections(first, box):
            area = prior.size(rectangle)
            source = [str(Fraction(edge, prior.GRID * first)) for edge in rectangle]
            hits.append((number, periods, source, area))
    assert sum(hit[-1] for hit in hits) == areas[first - 1]
    last_zeros = {d: max(h for h in range(1, period_threshold, d) if not areas[h - 1])
                  for d in DIVISORS}
    return {"first_positive_h": first, "density_at_first": density(first, areas[first - 1]),
            "first_lifts": [hit[:3] for hit in hits], "last_zero_by_d": last_zeros,
            "all_legal_positive_from_by_d": {d: last_zeros[d] + d for d in DIVISORS}}


def numbered_witness(boxes, codes, slopes):
    target, reference, h = 33495, 39, 5216949612355376191
    assert (h - 1) % 6 == 0
    magnetic = prior.frozen_phase(target, codes, slopes)
    wound_target = prior.frozen_phase(target, codes, slopes, h)
    wound_reference = prior.frozen_phase(reference, codes, slopes, h)
    for phase, box in ((magnetic, boxes[12]), (wound_target, prior.X),
                       (wound_reference, prior.Y)):
        assert prior.strictly_inside(phase, prior.rational_box(box))
    report_scale = 10**9
    return {"h": str(h), "target_zero": target, "reference_zero": reference, "magnetic_box": 13,
            "phase_scale": report_scale,
            "phase_bounds": {key: [[floor(phase[i] * report_scale),
                                     ceil(phase[i + 1] * report_scale)] for i in (0, 2)]
                             for key, phase in (("magnetic", magnetic), ("target", wound_target),
                                                ("reference", wound_reference))}}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("gauge_certificate", type=Path, help="Published continuation.json")
    parser.add_argument("magnetic_certificate", type=Path, help="Published 15-line magnetic JSONL")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions must be enabled")

    clock = run_path(str(prior.ROOT / prior.CLOCK))
    codes = clock["height_codes"](prior.ROOT / prior.HEIGHTS, "heights", 72152)
    slopes = clock["slope_floors"]()
    boxes = read_inputs(args.gauge_certificate, args.magnetic_certificate, codes, slopes)
    magnetic = boxes[0]
    width = Fraction(magnetic[1] - magnetic[0], prior.GRID)
    assert width == Fraction(magnetic[3] - magnetic[2], prior.GRID) == Fraction(3, 32768)
    threshold = ceil(1 / width)
    gauge_area = Fraction(prior.size(prior.X), prior.GRID**2)
    assert REFERENCE_DENSITY == Fraction(prior.size(prior.Y), prior.GRID**2)
    limit = gauge_area * width**2
    fixed = first_and_eventual([magnetic], threshold)
    union = first_and_eventual(boxes, threshold)
    assert fixed["first_positive_h"] == 655 and union["first_positive_h"] == 229

    powers = {}
    for exponent in range(1, 5):
        h = 13**exponent
        assert (h - 1) % 6 == 0
        area = area_ticks(h, magnetic)
        branch_areas = [prior.size(rectangle) for _, rectangle in intersections(h, magnetic)]
        assert area == sum(branch_areas)
        if h == 13**4:
            assert branch_areas == [prior.size(prior.X)] * 9
        powers[h] = {"fixed_box": density(h, area),
                     "all_24_boxes": density(h, sum(area_ticks(h, box) for box in boxes))}
    result = {"fixed_box": fixed, "all_24_boxes": union, "powers_of_13": powers,
              "limit_target_density": str(limit), "uniform_positive_from_h": threshold,
              "uniform_target_lower": str(limit / 4),
              "uniform_pair_lower": str(limit * REFERENCE_DENSITY / 4),
              "numbered_witness": numbered_witness(boxes, codes, slopes)}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
