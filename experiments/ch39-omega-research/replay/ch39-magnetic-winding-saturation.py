"""Exact winding areas for the fixed gauge box and 24 certified magnetic boxes."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
MAGNETIC_SOURCE = "ch39-simultaneous-three-singlets-torus.py"
GAUGE_SOURCE = "ch39-all-strength-gauge-root-neighborhood.py"
MAGNETIC_SHA = "9514e065edbcde912623fd3e11a66c4a4af3160304b45d343dad2bb608f46a03"
GAUGE_SHA = "222381089dcd4dc2271201d90383e579e7af8c6abe0d889cb6a21e4d97c5e2cc"
SOURCE_DIGESTS = {
    MAGNETIC_SOURCE: "a240b3dd023ad1e4e2256e6ea1114a5e64220348cd91e0b85df8c8c4f43141a2",
    GAUGE_SOURCE: "93580c04e6167f9355f811d39cca96c101b8716c72cd5ef36bf72eb13f70076e",
}
Q = 2**18
D = 12 * Q
X_TICKS = (130586, 130589, 133998, 134001)
X = tuple(12 * tick for tick in X_TICKS)
X_AREA = Fraction(9, Q**2)
PERIOD_COVER = (Q + 2) // 3


def pinned_bytes(path, expected):
    data = path.read_bytes()
    actual = sha256(data).hexdigest()
    assert actual == expected, (str(path), actual, expected)
    return data


def grid_tick(value):
    scaled = Fraction(value) * D
    assert scaled.denominator == 1
    return scaled.numerator


def read_certificates(magnetic_path, gauge_path):
    for name, digest in SOURCE_DIGESTS.items():
        pinned_bytes(HERE / name, digest)

    gauge = json.loads(pinned_bytes(gauge_path, GAUGE_SHA))
    assert gauge["strength"] == [0, 1] and gauge["root_count_lower"] >= 1
    target, reference = gauge["target"], gauge["reference"]
    assert target["denominator"] == Q and target["zero"] == 36
    assert target["endpoints"] == [list(X_TICKS[:2]), list(X_TICKS[2:])]
    assert reference["zero"] == 35 and reference["denominator"] == 2**16
    assert reference["endpoints"] == [[22133, 22136], [21566, 21569]]

    *rows, summary = map(json.loads, pinned_bytes(magnetic_path, MAGNETIC_SHA).splitlines())
    assert summary["disjoint_boxes_with_third_zero"] == 24
    boxes = []
    for row in rows[2:]:
        contracts = row["contracts"]
        assert [c["power"] for c in contracts] == [1, 2, 3]
        assert [c["index"] for c in contracts] == [3, 3, 0]
        assert all(Fraction(c["wilson_gap_lower"]) > 0 for c in contracts)
        box, reflection = (tuple(map(grid_tick, box)) for box in row["boxes"])
        a, b, c, d = box
        assert reflection == (D - b, D - a, D - d, D - c)
        boxes.extend((box, reflection))

    assert len(boxes) == 24
    assert all(0 < a < b < D and 0 < c < d < D for a, b, c, d in boxes)
    for (a, b, c, d), (e, f, g, j) in combinations(boxes, 2):
        assert b < e or f < a or d < g or j < c
    area = Fraction(sum((b - a) * (d - c) for a, b, c, d in boxes), D**2)
    assert area == Fraction(summary["pair_area_lower"]) == Fraction(35, 2**29)
    return boxes, area


def axis_length(lo, hi, a, b):
    """Sum clipped lifts in ticks, with -1 for an empty closed intersection."""
    first = (lo - b + D - 1) // D
    last = (hi - a) // D
    if first > last:
        return -1
    if first == last:
        return min(hi, b + first * D) - max(lo, a + first * D)
    first_length = b + first * D - max(lo, a + first * D)
    last_length = min(hi, b + last * D) - (a + last * D)
    return first_length + (last - first - 1) * (b - a) + last_length


def lengths(h, boxes):
    """Return the axis lengths in image ticks, using h >= 0."""
    x0, x1, y0, y1 = (h * tick for tick in X)
    return [(axis_length(x0, x1, a, b), axis_length(y0, y1, c, d)) for a, b, c, d in boxes]


def area_ticks(width, height):
    return max(0, width) * max(0, height)


def scan(boxes):
    first_hit = [None] * len(boxes)
    last_miss = [0] * len(boxes)
    first_closed = first_positive = None
    last_empty = last_zero = 0
    positive_count = 0
    contact_only = []
    smallest = None
    for h in range(1, PERIOD_COVER):
        total = 0
        closed = []
        for index, (width, height) in enumerate(lengths(h, boxes)):
            numerator = area_ticks(width, height)
            total += numerator
            if width >= 0 and height >= 0:
                closed.append([index + 1, width, height])
            if numerator and first_hit[index] is None:
                first_hit[index] = h
            if numerator == 0:
                last_miss[index] = h
        if closed and first_closed is None:
            first_closed = h
        if not closed:
            last_empty = h
        if total:
            positive_count += 1
            if first_positive is None:
                first_positive = h
            area = Fraction(total, (D * h)**2)
            if smallest is None or area < smallest[0]:
                smallest = (area, h)
        else:
            last_zero = h
            smallest = None
            if closed:
                contact_only.append({"h": h, "box_and_axis_ticks": closed})

    assert first_closed == first_positive == 882
    assert last_empty == last_zero == 52207
    assert [contact["h"] for contact in contact_only] == [8980, 21532, 52203]
    assert smallest == (Fraction(1, 680202217004728320), 56280)
    assert max(last_miss) == 87301
    return {
        "checked_positive_h": [1, PERIOD_COVER - 1],
        "positive_area_count_in_checked_range": positive_count,
        "first_positive_area_h": first_positive,
        "first_closed_nonempty_h": first_closed,
        "last_zero_area_h": last_zero,
        "last_closed_empty_h": last_empty,
        "contact_only": contact_only,
        "per_box_first_positive_area_h": first_hit,
        "per_box_last_zero_area_h": last_miss,
        "last_h_missing_any_box_by_area": max(last_miss),
        "min_saturated_area": str(smallest[0]),
        "min_saturated_area_given_X": str(smallest[0] / X_AREA),
        "min_saturated_area_h": smallest[1],
    }


def residue_coefficients(r, boxes):
    """Coefficients of q^2, q, 1 for h = q Q + r, in image ticks squared."""
    quadratic = linear = constant = 0
    for (width, height), (a, b, c, d) in zip(lengths(r, boxes), boxes, strict=True):
        base_x, base_y = max(0, width), max(0, height)
        step_x, step_y = 3 * (b - a), 3 * (d - c)
        quadratic += step_x * step_y
        linear += step_x * base_y + step_y * base_x
        constant += base_x * base_y
    return quadratic, linear, constant


def winding_record(h, boxes):
    magnitude = abs(h)
    q, r = divmod(magnitude, Q)
    quadratic, linear, constant = residue_coefficients(r, boxes)
    numerator = ((quadratic * q) + linear) * q + constant
    signed_boxes = boxes if h >= 0 else [boxes[i ^ 1] for i in range(len(boxes))]
    by_box = lengths(magnitude, signed_boxes)
    assert numerator == sum(area_ticks(*axis_ticks) for axis_ticks in by_box)
    area = Fraction(numerator, (D * magnitude)**2) if h else Fraction(0)
    return {
        "h": h,
        "q": q,
        "r": r,
        "residue_coefficients_q2_q_1": [quadratic, linear, constant],
        "area": str(area),
        "area_given_X": str(area / X_AREA),
        "closed_box_ids": [i for i, (w, t) in enumerate(by_box, 1) if w >= 0 and t >= 0],
        "positive_area_box_ids": [i for i, (w, t) in enumerate(by_box, 1) if w > 0 and t > 0],
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("magnetic", type=Path, help="Pinned three-singlet JSONL stdout")
    parser.add_argument("gauge", type=Path, help="Pinned all-strength gauge JSON stdout")
    parser.add_argument("--h", type=int, action="append", default=[], help="Include this winding")
    args = parser.parse_args()

    boxes, magnetic_area = read_certificates(args.magnetic, args.gauge)
    report = scan(boxes)
    limit = X_AREA * magnetic_area
    tail_lower = limit / 4
    assert tail_lower > Fraction(report["min_saturated_area"])
    examples = (0, 882, -882, 52207, 52208, 56280, PERIOD_COVER, Q, Q + 882)
    report.update({
        "magnetic_commit_prefix": "b7a3a9bc",
        "source_sha256": SOURCE_DIGESTS,
        "magnetic_stdout_sha256": MAGNETIC_SHA,
        "gauge_stdout_sha256": GAUGE_SHA,
        "gauge_target_endpoints": X_TICKS,
        "gauge_target_denominator": Q,
        "gauge_reference_zero": 35,
        "gauge_strength": [0, 1],
        "magnetic_boxes": len(boxes),
        "magnetic_area": str(magnetic_area),
        "grid_denominator": D,
        "residue_modulus": Q,
        "first_full_period_h": PERIOD_COVER,
        "full_period_tail_lower_bound": str(tail_lower),
        "area_limit": str(limit),
        "area_given_X_limit": str(magnetic_area),
        "windings": [winding_record(h, boxes) for h in (*examples, *args.h)],
    })
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
