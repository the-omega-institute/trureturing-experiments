"""Exact signed-winding overlap of the fixed gauge box and 24 magnetic boxes."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import gcd, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
GRID = 3 * 2**20
GAUGE = tuple(12 * n for n in (130586, 130589, 133998, 134001))
MAGNETIC_SHA = "9514e065edbcde912623fd3e11a66c4a4af3160304b45d343dad2bb608f46a03"
BOX_SHA = "33f2a6d44155c45ae2372c4faa9a04884473f39c92e06744101d9ac9dd15cab8"
SOURCES = {
    "ch39-all-strength-gauge-root-neighborhood.py":
        "93580c04e6167f9355f811d39cca96c101b8716c72cd5ef36bf72eb13f70076e",
    "ch39-simultaneous-three-singlets-torus.py":
        "a240b3dd023ad1e4e2256e6ea1114a5e64220348cd91e0b85df8c8c4f43141a2",
}


def reflect(box):
    x0, x1, y0, y1 = box
    return (GRID - x1, GRID - x0, GRID - y1, GRID - y0)


def area(box):
    return Fraction((box[1] - box[0]) * (box[3] - box[2]), GRID**2)


def load_boxes(path):
    for name, digest in SOURCES.items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == MAGNETIC_SHA
    records = [json.loads(line) for line in raw.splitlines()]
    boxes = []
    for record in records:
        if "boxes" not in record:
            continue
        contracts = record["contracts"]
        assert [c["power"] for c in contracts] == [1, 2, 3]
        assert [c["index"] for c in contracts] == [3, 3, 0]
        assert [c["inertia"] for c in contracts] == [[521,515], [521,515], [518,518]]
        assert all(Fraction(c["wilson_gap_lower"]) > 0 for c in contracts)
        pair = []
        for endpoints in record["boxes"]:
            ticks = [Fraction(x) * GRID for x in endpoints]
            assert all(t.denominator == 1 for t in ticks)
            box = tuple(int(t) for t in ticks)
            assert 0 < box[0] < box[1] < GRID and 0 < box[2] < box[3] < GRID
            pair.append(box)
        assert len(pair) == 2 and pair[1] == reflect(pair[0])
        boxes.extend(pair)
    assert len(boxes) == len(set(boxes)) == 24
    for i, first in enumerate(boxes):
        for second in boxes[i+1:]:
            assert any(first[j+1] < second[j] or second[j+1] < first[j]
                       for j in (0, 2))
    assert set(boxes) == {reflect(box) for box in boxes}
    assert sum(map(area, boxes)) == Fraction(35, 536870912)
    assert records[-1]["disjoint_boxes_with_third_zero"] == 24
    assert Fraction(records[-1]["pair_area_lower"]) == sum(map(area, boxes))
    packed = json.dumps(boxes, separators=(",", ":")).encode()
    assert sha256(packed).hexdigest() == BOX_SHA
    return boxes


def integer_range(a, b, gauge, magnetic, axis):
    """Inclusive integer bounds for the strictly open interval b*x-a*y."""
    lo = b*gauge[axis] - a*magnetic[axis+1]
    hi = b*gauge[axis+1] - a*magnetic[axis]
    return lo//GRID + 1, (hi-1)//GRID


def hit_boxes(a, b, boxes):
    common = gcd(a, b)
    a, b = abs(a)//common, abs(b)//common
    return [i for i, box in enumerate(boxes, 1)
            if all(lo <= hi for lo, hi in
                   (integer_range(a, b, GAUGE, box, j) for j in (0, 2)))]


def lifted_axis(a, b, gauge, magnetic, j):
    """Independent intersection of increasing circle preimages, in D*a*b ticks."""
    k = q = 0
    while k < a and q < b:
        low_x, high_x = (b*(gauge[j+i]+GRID*k) for i in (0,1))
        low_y, high_y = (a*(magnetic[j+i]+GRID*q) for i in (0,1))
        if max(low_x, low_y) < min(high_x, high_y):
            return True
        if high_x <= high_y:
            k += 1
        else:
            q += 1
    return False


def direct_hits(a, b, boxes):
    gauge = GAUGE if a > 0 else reflect(GAUGE)
    return [i for i, box in enumerate(boxes, 1)
            if all(lifted_axis(abs(a), abs(b), gauge,
                               box if b > 0 else reflect(box), j) for j in (0, 2))]


def witness(a, b, box, box_number):
    """Construct one closed source box strictly within the two pullbacks."""
    assert a > 1 and gcd(a,b) == 1
    lifts, full, inner, integers = [], [], [], []
    for j in (0, 2):
        low, high = integer_range(a, b, GAUGE, box, j)
        assert low <= high
        z = low
        k = (-z * pow(b, -1, a)) % a
        q = (z + b*k)//a
        assert 0 <= q < b and a*q-b*k == z
        left = max(Fraction(GAUGE[j]+GRID*k, GRID*a),
                   Fraction(box[j]+GRID*q, GRID*b))
        right = min(Fraction(GAUGE[j+1]+GRID*k, GRID*a),
                    Fraction(box[j+1]+GRID*q, GRID*b))
        assert 0 < left < right < 1
        u, v = (3*left+right)/4, (left+3*right)/4
        assert Fraction(GAUGE[j], GRID) < a*u-k < a*v-k < Fraction(GAUGE[j+1], GRID)
        assert Fraction(box[j], GRID) < b*u-q < b*v-q < Fraction(box[j+1], GRID)
        integers.append(z)
        lifts.append([k,q])
        full.append([left,right])
        inner.append([u,v])
    return {
        "pair": [a,b], "magnetic_box_1_based": box_number,
        "integers": integers, "lifts_gauge_magnetic": lifts,
        "closed_source": full, "strict_inner_source": inner,
        "closed_source_area": prod(r-l for l,r in full),
        "strict_inner_area": prod(r-l for l,r in inner),
    }


def verify_minima(boxes):
    checked = 0
    for n in range(1, 97):
        hits = []
        edge = [(n,b) for b in range(1,n+1)] + [(a,n) for a in range(1,n)]
        for a,b in edge:
            if gcd(a,b) != 1:
                continue
            checked += 1
            candidate = hit_boxes(a,b,boxes)
            assert candidate == direct_hits(a,b,boxes), (a,b)
            if candidate:
                hits.append([a,b,candidate])
        if hits:
            assert n == 96 and hits == [[96,67,[5]]]
            break
    else:
        raise AssertionError("No minimum found")
    gauge_hits = []
    for a in range(1, 230):
        candidate = hit_boxes(a,1,boxes)
        assert candidate == direct_hits(a,1,boxes), a
        if candidate:
            gauge_hits.append([a,candidate])
    assert gauge_hits == [[229,[10]]]
    # For opposite signs the list is reflected, whereas feasibility is invariant.
    signed = []
    for a in (-96,96):
        for b in (-67,67):
            assert direct_hits(a,b,boxes)
            signed.append([a,b])
    assert direct_hits(-229,1,boxes) and direct_hits(229,1,boxes)
    for a,b in ((1,1),(-1,1),(1,-1),(-1,-1)):
        assert not hit_boxes(a,b,boxes) and not direct_hits(a,b,boxes)
    # The largest magnetic box has both widths 24/262144.
    assert boxes[0][1]-boxes[0][0] == boxes[0][3]-boxes[0][2] == 288
    assert GAUGE[1]-GAUGE[0] == GAUGE[3]-GAUGE[2] == 36
    return {
        "primitive_positive_pairs_checked": checked,
        "minimum_max_norm": 96,
        "all_signed_primitive_minimizers": signed,
        "gauge_only_candidates_checked": 229,
        "gauge_only_signed_minimizers_b_1": [-229,229],
        "minimum_witness": witness(96,67,boxes[4],5),
        "gauge_only_witness": witness(229,1,boxes[9],10),
        "sufficient_region": "24*A+3*B > 262144, A=abs(a)/gcd(a,b), B=abs(b)/gcd(a,b)",
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("magnetic_certificate", type=Path)
    parser.add_argument("--pair", nargs=2, type=int, metavar=("A","B"))
    args = parser.parse_args()
    boxes = load_boxes(args.magnetic_certificate)
    result = verify_minima(boxes)
    result.update({
        "grid": GRID, "gauge_box_ticks": GAUGE, "magnetic_boxes_ticks": boxes,
        "magnetic_boxes_area": sum(map(area,boxes)),
        "magnetic_output_sha256": MAGNETIC_SHA, "magnetic_boxes_sha256": BOX_SHA,
        "sources_sha256": SOURCES,
    })
    if args.pair:
        a,b = args.pair
        if not a or not b:
            parser.error("both windings must be nonzero")
        common = gcd(a,b)
        result["query"] = {
            "signed_pair": [a,b], "absolute_primitive_pair": [abs(a)//common,abs(b)//common],
            "positive_area": bool(hit_boxes(a,b,boxes)),
            "magnetic_boxes_for_positive_primitive_pair": hit_boxes(a,b,boxes),
        }
    print(json.dumps(result, default=str, sort_keys=True, separators=(",",":")))


if __name__ == "__main__":
    main()
