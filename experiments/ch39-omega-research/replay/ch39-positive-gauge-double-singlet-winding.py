"""Replay the joint gauge and double-singlet winding certificate."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from itertools import combinations, product
import json
from math import lcm
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
GAUGE = "ch39-all-strength-gauge-root-neighborhood.py"
DOUBLE = "ch39-simultaneous-double-index-torus.py"
THREE = "ch39-simultaneous-three-singlets-torus.py"
CLOCK = "ch39-magnetic-area-union.py"
HEIGHTS = "ch39-prime-two-zero-heights.u96be"
SOURCES = {
    GAUGE: "93580c04e6167f9355f811d39cca96c101b8716c72cd5ef36bf72eb13f70076e",
    DOUBLE: "42a04acb5be558591a8eecf2f9c039c9290a8c9fd3290248fda834827a761be1",
    THREE: "a240b3dd023ad1e4e2256e6ea1114a5e64220348cd91e0b85df8c8c4f43141a2",
    CLOCK: "72eb23ec8c512b63c26126c66e4a42704597a63c224184c6952cd19916406231",
}
GAUGE_OUTPUT = "222381089dcd4dc2271201d90383e579e7af8c6abe0d889cb6a21e4d97c5e2cc"
X_TICKS = (130586, 130589, 133998, 134001)
Y_TICKS = (22133, 22136, 21566, 21569)
B_TICKS = (72183, 72201, 166135, 166153)
GRID = lcm(2**20, 196608)
LABELS = (3, 3, 0)


def grid_box(ticks, denominator):
    assert GRID % denominator == 0
    return tuple(v * (GRID // denominator) for v in ticks)


X = grid_box(X_TICKS, 2**18)
Y = grid_box(Y_TICKS, 2**16)
B = grid_box(B_TICKS, 196608)


def reflect(box):
    a, b, c, d = box
    return GRID-b, GRID-a, GRID-d, GRID-c


def size(box):
    a, b, c, d = box
    return (b-a)*(d-c)


def periodic_prefix(tick, lower, upper):
    periods, remainder = divmod(tick, GRID)
    return periods * (upper-lower) + min(max(remainder-lower, 0), upper-lower)


def area_ticks(h, boxes):
    """Area numerator on the grid of denominator GRID*h."""
    total = 0
    for a, b, c, d in boxes:
        width = periodic_prefix(h*X[1], a, b) - periodic_prefix(h*X[0], a, b)
        height = periodic_prefix(h*X[3], c, d) - periodic_prefix(h*X[2], c, d)
        total += width * height
    return total


def lifted_intersections(h, boxes):
    """Independently enumerate the lifts whose intersections have positive area."""
    def axis(a, b, c, d):
        for k in range((h*a-d)//GRID + 1, -((c-h*b)//GRID)):
            yield max(h*a, c+k*GRID), min(h*b, d+k*GRID), k

    for number, (a, b, c, d) in enumerate(boxes):
        for (lo, hi, i), (bottom, top, j) in product(axis(*X[:2], a, b), axis(*X[2:], c, d)):
            yield number, (i, j), (lo, hi, bottom, top)


def frozen_phase(number, codes, slopes, winding=1):
    code = codes[number-1]
    result = []
    for slope in slopes:
        lo = Fraction(winding*(2*code-1)*slope, 2**177)
        hi = Fraction(winding*(2*code+1)*(slope+1), 2**177)
        turn = lo // 1
        assert hi < turn+1
        result.extend((lo-turn, hi-turn))
    return tuple(result)


def rational_box(box):
    return tuple(Fraction(tick, GRID) for tick in box)


def strictly_inside(inner, outer):
    return all(a < lo <= hi < b for (lo, hi), (a, b)
               in zip((inner[:2], inner[2:]), (outer[:2], outer[2:]), strict=True))


def boxes24(codes, slopes):
    # Source order in the published three-singlet certificate.
    boxes = [B]
    for ticks in ((96, 80), (162, 172), (161, 430), (180, 171), (177, 427)):
        x, y = (tick * (GRID//512) for tick in ticks)
        radius = GRID//32768
        boxes.append((x-radius, x+radius, y-radius, y+radius))
    for number in (33495, 45093, 14249, 29598, 19012, 66341):
        phase = frozen_phase(number, codes, slopes)
        rounded = [int((v*2**20+Fraction(1, 2))//1) for v in phase]
        x0, x1, y0, y1 = rounded
        assert x0 == x1 and y0 == y1
        x, y = x0 * (GRID//2**20), y0 * (GRID//2**20)
        radius = GRID//65536
        boxes.append((x-radius, x+radius, y-radius, y+radius))
    result = [box for rep in boxes for box in (rep, reflect(rep))]
    assert len(result) == 24 and sum(Fraction(size(b), GRID**2) for b in result) == Fraction(35, 2**29)
    for (a, b, c, d), (e, f, g, h) in combinations(result, 2):
        assert b < e or f < a or d < g or h < c
    return result


def recheck_certificates(boxes):
    # Reuse the all-strength run and the positive-box stage of the magnetic run.
    with redirect_stdout(StringIO()) as stdout:
        run_path(str(ROOT / GAUGE), run_name="__main__")
    raw = stdout.getvalue()
    assert sha256(raw.encode()).hexdigest() == GAUGE_OUTPUT
    gauge = json.loads(raw)
    assert gauge["strength"] == [0, 1] and gauge["root_count_lower"] >= 1
    for key, expected, number in (("target", X, 36), ("reference", Y, 35)):
        tower = gauge[key]
        ticks = tuple(v for ends in tower["endpoints"] for v in ends)
        assert grid_box(ticks, tower["denominator"]) == expected and tower["zero"] == number

    three = run_path(str(ROOT / THREE))
    double, _, _ = three["load_sources"]()
    three["ctx"].prec, three["ctx"].threads = 128, 1
    magnetic = double.import_module("ch39-free-torus-magnetic-cover")
    newton = double.import_module("ch39-newton-remainder-magnetic")
    kernel = newton.Kernel(newton.prepare())
    with redirect_stdout(StringIO()) as stdout:
        three["magnetic_witnesses"](double, magnetic, kernel)
    *records, summary = map(json.loads, stdout.getvalue().splitlines())
    assert summary["disjoint_boxes_with_third_zero"] == 24
    assert [tuple(map(Fraction, b)) for row in records for b in row["boxes"]] == list(map(rational_box, boxes))
    for row in records:
        assert tuple(c["index"] for c in row["contracts"]) == LABELS
        assert all(Fraction(c["wilson_gap_lower"]) > 0 for c in row["contracts"])
    return {"gauge_output_sha256": GAUGE_OUTPUT, "magnetic_representatives_rechecked": len(records)}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--recheck-certificates", action="store_true",
                        help="Run the upstream Arb gauge proof and magnetic box contracts.")
    args = parser.parse_args()
    for filename, digest in SOURCES.items():
        assert sha256((ROOT / filename).read_bytes()).hexdigest() == digest, filename
    clock = run_path(str(ROOT / CLOCK))
    codes = clock["height_codes"](ROOT / HEIGHTS, "heights", 72152)
    slopes = clock["slope_floors"]()
    boxes = boxes24(codes, slopes)
    pair = (B, reflect(B))
    assert tuple(boxes[:2]) == pair

    first_h = 882
    for h in range(1, first_h+1):
        hits = list(lifted_intersections(h, boxes))
        assert area_ticks(h, boxes) == sum(size(rect) for _, _, rect in hits)
        assert bool(hits) == (h == first_h), (h, hits)
    [(box_number, shifts, source)] = hits
    first_area = Fraction(size(source), (GRID*first_h)**2)
    assert (box_number, shifts, first_area) == (0, (439, 450), Fraction(1, 92809948299264))
    source_box = tuple(Fraction(v, GRID*first_h) for v in source)
    midpoint = ((source_box[0]+source_box[1])/2, (source_box[2]+source_box[3])/2)

    # Once an axis has length at least one turn, every image point has a lift.
    width = Fraction(X[1]-X[0], GRID)
    assert Fraction(X[3]-X[2], GRID) == width
    covering_h = -(-width.denominator // width.numerator)
    last_zero = max(h for h in range(1, covering_h) if not area_ticks(h, pair))
    assert (covering_h, last_zero) == (87382, 85143)
    limit = width**2 * Fraction(sum(map(size, pair)), GRID**2)
    assert area_ticks(2**18, pair) == limit * (GRID*2**18)**2

    actual_h = 19934717
    assert strictly_inside(frozen_phase(35, codes, slopes), rational_box(Y))
    assert strictly_inside(frozen_phase(36, codes, slopes), rational_box(X))
    actual = frozen_phase(36, codes, slopes, actual_h)
    assert strictly_inside(actual, rational_box(pair[1]))
    actual_ticks = [(int(lo*10**9//1), -int(-hi*10**9//1))
                    for lo, hi in (actual[:2], actual[2:])]
    result = {
        "magnetic_indices": LABELS,
        "two_box_first_positive_h": first_h,
        "24_box_first_positive_h": first_h,
        "first_source_area_and_density": str(first_area),
        "first_source_box": list(map(str, source_box)),
        "first_source_midpoint": list(map(str, midpoint)),
        "first_box_lift": shifts,
        "two_box_all_positive_from_h": last_zero+1,
        "two_box_uniform_quarter_bound_from_h": covering_h,
        "two_box_uniform_density_lower": str(limit/4),
        "two_box_limit_density": str(limit),
        "actual_witness": {
            "target_zero": 36, "reference_zero": 35, "h": actual_h,
            "magnetic_box": "-B", "magnetic_turns_e9": actual_ticks,
            "two_box_density_at_h": str(Fraction(area_ticks(actual_h, pair), (GRID*actual_h)**2)),
        },
    }
    if args.recheck_certificates:
        result["rechecked"] = recheck_certificates(boxes)
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to retain the certificate checks.")
    main()
