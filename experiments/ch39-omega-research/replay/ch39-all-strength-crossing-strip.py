"""Replay the thirteen-tower joint cover on the twenty center-strip representatives."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parent
INPUT_SHA = "f04acc22de5f6f92119bb6813fc51c5c50c880918d5765f41eb6b1f83117390b"
DIAGONAL_SHA = "7a7c09f3dec8c6cefc2ed270d212c312a544c1d0b7a3bcd01a431920aee2a3b7"
GRID, FINE, TICKS = 1024, 32768, 10**12
SCALE = FINE//GRID
FULL = (Fraction(0), Fraction(1))
SLABS = ((Fraction(0), Fraction(1, 2)), (Fraction(1, 2), Fraction(1)))
REFERENCE = (0, 0, GRID)
POINT_REFERENCE = (512, 0)
POINTS = ((256, 768), (255, 767), (254, 767), (253, 767), (256, 764), (257, 764))
STRIP = {764: range(240, 272, 4), 768: (240, 244, 248, 252, 260, 264, 268),
         772: (240, 244, 248, 264, 268)}
TARGETS = tuple(sorted((x, y, 4) for y, xs in STRIP.items() for x in xs))


def load(filename, expected):
    path = ROOT/filename
    assert sha256(path.read_bytes()).hexdigest() == expected, filename
    return runpy.run_path(str(path))


def rectangle(tile):
    x, y, side = tile
    return x*SCALE, (x+side)*SCALE, y*SCALE, (y+side)*SCALE


def read_cover(path, diagonal, refiner):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == INPUT_SHA
    report = json.loads(raw.splitlines()[-1])
    assert report["schema"] == "ch39-all-strength-refined-joint-cells-v1"
    assert (report["angle_denominator"], report["rectangle_denominator"],
            report["parameter_denominator"]) == (GRID, FINE, TICKS)
    assert report["strength_parts"] == 2 and tuple(map(Fraction, report["strength"])) == FULL
    rows = report["remaining"]
    assert refiner["digest"](rows) == report["remaining_sha256"] == diagonal["GEOMETRY_SHA"]
    assert len(rows) == len({tuple(row["target"]) for row in rows}) == 68
    selected = {tuple(row["target"]): row for row in rows
                if row["target"][1] in STRIP}
    assert tuple(sorted(selected)) == TARGETS and len(TARGETS) == 20
    branch_keys = {(ref, slab) for ref in product(range(0, GRID, 64), repeat=2)
                   for slab in SLABS}
    for tile, row in selected.items():
        x0, x1, y0, y1 = rectangle(tile)
        rects = row["target_closed_rectangles"]
        assert rects and all(x0 <= a < b <= x1 and y0 <= c < d <= y1 for a, b, c, d in rects)
        assert all(not overlap(a, b) for a, b in combinations(rects, 2))
        branches = row["reference_parameter_branches"]
        seen = set()
        for (i, j, side), box, slab in branches:
            assert side == 64 and len(box) == 2
            assert all(type(a) is type(b) is int and a <= b for a, b in box)
            seen.add(((i, j), tuple(map(Fraction, slab))))
        assert len(branches) == len(branch_keys) and seen == branch_keys
    assert (Fraction(report["target_area_upper"]) == Fraction(report["angle_pair_area_upper"])
            == Fraction(report["angle_pair_strength_measure_upper"])
            == Fraction(2*sum(area(row["target_closed_rectangles"]) for row in rows), FINE**2))
    return report, selected


def area(rectangles):
    return sum((b-a)*(d-c) for a, b, c, d in rectangles)


def intersection(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return max(a, e), min(b, f), max(c, g), min(d, h)


def overlap(left, right):
    a, b, c, d = intersection(left, right)
    return a < b and c < d


def emit(record):
    print(json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)


def child_tiles(tile):
    x, y, width = tile
    half = width//2
    assert half > 0
    return [(x+i, y+j, half) for i, j in product((0, half), repeat=2)]


def magnet_box(box):
    a, b, c, d = box
    return tuple(Fraction(v, SCALE) for v in (a, c, b-a, d-c))


def clip(rectangles, bounds):
    return [intersection(rect, bounds) for rect in rectangles if overlap(rect, bounds)]


def split_box(box):
    a, b, c, d = box
    # Equal bisections keep subrectangles closed at their common endpoints.
    x, y = (a+b)//2, (c+d)//2
    return [(a, x, c, y), (a, x, y, d), (x, b, c, y), (x, b, y, d)]


class StripCover:
    def __init__(self, gauge, diagonal, refiner, magnetic, parameter_depth):
        self.gauge = gauge
        self.param_cover = diagonal["param_cover"]
        self.parameter_hull = refiner["parameter_hull"]
        self.magnetic = magnetic
        self.parameter_depth = parameter_depth
        self.counts = Counter()
        self.gaps = {}

    def record_gap(self, method, gap):
        assert gap > 0
        self.gaps[method] = min(gap, self.gaps.get(method, gap))

    def parameters(self, tile, box, depth):
        trace = []
        pending = self.param_cover(self.gauge, tile, REFERENCE, box, FULL, depth, trace)
        self.counts["parameter_tests"] += len(trace)
        for step in trace:
            if step["output_e12"] is None:
                self.record_gap("parameter", step["gap_e12"])
        emit(dict(kind="parameter", tile=tile, trace=trace, pending=pending))
        return pending

    def magnetic_partition(self, box, rectangles, minimum_width, excluded):
        answer = self.magnetic.certificate(magnet_box(box))
        self.counts["magnetic_tests"] += 1
        emit(dict(kind="magnetic", box=box, certificate=answer))
        if answer is not None:
            self.counts["magnetic_index_"+str(answer[0])] += 1
            if answer[0] != 3:
                self.record_gap("magnetic", answer[1])
                excluded.extend(rectangles)
                return []
            return rectangles
        if box[1]-box[0] <= minimum_width:
            return rectangles
        remaining = []
        for child in split_box(box):
            clipped = clip(rectangles, child)
            if clipped:
                remaining.extend(self.magnetic_partition(child, clipped, minimum_width, excluded))
        return remaining

    def cover(self, target, row):
        original = [tuple(box) for box in row["target_closed_rectangles"]]
        inherited = [(ref, box) for ref, box, _ in row["reference_parameter_branches"]]
        parameter = self.parameter_hull(inherited)
        pending = self.parameters(target, parameter, self.parameter_depth)
        excluded, remaining = [], []
        if not pending:
            excluded.extend(original)
        else:
            # Target subdivision sharpens the threshold ordering and the correlated
            # determinant before resorting to a much larger reference partition.
            for tile in child_tiles(target):
                bounds = rectangle(tile)
                rectangles = clip(original, bounds)
                if not rectangles:
                    continue
                possible = [leaf for box in pending for leaf in self.parameters(tile, box, 2)]
                if not possible:
                    excluded.extend(rectangles)
                    continue
                live = self.magnetic_partition(bounds, rectangles, SCALE, excluded)
                if live:
                    remaining.append(dict(tile=tile, rectangles=live, parameters_e12=possible))
        residue = [box for row in remaining for box in row["rectangles"]]
        assert all(not overlap(a, b) for a, b in combinations(excluded+residue, 2))
        assert area(excluded)+area(residue) == area(original)
        assert all(any(intersection(box, parent) == box for parent in original)
                   for box in excluded+residue)
        return dict(kind="target", target=target, original_rectangles=original,
                    excluded_rectangles=excluded, remaining=remaining,
                    original_units=area(original), removed_units=area(excluded),
                    remaining_units=area(residue))


def point_trials(upstream, gauge, magnetic):
    from flint import acb, arb

    refined = upstream["source"]("refined-340-gauge")
    homotopy = upstream["source"]("light-yukawa-full-magnetic-rectangles")
    light = upstream["source"]("light-yukawa-magnetic-targets")
    flow = refined["GaugeFlow"](gauge.pure.free)
    model = flow.free["same"]["load_model"]()

    def spectra(point):
        phases = {chord: acb(0, 2*arb.pi()*n/GRID).exp()
                  for chord, n in zip((724, 804), point, strict=True)}
        return flow.charged["phase_spectra"](model, phases, radius_text="1e-10")

    reference = spectra(POINT_REFERENCE)
    window = ((-arb(9)/20, -arb(2)/5), (12*flow.log10, 13*flow.log10))
    original = tuple(lo.union(hi) for lo, hi in window)

    def test(target, interval):
        box = original
        strength = upstream["strength_ball"](interval)
        attempts = []
        outcome = "unresolved"
        for _ in range(7):
            image, proof = homotopy["parameter_image"](
                flow, refined, light, target, reference, None, box, strength)
            attempts.append(proof)
            if any(not a.overlaps(b) for a, b in zip(box, image, strict=True)):
                outcome = "no-root"
                break
            if all(lo < a.lower() and a.upper() < hi and a.contains_interior(b)
                   for a, b, (lo, hi) in zip(box, image, window, strict=True)):
                outcome = "krawczyk-inward"
                break
            box = tuple(a.intersection(b) for a, b in zip(box, image, strict=True))
        return dict(strength=tuple(map(str, interval)), outcome=outcome, trace=attempts)

    for x, y in POINTS:
        magnetic_proof = magnetic.certificate(tuple(map(Fraction, (x, y, 0, 0))))
        assert magnetic_proof is not None
        target = spectra((x, y))
        full = test(target, FULL)
        slabs = [test(target, slab) for slab in SLABS] if full["outcome"] == "unresolved" else []
        samples = ([test(target, (t, t)) for t in (Fraction(0), Fraction(1, 2), Fraction(1))]
                   if any(slab["outcome"] == "unresolved" for slab in slabs) else [])
        emit(dict(kind="point_trials", point=[x, y], reference=POINT_REFERENCE,
                  magnetic=magnetic_proof, full=full, slabs=slabs, samples=samples))


def two_signs(units):
    return str(Fraction(2*units, FINE**2))


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cover", type=Path)
    parser.add_argument("--parameter-depth", type=int, default=5)
    parser.add_argument("--points-only", action="store_true")
    args = parser.parse_args()
    if not 0 <= args.parameter_depth <= 10:
        parser.error("parameter depth must be between zero and ten")
    diagonal = load("ch39-all-strength-diagonal-sixteen.py", DIAGONAL_SHA)
    refiner = load("ch39-all-strength-refined-joint-cells.py", diagonal["REFINER_SHA"])
    upstream = load(refiner["SOURCE"], refiner["SOURCE_SHA"])
    report, rows = read_cover(args.cover, diagonal, refiner)
    with redirect_stdout(sys.stderr):
        gauge, pins = refiner["local_gauge"](upstream, report["source_sha256"])
        from flint import ctx
        magnetic = upstream["source"]("newton-remainder-magnetic")
        with ctx.workprec(128):
            kernel = magnetic["Kernel"](magnetic["prepare"]())
    if args.points_only:
        point_trials(upstream, gauge, kernel)
        return
    cover = StripCover(gauge, diagonal, refiner, kernel, args.parameter_depth)
    result = []
    for tile, row in rows.items():
        item = cover.cover(tile, row)
        emit(item)
        result.append(item)
    before = sum(item["original_units"] for item in result)
    removed = sum(item["removed_units"] for item in result)
    remaining = sum(item["remaining_units"] for item in result)
    assert before == removed+remaining
    new_area = Fraction(report["target_area_upper"])-Fraction(two_signs(removed))
    emit(dict(kind="summary", input_sha256=INPUT_SHA, source_sha256=pins,
              diagonal_sha256=DIAGONAL_SHA, counts=cover.counts, gaps_e12=cover.gaps,
              original_rectangles=sum(len(item["original_rectangles"]) for item in result),
              tested_targets=len(result),
              remaining_rectangles=sum(len(row["rectangles"])
                                       for item in result for row in item["remaining"]),
              remaining_targets=[item["target"] for item in result if item["remaining"]],
              strip_area_before=two_signs(before), strip_area_removed=two_signs(removed),
              strip_area_upper=two_signs(remaining), global_target_area_upper=str(new_area),
              global_angle_pair_area_upper=str(new_area),
              global_angle_pair_strength_measure_upper=str(new_area),
              inverse_alpha_lower_e12=gauge.minimum_inverse))


if __name__ == "__main__":
    main()
