"""Certify a simultaneous double-angle index-three region and bound its full torus area."""

from argparse import ArgumentParser
import ast
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from itertools import product
import json
from pathlib import Path

from flint import arb, ctx

REPLAY = Path(__file__).resolve().parent
ATLAS_GRID = 32768
GRID = 3 * 65536
SOURCES = {
    "ch39-complete-height-magnetic-box-census": "fed56d1e9fa5340e0cd680fff4939d8827736d1abf91797c07ad994009a1c0f9",
    "ch39-free-torus-magnetic-cover": "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "ch39-joint-gauge-chiral-index-area": "adc0a5af41837c3324734395e1f8616031bc50073bcdfc1cfa8a06bea339a237",
    "ch39-magnetic-area-union": "72eb23ec8c512b63c26126c66e4a42704597a63c224184c6952cd19916406231",
    "ch39-newton-remainder-magnetic": "c2c79b17f2c0aa5e5075a9ce63814624d9288a1bdfb5af3a6e20e3b40482765c",
    "ch39-real-zero-four-dilations": "1cf8563d02641c5b7b1dd54f82083d8c2f7d5eb527eb4db58c59615104e71085",
}
# n/1536, an index, and a strict center gap in millionths for each dilation.
WITNESS = ((564, 1298), Fraction(3, 65536), ((1, 3, 5600), (2, 3, 10300), (3, 0, 265000)))
SOURCE_EXCLUDED = 1
DOUBLE_EXCLUDED = 2
CERTIFIED_PAIR = 4
PREVIOUS_DOMAIN = 8


def emit(value):
    print(json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)


def checked_sources():
    data = {name: (REPLAY / (name + ".py")).read_bytes() for name in SOURCES}
    for name, raw in data.items():
        assert sha256(raw).hexdigest() == SOURCES[name], name
    return data


def ball(value):
    return arb(value.numerator) / value.denominator


def certify_witness(magnetic, kernel):
    numerators, radius, targets = WITNESS
    center = tuple(Fraction(a, 1536) for a in numerators)
    records = []
    hop_norm_upper = Fraction(19, 20)
    assert (1 + 2/arb(5).sqrt())/2 < ball(hop_norm_upper)
    for power, number, gap_ticks in targets:
        turns = tuple(a * power % 1 for a in center)
        matrix = kernel.matrix(*(1024 * a for a in turns))
        center_gap = Fraction(gap_ticks, 10**6)
        counts = magnetic.fixed_inertia(matrix, ball(center_gap))
        assert counts == [518 + number, 518 - number]
        # Bound the block row sums on the full rectangle and keep a rational gap.
        unweighted = Fraction(2 * 355 * 18, 113) * power * radius
        assert kernel.variation(1024 * power * radius, 1024 * power * radius) < ball(unweighted)
        variation = hop_norm_upper * unweighted
        gap = center_gap - variation - magnetic.INVERSE_ERROR
        assert gap > 0
        records.append({
            "power": power,
            "center_turns": list(map(str, turns)),
            "inertia": counts,
            "index": number,
            "center_gap_lower": str(center_gap),
            "variation_upper": str(variation),
            "schur_gap_lower": str(gap),
            "wilson_gap_lower": str(1 / (10 + 100 * (20 + 400 / gap))),
        })
    x, y = center
    endpoints = (x-radius, x+radius, y-radius, y+radius)
    assert all((t * GRID).denominator == 1 for t in endpoints)
    boxes = [tuple(int(t * GRID) for t in endpoints)]
    boxes.append(reflect(boxes[0], GRID))
    assert boxes[0][1] < boxes[1][0]
    emit({"witness_boxes": boxes, "coordinate_denominator": GRID,
          "half_width_turns": str(radius), "magnetic_contracts": records})
    return boxes


def ring_intervals(left, right, denominator):
    assert 0 < right - left < denominator
    offset = left // denominator * denominator
    left, right = left - offset, right - offset
    if right <= denominator:
        return [(left, right)]
    return [(left, denominator), (0, right-denominator)]


def wrap(rect, denominator):
    x0, x1, y0, y1 = rect
    return [(a, b, c, d) for (a, b), (c, d) in product(
        ring_intervals(x0, x1, denominator), ring_intervals(y0, y1, denominator))]


def reflect(rect, denominator):
    x0, x1, y0, y1 = rect
    return denominator-x1, denominator-x0, denominator-y1, denominator-y0


def old_zero_boxes(raw):
    tree = ast.parse(raw)
    # Subdividing the published net-zero parents preserves their closed union.
    parents = next(ast.literal_eval(node.value) for node in tree.body
                   if isinstance(node, ast.Assign) and len(node.targets) == 1
                   and isinstance(node.targets[0], ast.Name) and node.targets[0].id == "BOXES")
    origins = [(i, j, width) for width, points in parents.items() for i, j in points]
    assert len(origins) == 90
    origins.append((-6, -6, 12))
    result = []
    for i, j, width in origins:
        unit = ATLAS_GRID // 256
        box = (i*unit, (i+width)*unit, j*unit, (j+width)*unit)
        result.extend(wrap(box, ATLAS_GRID))
        result.extend(wrap(reflect(box, ATLAS_GRID), ATLAS_GRID))
    return result


def atlas_rectangles(args, sources):
    atlas = import_module("ch39-magnetic-area-union")
    four = import_module("ch39-real-zero-four-dilations")
    newton, pending, _ = atlas.read_newton(args.depth3)
    free, _, _ = atlas.read_free(args.magnetic_cover)
    doubled, _ = four.read_double(args.singlets)
    old = {(left//32, bottom//32) for left, _, bottom, _, _ in newton + pending}
    assert len(old) == 718
    assert atlas.digest(sorted(old)) == "819cca9e5ff5241149b1df850f6aef51331e0f45e415d2220f4c89522407bc4b"
    six = [row[:4] for row in free if row[4] == 3]
    assert len(six) == 6
    previous = six + [(32*i, 32*(i+1), 32*j, 32*(j+1)) for i, j in old]
    core = old_zero_boxes(sources["ch39-joint-gauge-chiral-index-area"])
    core += [row[:4] for row in free if row[4] != 3]
    assert all(row[4] == 0 for row in doubled)
    added = [row[:4] for row in newton if row[4] != 3] + [row[:4] for row in doubled]
    return sorted(set(core)), sorted(set(added)), sorted(previous)


def labelled_rectangles(excluded, previous, positive):
    for rect in excluded:
        yield tuple(t * (GRID//ATLAS_GRID) for t in rect), SOURCE_EXCLUDED
        for i, j in product(range(2), repeat=2):
            lift = (i*ATLAS_GRID, i*ATLAS_GRID, j*ATLAS_GRID, j*ATLAS_GRID)
            yield tuple((t+v) * (GRID//(2*ATLAS_GRID)) for t, v in zip(rect, lift)), DOUBLE_EXCLUDED
    for rect in previous:
        yield tuple(t * (GRID//ATLAS_GRID) for t in rect), PREVIOUS_DOMAIN
    for rect in positive:
        yield rect, CERTIFIED_PAIR


def partition(excluded, previous=(), positive=()):
    events = defaultdict(Counter)
    events[0]
    events[GRID]
    for (x0, x1, y0, y1), label in labelled_rectangles(excluded, previous, positive):
        assert 0 <= x0 < x1 <= GRID and 0 <= y0 < y1 <= GRID
        for x, s in ((x0, 1), (x1, -1)):
            events[x][y0, label] += s
            events[x][y1, label] -= s

    active = Counter()
    areas = Counter()
    strips = []
    xs = sorted(events)
    for x, next_x in zip(xs, xs[1:]):
        active.update(events[x])
        active = Counter({key: count for key, count in active.items() if count})
        depth = Counter()
        last_y = 0
        row = []
        for y in sorted({0, GRID} | {y for y, _ in active}):
            if y > last_y:
                mask = sum(label for label, count in depth.items() if count)
                assert not (mask & CERTIFIED_PAIR and mask & 3), (x, last_y, mask)
                area = (next_x - x) * (y - last_y)
                areas[mask] += area
                if row and row[-1][2] == mask:
                    row[-1][1] = y
                else:
                    row.append([last_y, y, mask])
            for label in (SOURCE_EXCLUDED, DOUBLE_EXCLUDED, CERTIFIED_PAIR, PREVIOUS_DOMAIN):
                depth[label] += active[y, label]
                assert depth[label] >= 0
            last_y = y
        assert last_y == GRID and not any(depth.values())
        if strips and strips[-1][2] == row:
            strips[-1][1] = next_x
        else:
            strips.append([x, next_x, row])
    active.update(events[GRID])
    assert not any(active.values())
    assert sum(areas.values()) == GRID**2
    assert sum(a for k, a in areas.items() if k & 1) == sum(a for k, a in areas.items() if k & 2)
    return strips, areas


def area(amount):
    return str(Fraction(amount, GRID**2))


def summarize(areas):
    return {
        "exact_mask_areas": {str(k): area(a) for k, a in sorted(areas.items())},
        "pair_area_lower": area(sum(a for k, a in areas.items() if k & CERTIFIED_PAIR)),
        "pair_area_upper": area(sum(a for k, a in areas.items() if not k & 3)),
        "unresolved_area": area(sum(a for k, a in areas.items() if not k & 7)),
        "joint_excluded_area": area(sum(a for k, a in areas.items() if k & 3)),
        "second_angle_only_excluded_area": area(sum(a for k, a in areas.items() if (k & 3) == 2)),
        "exclusion_outside_prior_source_area": area(sum(a for k, a in areas.items()
                                                        if k & 3 and not k & PREVIOUS_DOMAIN)),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("depth3", type=Path)
    parser.add_argument("magnetic_cover", type=Path)
    parser.add_argument("singlets", type=Path)
    args = parser.parse_args()
    ctx.prec, ctx.threads = 128, 1
    raw = checked_sources()
    magnetic = import_module("ch39-free-torus-magnetic-cover")
    newton = import_module("ch39-newton-remainder-magnetic")
    emit({"sources_sha256": {**SOURCES, **magnetic.SOURCES},
          "inputs_sha256": {name: sha256(path.read_bytes()).hexdigest()
                            for name, path in vars(args).items()}})
    core, extra, previous = atlas_rectangles(args, raw)
    kernel = newton.Kernel(newton.prepare())
    positive = certify_witness(magnetic, kernel)
    _, core_areas = partition(core, previous, positive)
    strips, areas = partition(core+extra, previous, positive)
    assert not any(k & PREVIOUS_DOMAIN and not k & 3 for k in areas)
    assert sum(a for k, a in areas.items() if k & PREVIOUS_DOMAIN) == Fraction(45969, 67108864) * GRID**2
    assert sum(a for k, a in areas.items() if k & CERTIFIED_PAIR) == 2*(2*WITNESS[1]*GRID)**2
    emit({"coordinate_denominator": GRID, "partition": strips})
    emit({"coordinate_denominator": GRID, "strip_count": len(strips),
          "rectangle_count": sum(len(row) for _, _, row in strips),
          "core_input_rectangles": len(core), "extra_input_rectangles": len(extra),
          "core_cover": summarize(core_areas), "full_cover": summarize(areas),
          "partition_sha256": newton.digest(strips)})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to retain the certificate checks.")
    main()
