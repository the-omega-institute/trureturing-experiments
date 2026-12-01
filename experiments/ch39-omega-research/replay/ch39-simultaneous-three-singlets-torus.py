"""Replay full-kernel singlet certificates on the two-clock torus."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from itertools import combinations, product
from math import lcm
import os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
            "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-simultaneous-double-index-torus": (
        "e7858272f6293e9cf22840ff02e2e9b3bdbf3886edf002284d7220f5cdcb6142",
        "42a04acb5be558591a8eecf2f9c039c9290a8c9fd3290248fda834827a761be1",
    ),
    "ch39-free-reference-real-zero-candidates": (
        "4ec4bc044d4617e66412498c8dea3b44b04304764ae1656ef3b3114891319d34",
    ),
}
RATIONAL_WITNESSES = (
    ((Fraction(3, 16), Fraction(5, 32)), (6000, 11000, 50000)),
    ((Fraction(81, 256), Fraction(43, 128)), (6000, 10000, 50000)),
    ((Fraction(161, 512), Fraction(215, 256)), (8500, 10500, 50000)),
    ((Fraction(45, 128), Fraction(171, 512)), (4200, 9000, 50000)),
    ((Fraction(177, 512), Fraction(427, 512)), (24000, 10500, 50000)),
)
# One actual number near each rational center, including the previous box.
NUMBERED_WITNESSES = (
    (33495, (4500, 8200, 230000)),
    (45093, (9500, 11500, 160000)),
    (14249, (8000, 5500, 550000)),
    (29598, (6000, 11800, 230000)),
    (19012, (2900, 8400, 550000)),
    (66341, (24000, 9700, 260000)),
)


def load_sources():
    checked = {}
    for name, digests in SOURCES.items():
        digest = sha256((HERE / (name + ".py")).read_bytes()).hexdigest()
        assert digest in digests, name
        checked[name] = digest
    double = import_module("ch39-simultaneous-double-index-torus")
    return double, double.checked_sources(), checked


def ball(value):
    return arb(value.numerator) / value.denominator


def certify_box(magnetic, kernel, center, radius, labels, center_gaps):
    # Signed Arb congruences use the float eigensolver only to propose columns.
    hop_norm = Fraction(19, 20)
    assert (1+2/arb(5).sqrt())/2 < ball(hop_norm)
    x, y = center
    box = (x-radius, x+radius, y-radius, y+radius)
    assert 0 < box[0] < box[1] < 1 and 0 < box[2] < box[3] < 1
    records = []
    for power, label, center_gap in zip(range(1, len(labels)+1), labels, center_gaps, strict=True):
        turns = tuple((power*a) % 1 for a in center)
        matrix = kernel.matrix(*(1024*a for a in turns))
        counts = magnetic.fixed_inertia(matrix, ball(center_gap))
        assert counts == [518+label, 518-label], (center, power, counts)
        raw_variation = Fraction(36*355, 113)*power*radius
        assert kernel.variation(1024*power*radius, 1024*power*radius) < ball(raw_variation)
        schur_gap = center_gap - hop_norm*raw_variation - magnetic.INVERSE_ERROR
        assert schur_gap > 0
        records.append({
            "power": power, "index": label, "inertia": counts,
            "center_gap_lower": str(center_gap),
            "schur_gap_lower": str(schur_gap),
            "wilson_gap_lower": str(1/(10+100*(20+400/schur_gap))),
        })
    reflected = (1-box[1], 1-box[0], 1-box[3], 1-box[2])
    return box, reflected, records


def counted_zero(number):
    with ctx.workprec(192):
        zero = acb.zeta_zero(number)
        assert zero.real == arb(1)/2
        scale = 2**24
        tick = int((zero.imag*scale).floor().unique_fmpz())
        left, right = arb(tick)/scale, arb(tick+1)/scale
        assert left < zero.imag < right
        counts = [int(cut.zeta_nzeros().unique_fmpz()) for cut in (left, right)]
        assert counts == [number-1, number], (number, counts)
        slopes = import_module("ch39-free-reference-real-zero-candidates").arb_slopes()
        height = left.union(right)
        lifts = [slope*height for slope in slopes]
        periods = [int(a.floor().unique_fmpz()) for a in lifts]
        turns = [a-period for a, period in zip(lifts, periods, strict=True)]
        return turns, {"zero": number, "guard_ticks": [tick, tick+1], "guard_scale": scale,
                       "guard_counts": counts, "lift_periods": periods}


def inside(box, turns):
    return all(ball(a) < t < ball(b) for (a, b), t in
               zip((box[:2], box[2:]), turns, strict=True))


def magnetic_witnesses(double, magnetic, kernel):
    prior_codes, prior_radius, prior_targets = double.WITNESS
    prior_center = tuple(Fraction(code, 1536) for code in prior_codes)
    prior_gaps = tuple(gap for _, _, gap in prior_targets)
    witness_specs = [(prior_center, prior_radius, prior_gaps, None)]
    witness_specs.extend((center, Fraction(1, 32768), gaps, None)
                         for center, gaps in RATIONAL_WITNESSES)
    for number, gaps in NUMBERED_WITNESSES:
        turns, endpoints = counted_zero(number)
        denominator = 2**20
        center = tuple(Fraction(int((a*denominator + arb(1)/2).floor().unique_fmpz()),
                                denominator) for a in turns)
        witness_specs.append((center, Fraction(1, 65536), gaps, (turns, endpoints)))

    boxes = []
    actual_quadrants = set()
    for center, radius, gaps, actual in witness_specs:
        first, reflected, contracts = certify_box(
            magnetic, kernel, center, radius, (3, 3, 0),
            tuple(Fraction(gap, 10**6) for gap in gaps))
        boxes.extend((first, reflected))
        row = {"center": list(map(str, center)), "radius": str(radius),
               "boxes": [list(map(str, box)) for box in (first, reflected)],
               "contracts": contracts}
        if actual is not None:
            turns, endpoints = actual
            assert inside(first, turns)
            row["actual_endpoints"] = endpoints
            actual_quadrants.add(((2*first[0])//1, (2*first[2])//1))
        double.emit(row)
    for (a, b, c, d), (e, f, g, h) in combinations(boxes, 2):
        assert b < e or f < a or d < g or h < c
    quadrants = set()
    for a, b, c, d in boxes:
        assert (2*a)//1 == (2*b)//1 and (2*c)//1 == (2*d)//1
        quadrants.add(((2*a)//1, (2*c)//1))
    assert quadrants == actual_quadrants == set(product(range(2), repeat=2))
    area = sum((b-a)*(d-c) for a, b, c, d in boxes)
    assert area == Fraction(35, 536870912)
    double.emit({"pair_quadrants": sorted(quadrants), "actual_quadrants": sorted(actual_quadrants),
                 "disjoint_boxes_with_third_zero": len(boxes), "pair_area_lower": str(area)})


def screen_grid(kernel, size):
    import numpy as np

    counts = Counter()
    pairs = []
    for i, j in product(range(size//2), range(size)):
        center = (Fraction(2*i+1, 2*size), Fraction(2*j+1, 2*size))
        labels = []
        for power in range(1, 4):
            turns = tuple(float((power*a) % 1)*1024 for a in center)
            spectrum = np.linalg.eigvalsh(kernel.numeric_matrix(*turns))
            labels.append(int(np.count_nonzero(spectrum < 0))-518)
            if labels[-1] != 3:
                break
        counts[tuple(labels)] += 1
        if len(labels) == 3:
            pairs.append([i, j, labels])
    return {"floating_grid_size": size, "representatives": sum(counts.values()),
            "floating_pairs": pairs, "floating_counts": [[list(k), v] for k, v in sorted(counts.items())]}


def preimages(box, power):
    x0, x1, y0, y1 = box
    return [((x0+i)/power, (x1+i)/power, (y0+j)/power, (y1+j)/power)
            for i, j in product(range(power), repeat=2)]


def area_bound(atlas, excluded, powers):
    rectangles = {rect for power in powers for box in excluded for rect in preimages(box, power)}
    denominator = lcm(*(v.denominator for rect in rectangles for v in rect))
    integer_rects = []
    for rect in sorted(rectangles):
        x0, x1, y0, y1 = (int(v*denominator) for v in rect)
        assert 0 <= x0 < x1 <= denominator and 0 <= y0 < y1 <= denominator
        integer_rects.append((x0, x1, y0, y1, 0))
    strips = atlas.sweep_finer(integer_rects)
    covered = Fraction(atlas.area_counts(strips)[0], (2*denominator)**2)
    # Each half-open strip interior accounts for area once. Its closure stays excluded.
    return covered, {
        "denominator": denominator,
        "input_rectangles": len(rectangles),
        "rectangle_sha256": atlas.digest(integer_rects),
        "excluded_area": str(covered),
        "joint_area_upper": str(1-covered),
    }


def atlas_cover(args, double, sources):
    atlas = import_module("ch39-magnetic-area-union")
    core, extra, _ = double.atlas_rectangles(args, sources)
    cover = {}
    for label, rows, pair_upper, triple_upper in (
        ("arb_core", core, Fraction(30624615, 33554432), Fraction(43428457, 50331648)),
        ("including_binary64_labels", core+extra, Fraction(15306693, 16777216),
         Fraction(260380121, 301989888)),
    ):
        excluded = [tuple(Fraction(v, atlas.GRID) for v in box) for box in rows]
        pair_area, pair = area_bound(atlas, excluded, (1, 2))
        triple_area, triple = area_bound(atlas, excluded, (1, 2, 3))
        assert 1-pair_area == pair_upper and 1-triple_area == triple_upper
        cover[label] = {"pair": pair, "triple": triple,
                        "additional_exclusion_from_third": str(triple_area-pair_area)}
    double.emit({"full_torus_area_bounds": cover})


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("depth3", type=Path)
    parser.add_argument("magnetic_cover", type=Path)
    parser.add_argument("singlets", type=Path)
    parser.add_argument("--float-grid", type=int, choices=(64, 96))
    args = parser.parse_args()
    ctx.prec, ctx.threads = 128, 1
    double, sources, checked = load_sources()
    double.emit({"sources_sha256": checked})
    atlas_cover(args, double, sources)
    magnetic = import_module("ch39-free-torus-magnetic-cover")
    newton = import_module("ch39-newton-remainder-magnetic")
    kernel = newton.Kernel(newton.prepare())
    magnetic_witnesses(double, magnetic, kernel)
    if args.float_grid:
        double.emit(screen_grid(kernel, args.float_grid))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to retain the certificate checks.")
    main()
