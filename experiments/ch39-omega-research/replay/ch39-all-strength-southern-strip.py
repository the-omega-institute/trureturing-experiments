"""Cover the twenty southern target cells of the thirteen-tower replay."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parent
DIAGONAL_SHA = "7a7c09f3dec8c6cefc2ed270d212c312a544c1d0b7a3bcd01a431920aee2a3b7"
MASK_SHA = "9469d7c7a428ba11540ada132d733ee6a9c7f923eaf8aa0bf6287035316c32fe"
MASK_LEAVES_SHA = "04b9af22bc44b1be6c81a264d4c8bab3801b0b86cc3552b11728f3b7b00becb4"
GRID, FINE, TICKS = 1024, 32768, 10**12
SCALE = FINE//GRID
FULL = (Fraction(0), Fraction(1))
REFERENCE = (0, 0, GRID)
SOUTH = {752: tuple(range(240, 264, 4)), 756: tuple(range(240, 264, 4)),
         760: tuple(range(240, 272, 4))}


def pinned(path, digest):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == digest, path
    return raw


def rectangle(tile):
    i, j, width = tile
    endpoints = [v*SCALE for v in (i, i+width, j, j+width)]
    assert all(int(v) == v for v in endpoints)
    return list(map(int, endpoints))


def quarter(tile):
    i, j, width = tile
    # The spectral routines accept these exact binary dyadic coordinates.
    half = width/2
    return [(i+a*half, j+b*half, half) for a, b in product(range(2), repeat=2)]


def overlap_units(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return max(0, min(b, f)-max(a, e))*max(0, min(d, h)-max(c, g))


def area(units):
    return Fraction(2*units, FINE**2)


def read_inputs(args, diagonal, refiner):
    parent = json.loads(pinned(args.cover, diagonal["INPUT_SHA"]).splitlines()[-1])
    assert parent["schema"] == "ch39-all-strength-refined-joint-cells-v1"
    assert (parent["angle_denominator"], parent["rectangle_denominator"],
            parent["parameter_denominator"]) == (GRID, FINE, TICKS)
    assert parent["strength_parts"] == 2 and tuple(map(Fraction, parent["strength"])) == FULL
    rows = parent["remaining"]
    digest = refiner["digest"]
    assert digest(rows) == parent["remaining_sha256"] == diagonal["GEOMETRY_SHA"]
    assert len(rows) == 68
    selected = {tuple(row["target"]): row for row in rows if row["target"][1] in SOUTH}
    assert set(selected) == {(i, j, 4) for j, xs in SOUTH.items() for i in xs}
    assert set(selected).isdisjoint(diagonal["TARGETS"])
    expected = {((i, j, 64), slab) for i, j in product(range(0, GRID, 64), repeat=2)
                for slab in (("0", "1/2"), ("1/2", "1"))}
    for target, row in selected.items():
        assert row["target_closed_rectangles"] == [rectangle(target)]
        branches = row["reference_parameter_branches"]
        assert len(branches) == len(expected)
        assert {(tuple(tile), tuple(slab)) for tile, _, slab in branches} == expected
        assert all(len(box) == 2 and all(type(lo) is type(hi) is int and lo <= hi
                                        for lo, hi in box) for _, box, _ in branches)
    mask = json.loads(pinned(args.mask, MASK_SHA))
    assert mask["original_remainder_sha256"] == parent["parent_geometry_sha256"]
    leaves = mask["remaining_binary64_leaves"]
    assert len(leaves) == 1387 and digest(leaves) == MASK_LEAVES_SHA
    mask_rectangles = [rect for row in leaves for rect in row["rectangles"]]
    mask_area = area(refiner["rectangle_area"](mask_rectangles))
    assert mask_area == Fraction(mask["remaining_binary64_area"]) == Fraction(9097, 33554432)
    return parent, selected, mask_rectangles, mask_area


class Cover:
    def __init__(self, gauge, refiner, diagonal, upstream):
        self.gauge = gauge
        self.hull = refiner["parameter_hull"]
        self.in_box = refiner["in_box"]
        self.param_cover = diagonal["param_cover"]
        self.emit = diagonal["emit"]
        self.ball = upstream["ball"]
        self.strength = upstream["strength_ball"](FULL)
        self.counts = Counter()
        self.gaps = {}

    def note(self, method, proof):
        self.counts[method] += 1
        if "gap_e12" in proof:
            gap = proof["gap_e12"]
            assert gap > 0
            self.gaps[method] = min(gap, self.gaps.get(method, gap))
            self.counts[method+"_excluded"] += 1

    def parameters(self, target, reference, box, depth):
        trace = []
        pending = self.param_cover(self.gauge, target, reference, box, FULL, depth, trace)
        method = "global_parameter" if reference == REFERENCE else "local_parameter"
        for proof in trace:
            self.note(method, proof)
        self.emit(dict(kind=method, target=target, reference=reference, depth=depth,
                       input_e12=box, trace=trace, unresolved_e12=pending))
        return pending

    def reference_cover(self, target, box):
        image, proof = self.gauge.test(target, REFERENCE, box, FULL)
        self.note("reference_context", proof)
        self.emit(dict(kind="reference_context", target=target, input_e12=box,
                       output_e12=image, **proof))
        if image is None:
            return []
        assert self.in_box(image, box)
        _, point, jac, offset = self.gauge.pure_context_at(target, REFERENCE,
                                                           tuple(map(tuple, box)))
        # Only the correlated reference log-determinant projection is replaced.
        # The full-reference Jacobian, offset, and feedback still apply on each child.
        local = [a+self.strength*self.ball(*b) for a, b in
                 zip(offset, proof["normalized_projection_e12"], strict=True)]
        return [leaf for i, j in product(range(0, GRID, 64), repeat=2)
                for leaf in self.reference_tile(target, (i, j, 64), image, (point, jac, local))]

    def reference_tile(self, target, reference, box, context):
        image, proof = self.gauge.check(target, reference, box, context)
        self.note("reference_projection", proof)
        self.emit(dict(kind="reference_projection", target=target, reference=reference,
                       input_e12=box, output_e12=image, **proof))
        if image is None:
            return []
        assert self.in_box(image, box)
        width = reference[2]
        if width <= 16:
            boxes = self.parameters(target, reference, image, 2)
            if not boxes or width == 8:
                return [[reference, box] for box in boxes]
            image = self.hull([(reference, box) for box in boxes])
        return [leaf for child in quarter(reference)
                for leaf in self.reference_tile(target, child, image, context)]

    def target_cover(self, target, box):
        width = target[2]
        depth = {4: 4, 2: 2, 1: 4, 0.5: 3, 0.25: 3}[width]
        pending = self.parameters(target, REFERENCE, box, depth)
        if not pending:
            return [(target, [])]
        narrowed = self.hull([(REFERENCE, box) for box in pending])
        if width <= 1:
            references = self.reference_cover(target, narrowed)
            if not references or width == 0.25:
                return [(target, references)]
        return [leaf for child in quarter(target) for leaf in self.target_cover(child, narrowed)]


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cover", type=Path)
    parser.add_argument("mask", type=Path, help="fixed independent-mask replay JSON")
    args = parser.parse_args()
    diagonal_path = ROOT/"ch39-all-strength-diagonal-sixteen.py"
    pinned(diagonal_path, DIAGONAL_SHA)
    diagonal = runpy.run_path(str(diagonal_path))
    refiner_path = ROOT/"ch39-all-strength-refined-joint-cells.py"
    pinned(refiner_path, diagonal["REFINER_SHA"])
    refiner = runpy.run_path(str(refiner_path))
    upstream_path = ROOT/refiner["SOURCE"]
    pinned(upstream_path, refiner["SOURCE_SHA"])
    upstream = runpy.run_path(str(upstream_path))
    parent, selected, mask_rectangles, mask_area = read_inputs(args, diagonal, refiner)
    with redirect_stdout(sys.stderr):
        gauge, pins = refiner["local_gauge"](upstream, parent["source_sha256"])
    assert all(parent["source_sha256"][name] == digest for name, digest in pins.items())

    cover = Cover(gauge, refiner, diagonal, upstream)
    exhausted, excluded, remaining = [], [], []
    for target, row in sorted(selected.items(), key=lambda item: (item[0][1], item[0][0])):
        box = cover.hull([(ref, bounds) for ref, bounds, _ in row["reference_parameter_branches"]])
        leaves = cover.target_cover(target, box)
        parent_rect = rectangle(target)
        rectangles = [rectangle(tile) for tile, _ in leaves]
        assert all(overlap_units(parent_rect, r) == overlap_units(r, r) for r in rectangles)
        assert all(overlap_units(a, b) == 0 for i, a in enumerate(rectangles) for b in rectangles[i+1:])
        assert refiner["rectangle_area"](rectangles) == overlap_units(parent_rect, parent_rect)
        removed, pending = [], []
        for (_, branches), rect in zip(leaves, rectangles, strict=True):
            if branches:
                pending.append(dict(rectangle=rect, reference_parameter_branches=branches))
            else:
                removed.append(rect)
        cover.emit(dict(kind="target", target=target, excluded_rectangles=removed, remaining=pending))
        excluded.extend(removed)
        if pending:
            remaining.append(dict(target=target, leaves=pending))
        else:
            exhausted.append(target)

    before = Fraction(parent["target_area_upper"])
    assert before == area(sum(refiner["rectangle_area"](row["target_closed_rectangles"])
                               for row in parent["remaining"]))
    removed_area = area(refiner["rectangle_area"](excluded))
    remaining_area = area(refiner["rectangle_area"](
        leaf["rectangle"] for row in remaining for leaf in row["leaves"]))
    assert removed_area+remaining_area == Fraction(5, 8192)
    overlap = area(sum(overlap_units(rect, leaf) for rect in excluded for leaf in mask_rectangles))
    after = before-removed_area
    independent_after = after+mask_area-overlap
    diagonal_area = area(refiner["rectangle_area"](
        rect for row in parent["remaining"] if tuple(row["target"]) in diagonal["TARGETS"]
        for rect in row["target_closed_rectangles"]))
    assert diagonal_area == Fraction(1, 2048)
    cover.emit(dict(kind="summary", schema="ch39-all-strength-southern-strip-v1",
                    input_sha256=diagonal["INPUT_SHA"], mask_sha256=MASK_SHA,
                    source_sha256=dict(pins, **{diagonal_path.name: DIAGONAL_SHA,
                                               refiner_path.name: diagonal["REFINER_SHA"],
                                               upstream_path.name: refiner["SOURCE_SHA"]}),
                    angle_denominator=GRID, rectangle_denominator=FINE,
                    parameter_denominator=TICKS, strength=["0", "1"], targets=len(selected),
                    exhausted_targets=exhausted, excluded_rectangles=len(excluded),
                    remaining=remaining,
                    remaining_rectangles=sum(len(row["leaves"]) for row in remaining),
                    strip_area_before="5/8192", strip_area_removed=str(removed_area),
                    strip_area_upper=str(remaining_area), global_area_before=str(before),
                    global_area_upper=str(after), mask_overlap_removed=str(overlap),
                    independent_area_upper=str(independent_after),
                    global_area_with_diagonal=str(after-diagonal_area),
                    independent_area_with_diagonal=str(independent_after-diagonal_area),
                    checks=cover.counts, minimum_gap_e12=cover.gaps,
                    inverse_alpha_lower_e12=gauge.minimum_inverse))


if __name__ == "__main__":
    main()
