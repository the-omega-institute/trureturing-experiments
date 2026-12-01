"""Replay a closed reference-torus search over the 359 Newton remainder cells."""

from argparse import ArgumentParser
from ast import literal_eval
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
UPSTREAM = "7d1a30149430c13b64bba66fe4fcdf523547c082178bd5b2f96467b22e4b53c4"
CANDIDATE = "054bb67648f8a98e05504200f244638f9fbad4f9fc227daf467cb79c61cd56ee"
FULL_CELLS = "819cca9e5ff5241149b1df850f6aef51331e0f45e415d2220f4c89522407bc4b"
RECORDS = "5e96c5adf7adba17f5933727f9828f6c240e55b5a8f16922f9eb4d7cd288abd3"


def read_candidate(path, digest, size):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != CANDIDATE:
        raise ValueError("Candidate JSONL SHA-256 differs from the pinned replay")
    report = json.loads(raw.splitlines()[-1])
    records = report["remaining"]
    cells = [tuple(cell[:2]) for cell, _, _ in records]
    assert report["base_tile_limit"] is None and report["fine_size"] == size
    assert len(cells) == 359 and cells == sorted(set(cells))
    assert all(width == 1 and 0 <= i < size//2 and 0 <= j < size
               for (i, j, width), _, _ in records)
    assert report["remaining_sha256"] == digest(records) == RECORDS
    full = sorted(cells + [(size-1-i, size-1-j) for i, j in cells])
    assert report["remaining_full_fine_cells"] == len(full) == 718
    assert report["remaining_full_fine_sha256"] == digest(full) == FULL_CELLS
    lines = raw.decode().splitlines()
    bands = {}
    for charge, rank_line in zip((1, -4, 6, 2, -3), lines[1:10:2], strict=True):
        assert rank_line.startswith("整环面上下界，单位 1e-4 ")
        ranks = literal_eval(rank_line.split("1e-4 ", 1)[1])
        assert len(ranks) == 9 and all(0 < lo < hi for lo, hi in ranks)
        bands[charge] = ranks
    return [(tuple(cell), tuple(map(tuple, box))) for cell, _, box in records], bands


def tight_flow(refined, free, arb):
    dot, hull = refined["dot"], refined["hull"]

    class Flow(refined["GaugeFlow"]):
        def sensitivity(self, w, initial, dt, grid, events, samples, reference_derivatives):
            # Run the public adjoint argument once for each row. Refine each
            # validated step tube by substituting it back into the integral.
            assert not reference_derivatives
            gradient = (5/(1+5*w), -5/(1-5*w), -1/(1-w)-4/(1+4*w))
            velocity = [-b-dot(row, [1/v for v in initial])
                        for b, row in zip(self.b0, self.m0, strict=True)]
            matrices = (self.m0, *self.m)
            columns = [tuple(column) for column in zip(
                *(tuple(zip(*matrix, strict=True)) for matrix in matrices), strict=True)]
            jacobian, responses = [], []
            for row in self.rows:
                adjoint = list(row)
                history = []
                for counts, gauge in reversed(samples):
                    active = (arb(1), *counts)
                    def speed(vector):
                        return [dot(active, [dot(vector, c) for c in column])*g**2
                                for column, g in zip(columns, gauge, strict=True)]

                    rates = speed([v+arb(0, 8*dt) for v in adjoint])
                    assert all(abs(v) < 8 for v in rates)
                    tube = [v+dt*arb(0).union(r) for v, r in zip(adjoint, rates, strict=True)]
                    rates = speed(tube)
                    tube = [v+dt*arb(0).union(r) for v, r in zip(adjoint, rates, strict=True)]
                    history.append((tube, gauge))
                    adjoint = [v+dt*r for v, r in zip(adjoint, speed(tube), strict=True)]

                history.reverse()
                response = []
                for b, matrix, species in zip(self.b, self.m, events, strict=True):
                    rank = []
                    for event, _ in species:
                        a = bisect_left(grid, event.lower())-1
                        z = bisect_right(grid, event.upper())-1
                        assert 0 <= a <= z < len(history)
                        rank.append(hull(dot(lam, [v+dot(r, g) for v, r in zip(
                            b, matrix, strict=True)]) for lam, g in history[a:z+1]))
                    response.append(rank)
                w_slope = sum(g*sum(n*d for (_, n), d in zip(events[q], response[q], strict=True))
                              for q, g in enumerate(gradient, 1))
                jacobian.append((w_slope, dot(adjoint, velocity)))
                responses.append(response)
            return jacobian, responses

    return Flow(free)


class Search:
    def __init__(self, upstream, free, refined, rank_ticks, local_budget):
        self.up = upstream
        self.dot = refined["dot"]
        self.arb = upstream["arb"]
        self.newton = refined["newton"]
        self.identity = ((1, 0), (0, 1))
        model = free["same"]["load_model"]()
        bands = {q: [((self.arb(lo)/10000).lower(), (self.arb(hi)/10000).upper())
                     for lo, hi in ranks]
                 for q, ranks in rank_ticks.items()}
        self.global_reference = upstream["mass_bands"](bands)
        self.flow = tight_flow(refined, free, self.arb)
        assert all(v >= 0 for row in self.flow.b for v in row)
        assert all(v >= 0 for matrix in self.flow.m for row in matrix for v in row)
        assert all(self.flow.m0[i][j] >= 0 for i, j in product(range(3), repeat=2) if i != j)

        # Apply the same invertible preconditioner before computing the adjoints
        # and spectral projections. This preserves cancellation across the two rows.
        bands_at, _ = upstream["spectral_tools"](free, model, bands, self.flow.weights)
        jac, _ = self.flow.enclosure(
            upstream["mass_bands"](bands_at((255, 767, 1))),
            upstream["mass_bands"](bands_at((512, 0, 1))),
            -self.arb(2)/5, self.arb(28), 64)
        inverse = refined["preconditioner"](jac)
        assert inverse is not None
        self.flow.rows = self.project_rows(inverse, self.flow.rows)
        self.flow.weights = self.project_rows(inverse, self.flow.weights)
        self.bands, self.projection = upstream["spectral_tools"](
            free, model, bands, self.flow.weights)
        self.split = upstream["split"]
        self.size, self.scale = upstream["SIZE"], upstream["SCALE"]
        self.start_tiles = tuple(product(range(0, self.size, 128), repeat=2))
        self.window = self.flow.window
        self.statistics = Counter()
        self.local_budget = local_budget
        self.hull = refined["hull"]
        self.minimum_gap = {}

    def project_rows(self, inverse, rows):
        return tuple(tuple(self.dot(row, column) for column in zip(*rows, strict=True))
                     for row in inverse)

    def unpack_box(self, ticks):
        return tuple((self.arb(a)/self.scale).union(self.arb(b)/self.scale)
                     for a, b in ticks)

    @cache
    def masses(self, tile):
        return self.up["mass_bands"](self.bands(tile))

    def context(self, target, reference, box):
        point = (box[0].upper(), box[1].mid())
        jac, slopes = self.flow.enclosure(
            target, reference, box[0].union(point[0]), box[1], 64)
        endpoint = self.flow.taylor(self.up["midpoint_table"](target),
                                    self.up["midpoint_table"](reference), *point)
        offset = []
        ref_terms = []
        for row, weights, deriv in zip(self.flow.rows, self.flow.weights, slopes, strict=True):
            total = self.dot(row, endpoint)
            terms = []
            for q, weight in enumerate(weights):
                target_delta = sum((d-weight)*(b-b.mid())-weight*b.mid()
                                   for b, d in zip(target[q], deriv[q][:9], strict=True))
                total += 12 * target_delta - weight*sum(b.mid() for b in reference[q])
                terms.append(tuple((d-weight, b.mid()) for d, b in
                                   zip(deriv[q][9:], reference[q], strict=True)))
            offset.append(total)
            ref_terms.append(terms)
        return point, jac, offset, ref_terms

    def check(self, reference, target_projection, ref_tile, box, context):
        point, jac, offset, ref_terms = context
        ref_projection = self.projection.cell(*ref_tile)
        values = []
        for base, st, sr, derivatives in zip(
                offset, target_projection, ref_projection, ref_terms, strict=True):
            error = sum(coefficient*(mass-center)
                        for row, terms in zip(reference, derivatives, strict=True)
                        for mass, (coefficient, center) in zip(row, terms, strict=True))
            values.append(base+12*st+sr+error)
        # Evaluate at the upper w endpoint. When the first projected equation
        # is increasing in w, the w displacement cannot raise its upper bound.
        self.statistics["checks"] += 1
        if jac[0][0] > 0:
            w_displacement = max(self.arb(0), (box[0]-point[0]).upper())
            upper = (values[0]+jac[0][0]*w_displacement
                     +jac[0][1]*(box[1]-point[1])).upper()
            if upper < 0:
                self.record_gap("upper_boundary", -upper)
                return None
        image, _ = self.newton(box, point, values, jac, self.identity)
        for axis, (coordinate, bound) in enumerate(zip(box, image, strict=True)):
            if not coordinate.overlaps(bound):
                gap = max((coordinate.lower()-bound.upper()).lower(),
                          (bound.lower()-coordinate.upper()).lower())
                self.record_gap(f"separated_{axis}", gap)
                return None
        return tuple(v.intersection(m) for v, m in zip(box, image, strict=True))

    def record_gap(self, kind, gap):
        gap_ticks = self.up["endpoints"](gap)[0]
        previous = self.minimum_gap.get(kind, gap_ticks)
        self.minimum_gap[kind] = min(previous, gap_ticks)
        self.statistics[kind] += 1

    def visit(self, target, projection, ref_tile, box, context, reference, minimum_width, residual):
        width = ref_tile[2]
        narrowed = self.check(reference, projection, ref_tile, box, context)
        if narrowed is None:
            return
        if width <= 16:
            local = self.masses(ref_tile)
            narrowed = self.check(local, projection, ref_tile, box, context)
            if narrowed is None:
                return
            if (width in (8, minimum_width)
                    and self.local_used < self.local_budget):
                self.local_used += 1
                self.statistics["local_enclosures"] += 1
                context = self.context(target, local, narrowed)
                box, reference = narrowed, local
                narrowed = self.check(reference, projection, ref_tile, box, context)
                if narrowed is None:
                    return
        if width == minimum_width:
            residual.append([ref_tile, self.up["box_record"](narrowed)])
            return
        for child in self.split(ref_tile):
            self.visit(target, projection, child, narrowed, context, reference,
                       minimum_width, residual)

    def run_group(self, group, minimum_width):
        self.local_used = 0
        boxes = [self.unpack_box(ticks) for _, ticks in group]
        box = tuple(self.hull(column).intersection(window)
                    for column, window in zip(zip(*boxes, strict=True), self.window, strict=True))
        tables = [self.masses(cell) for cell, _ in group]
        target = [[self.hull(column) for column in zip(*species, strict=True)]
                  for species in zip(*tables, strict=True)]
        projection = tuple(self.hull(column)
                           for column in zip(*(self.projection.cell(*cell) for cell, _ in group)))
        context = self.context(target, self.global_reference, box)
        residual = []
        for i, j in self.start_tiles:
            self.visit(target, projection, (i, j, 128), box, context, self.global_reference,
                       minimum_width, residual)
        return residual
    def finish_cell(self, cell, ticks, group_residual):
        target = self.masses(cell)
        projection = self.projection.cell(*cell)
        original = self.unpack_box(ticks)
        residual = []

        def refine(tile, box):
            reference = self.masses(tile)
            context = self.context(target, reference, box)
            self.statistics["individual_enclosures"] += 1
            narrowed = self.check(reference, projection, tile, box, context)
            if narrowed is None:
                return
            if tile[2] == 1:
                if any(n.rad() < b.rad()/2 for n, b in zip(narrowed, box, strict=True)):
                    context = self.context(target, reference, narrowed)
                    self.statistics["individual_enclosures"] += 1
                    narrowed = self.check(reference, projection, tile, narrowed, context)
                    if narrowed is None:
                        return
                residual.append([tile, self.up["box_record"](narrowed)])
                return
            for child in self.split(tile):
                refine(child, narrowed)

        for tile, group_ticks in group_residual:
            group_box = self.unpack_box(group_ticks)
            if all(a.overlaps(b) for a, b in zip(original, group_box, strict=True)):
                refine(tile, tuple(a.intersection(b) for a, b in zip(original, group_box, strict=True)))
            else:
                self.statistics["separate_inherited_boxes"] += 1
        return residual


def main():
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--cell", type=int, nargs=2, metavar=("I", "J"),
                        help="Run a single input cell and retain all other cells as residual")
    parser.add_argument("--minimum-width", type=int, choices=(1, 2, 4, 8, 16, 32), default=16,
                        help="Minimum reference cell width in turns/1024")
    parser.add_argument("--local-budget", type=int, default=16,
                        help="Maximum additional local flow enclosures per group")
    parser.add_argument("--finish-individually", action="store_true",
                        help="Refine surviving groups one target cell at a time to reference width 1")
    args = parser.parse_args()
    if args.local_budget < 0:
        parser.error("--local-budget must be nonnegative")
    source = ROOT/"ch39-free-torus-newton-cover.py"
    assert sha256(source.read_bytes()).hexdigest() == UPSTREAM
    up = runpy.run_path(str(source))
    records, rank_ticks = read_candidate(args.candidate, up["digest"], up["SIZE"])
    if args.cell is not None and not any(tuple(args.cell) == cell[:2] for cell, _ in records):
        parser.error("--cell is outside the pinned representative list")
    up["ctx"].prec, up["ctx"].threads = 160, 1
    loaded = {}
    with patch.object(runpy, "run_path", up["source_loader"](loaded)):
        free = runpy.run_path(str(ROOT/"ch39-free-reference-chiral-gauge.py"))
        refined = runpy.run_path(str(ROOT/"ch39-refined-340-gauge.py"))
        assert len(loaded) == 37 and up["digest"](sorted(loaded.items())) == up["SOURCE_SHA"]
        search = Search(up, free, refined, rank_ticks, args.local_budget)
        residual, excluded = [], []
        residual_count = 0
        groups = defaultdict(list)
        for cell, ticks in records:
            if args.cell is not None and tuple(args.cell) != cell[:2]:
                residual.append([[cell], [[[0, 0, search.size], ticks]]])
                residual_count += 1
                continue
            groups[cell[0]//4, cell[1]//4].append((cell, ticks))
        for group in groups.values():
            result = search.run_group(group, args.minimum_width)
            cells = [cell for cell, _ in group]
            if not result:
                excluded.extend(cells)
            elif args.finish_individually:
                for cell, ticks in group:
                    final = search.finish_cell(cell, ticks, result)
                    if final:
                        residual.append([[cell], final])
                        residual_count += 1
                    else:
                        excluded.append(cell)
            else:
                residual.append([cells, result])
                residual_count += len(cells)
        excluded.sort()
        residual.sort()
    assert len(loaded) == 37 and up["digest"](sorted(loaded.items())) == up["SOURCE_SHA"]
    assert len(excluded)+residual_count == len(records)
    angle_pairs = 2*sum(len(cells)*sum(tile[2]**2 for tile, _ in leaves)
                        for cells, leaves in residual)
    report = {
        "candidate_sha256": CANDIDATE,
        "input_full_cells_sha256": FULL_CELLS,
        "dependencies_sha256": up["SOURCE_SHA"],
        "upstream_script_sha256": UPSTREAM,
        "angle_scale": search.size,
        "parameter_scale": search.scale,
        "minimum_width": args.minimum_width,
        "excluded_representatives": excluded,
        "excluded_representatives_sha256": up["digest"](excluded),
        "remaining_full_fine_cells": 2*residual_count,
        "local_budget": args.local_budget,
        "finish_individually": args.finish_individually,
        "target_area_upper": str(Fraction(2*residual_count, search.size**2)),
        "product_area_upper": str(Fraction(angle_pairs, search.size**4)),
        "residual": residual,
        "residual_sha256": up["digest"](residual),
        "smallest_gap_lower_ticks_by_test": search.minimum_gap,
        "checks": dict(search.statistics),
    }
    print(json.dumps(report, separators=(",", ":"), sort_keys=True))


if __name__ == "__main__":
    main()
