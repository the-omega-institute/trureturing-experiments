"""Certify joint gauge exclusion over the fixed seven-cell crossing remainder."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, product
import json
import os
from pathlib import Path
import runpy
import sys

for name in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
STRIP_SOURCE = "d78d4f2e20c3616803c615b1c55e90e652eed7152a9ab826435b81b5d110bac1"
STRIP_DATA = "a5cceeb7cf3d8d0db4e6cb6e18739be9997e873056f83eae11cf2e95d5deb9e0"
GRID, FINE, SCALE, TICKS = 1024, 32768, 32, 10**12
TARGETS = {
    (248, 764, 4): (16, 16384), (248, 768, 4): (33, 3328),
    (252, 764, 4): (63, 12624), (252, 768, 4): (5, 320),
    (256, 764, 4): (26, 5936), (260, 764, 4): (40, 5296),
    (260, 768, 4): (14, 1056),
}


def hull(values):
    values = tuple(values)
    return min(v.lower() for v in values).union(max(v.upper() for v in values))


def box_hull(boxes):
    return [[min(a for a, _ in axis), max(b for _, b in axis)]
            for axis in zip(*boxes, strict=True)]


def bounds(rectangles):
    return tuple(v for lo, hi in ((0, 1), (2, 3))
                 for v in (min(r[lo] for r in rectangles), max(r[hi] for r in rectangles)))


def tile_rect(tile):
    x, y, width = tile
    return x*SCALE, (x+width)*SCALE, y*SCALE, (y+width)*SCALE


def read_inputs(parent, strip_path):
    source = ROOT / "ch39-all-strength-crossing-strip.py"
    assert sha256(source.read_bytes()).hexdigest() == STRIP_SOURCE
    strip = runpy.run_path(str(source))
    diagonal = strip["load"]("ch39-all-strength-diagonal-sixteen.py", strip["DIAGONAL_SHA"])
    refiner = strip["load"]("ch39-all-strength-refined-joint-cells.py", diagonal["REFINER_SHA"])
    upstream = strip["load"](refiner["SOURCE"], refiner["SOURCE_SHA"])
    parent_report, parent_rows = strip["read_cover"](parent, diagonal, refiner)
    raw = strip_path.read_bytes()
    assert sha256(raw).hexdigest() == STRIP_DATA
    records = [json.loads(line) for line in raw.splitlines()]
    summary = records[-1]
    assert summary["kind"] == "summary" and summary["input_sha256"] == strip["INPUT_SHA"]
    assert summary["source_sha256"] == {
        key: value for key, value in parent_report["source_sha256"].items()
        if key != refiner["SOURCE"]
    }
    target_records = {tuple(r["target"]): r for r in records if r["kind"] == "target"}
    assert set(target_records) == set(parent_rows)
    rows = {}
    for tile, row in target_records.items():
        inherited = parent_rows[tile]
        assert row["original_rectangles"] == inherited["target_closed_rectangles"]
        old = row["excluded_rectangles"]
        groups = row["remaining"]
        new = [r for part in groups for r in part["rectangles"]]
        all_rects = old + new
        assert all(not strip["overlap"](a, b) for a, b in combinations(all_rects, 2))
        # Inclusion and equality of areas imply equality of the two finite
        # unions of nondegenerate closed rectangles, including their edges.
        assert all(any(strip["intersection"](r, p) == tuple(r)
                       for p in row["original_rectangles"]) for r in all_rects)
        assert strip["area"](all_rects) == strip["area"](row["original_rectangles"])
        if new:
            assert (len(new), strip["area"](new)) == TARGETS[tile]
            for part in groups:
                assert all(strip["intersection"](r, tile_rect(part["tile"])) == tuple(r)
                           for r in part["rectangles"])
            rows[tile] = (groups, inherited["reference_parameter_branches"])
    assert set(rows) == set(TARGETS)
    assert summary["strip_area_upper"] == "2809/33554432"
    global_before = Fraction(summary["global_target_area_upper"])
    assert global_before == Fraction(50361, 33554432)
    assert global_before == Fraction(parent_report["target_area_upper"]) - sum(
        Fraction(2*strip["area"](row["excluded_rectangles"]), FINE**2)
        for row in target_records.values())
    return strip, upstream, refiner, parent_report["source_sha256"], rows, global_before


class Spectra:
    """Rectangular Weyl bands and correlated log determinants on closed angles."""

    def __init__(self, gauge, spectral):
        free = gauge.pure.free
        model = free["same"]["load_model"]()
        # Reuse the already certified global floors and interpolation constants.
        self.projection = gauge.direct_projection
        self.pure = gauge.pure
        self.blocks = []
        self.eigenvalues = free["tower"]["ordered_eigenvalues"]
        self.mass_bands = spectral["mass_bands"]
        self.global_bands = gauge.bands((0, 0, GRID))
        for q in free["CHARGES"]:
            fixed, moving = free["tower"]["fixed_and_moving"](model, q)
            for i, j, _, _ in moving:
                fixed[i, i] += 1
                fixed[j, j] += 1
            self.blocks.append((q, fixed, moving))

    @cache
    def vertex(self, x, y):
        if x % SCALE == y % SCALE == 0:
            return self.projection.vertex(x//SCALE, y//SCALE)
        return tuple(self.matrix(block, x, y).det().real.log() for block in self.blocks)

    @staticmethod
    def matrix(block, x, y):
        q, fixed, moving = block
        angles = [acb(0, 2*arb.pi()*q*k/FINE).exp() for k in (x, y)]
        matrix = acb_mat(fixed)
        for i, j, axis, value in moving:
            matrix[i, j] = value*angles[axis]
            matrix[j, i] = matrix[i, j].conjugate()
        return matrix

    @cache
    def logs(self, rect):
        a, b, c, d = rect
        width = max(b-a, d-c)
        if width > FINE//4:
            return self.mass_bands(self.global_bands)
        entries = {}
        for block in self.blocks:
            q, _, moving = block
            norm = arb(8).sqrt()*max(abs(value).upper() for _, _, _, value in moving)
            motion = (norm*abs(q)*arb.pi()*width/FINE).upper()
            levels = self.eigenvalues(self.matrix(block, arb(a+b)/2, arb(c+d)/2))
            entries[q] = [
                (max(floor, ((energy-motion-arb("0.00007"))/arb("1.001")).lower()),
                 min(cap, (energy+motion).upper()))
                for energy, (floor, cap) in zip(levels, self.global_bands[q], strict=True)
            ]
            assert all(0 < lo <= hi for lo, hi in entries[q])
        return self.mass_bands(entries)

    @cache
    def scores(self, rect):
        a, b, c, d = rect
        width = max(b-a, d-c)
        if width > FINE//4:
            return self.pure_support
        vertices = [self.vertex(x % FINE, y % FINE) for x, y in product((a, b), (c, d))]
        half = arb.pi()*width/FINE
        independent, errors = [], []
        p = self.projection
        for values, (_, curvature), floor, loss in zip(
                zip(*vertices), p.surfaces, p.floors, p.losses, strict=True):
            low = min(v.lower() for v in values).exp().lower()
            high = max(v.upper() for v in values).exp().upper()
            eps = (curvature*half**2).upper()
            floor_det = max(floor, (low-eps).lower())
            independent.append(floor_det.log().union((high+eps).log()) + (-loss).union(0))
            small = max((1-eps/low).lower(), (floor/high).lower())
            large = (1+eps/low).log()+(high/low).log()**2/8
            errors.append((small.log()-loss).union(large))
        dot = self.pure.free["flow"]["dot"]
        return tuple((hull(dot(w, corner) for corner in vertices)+dot(w, errors))
                     .intersection(dot(w, independent))/2-normalization
                     for w, normalization in zip(p.weights, p.normalization, strict=True))


def subdivide(tile):
    x, y, width = tile
    half = width//2
    assert half
    return [(x+a, y+b, half) for a, b in product((0, half), repeat=2)]


def merge_logs(tables):
    return [[hull(rank) for rank in zip(*species, strict=True)]
            for species in zip(*tables, strict=True)]


class Search:
    def __init__(self, gauge, spectral, upstream, strip):
        self.gauge = gauge
        self.spectral = spectral
        self.spectra = Spectra(gauge, spectral)
        self.spectra.pure_support = gauge.direct_support
        self.upstream = upstream
        self.homotopy = upstream["source"]("light-yukawa-full-magnetic-rectangles")
        self.light = upstream["source"]("light-yukawa-magnetic-targets")
        self.audit_partition = upstream["source"]("light-yukawa-global-cover")["partition_units"]
        self.strip = strip
        self.emit = strip["emit"]
        self.area = strip["area"]
        self.counts = Counter()
        self.gaps = {}
        self.floor = None

    def context(self, target, refs, box, slab, local):
        self.counts["contexts"] += 1
        g = self.gauge
        w, length = tuple(self.upstream["ball"](*p).intersection(v)
                          for p, v in zip(box, g.flow.window, strict=True))
        point = w.upper(), length.mid()
        tar = self.spectra.logs(target)
        # Any collection of reference cells can share a single integral tube.
        ref = (merge_logs([self.spectra.logs(tile_rect(tile)) for tile in refs])
               if local else g.all_logs)
        jac, responses = g.pure.enclosure(tar, ref, w, length, 64)
        center = self.spectral["midpoint_table"]
        mid_tar, mid_ref = center(tar), center(ref)
        endpoint = g.pure.taylor(mid_tar, mid_ref, *point)
        strength = self.upstream["strength_ball"](slab)
        _, feedback, floor = self.homotopy["normalized_feedback"](
            g.pure, self.light, tar, ref, (w, length), g.rows, strength)
        self.floor = floor if self.floor is None else min(self.floor, floor)
        offsets, corrections = [], []
        for row, weights, slopes, extra in zip(g.rows, g.weights, responses, feedback, strict=True):
            offsets.append(g.dot(row, endpoint) + strength*extra - sum(
                weight*(12*sum(t)+sum(r))
                for weight, t, r in zip(weights, mid_tar, mid_ref, strict=True)))
            corrections.append([
                (tuple(d-weight for d in deriv[:9]), tuple(d-weight for d in deriv[9:]))
                for weight, deriv in zip(weights, slopes, strict=True)])
        return point, jac, offsets, corrections, tar, ref, mid_tar, mid_ref

    def check(self, target, tile, box, context, local_rank):
        self.counts["checks"] += 1
        g = self.gauge
        point, jac, offsets, corrections, tar, ref, mid_tar, mid_ref = context
        reference = tile_rect(tile)
        ts = self.spectra.scores(target)
        rs = self.spectra.scores(reference)
        if local_rank:
            tar = [[a.intersection(b) for a, b in zip(row, sub, strict=True)]
                   for row, sub in zip(tar, self.spectra.logs(target), strict=True)]
            ref = [[a.intersection(b) for a, b in zip(row, sub, strict=True)]
                   for row, sub in zip(ref, self.spectra.logs(reference), strict=True)]
        values = []
        for off, c, a, b in zip(offsets, corrections, ts, rs, strict=True):
            error = sum(12*g.dot(ct, [x-y for x, y in zip(t, tm, strict=True)])
                        +g.dot(cr, [x-y for x, y in zip(r, rm, strict=True)])
                        for (ct, cr), t, tm, r, rm in zip(c, tar, mid_tar, ref, mid_ref, strict=True))
            values.append(off+12*a+b+error)
        # The anchored mean-value term and I-J form two enclosures of the
        # same projected residual. The latter retains cancellation with x.
        domain = [self.upstream["ball"](*p).intersection(v)
                  for p, v in zip(box, g.flow.window, strict=True)]
        delta = [d-p for d, p in zip(domain, point, strict=True)]
        residual = g.bounds(v+g.dot(row, delta) for v, row in zip(values, jac, strict=True))
        gap = max(max(lo, -hi) for lo, hi in residual)
        if gap > 0:
            return None, {"residual_e12": residual, "gap_e12": gap, "method": "residual"}
        image = g.bounds(point[i]-v+sum((int(i == j)-d)*delta[j]
                                         for j, d in enumerate(row))
                         for i, (v, row) in enumerate(zip(values, jac, strict=True)))
        narrower = self.upstream["intersect_ticks"](box, image)
        gap = max(lo-hi for lo, hi in narrower)
        if gap > 0:
            return None, {"image_e12": image, "gap_e12": gap, "method": "residual-from-image"}
        return narrower, {"image_e12": image}

    def visit(self, target, original, current, box, context, width, records, leaves):
        narrowed, proof = self.check(target, current, box, context, current[2] <= 32)
        if narrowed is None:
            method, gap = proof["method"], proof["gap_e12"]
            self.gaps[method] = min(gap, self.gaps.get(method, gap))
            self.counts["excluded_reference_width_"+str(current[2])] += 1
        records.append((original, current, box, narrowed, proof))
        if narrowed is None or current[2] <= width:
            leaves.append(current)
            return [] if narrowed is None else [(current, narrowed)]
        return [result for child in subdivide(current)
                for result in self.visit(target, original, child, narrowed,
                                         context, width, records, leaves)]

    def refine(self, target, branches, slab, width, sweeps, *, localized=False):
        pending = branches
        for sweep in range(sweeps):
            if not pending:
                break
            tiles = sorted({tile for tile, _ in pending})
            box = box_hull([b for _, b in pending])
            context = self.context(target, tiles, box, slab, local=localized or sweep > 0)
            records = []
            new = []
            for tile, incoming in pending:
                leaves = []
                new.extend(self.visit(target, tile, tile, incoming, context, width, records, leaves))
                self.audit_partition(leaves, tile)
            self.emit(dict(kind="reference_sweep", target=target, strength=list(map(str, slab)),
                           sweep=sweep, context_box_e12=box, context_reference_tiles=tiles,
                           reference_width=width, checks=records))
            if new == pending:
                break
            pending = new
        return pending

    def local_refinement(self, target, incoming, slab, width):
        # Separate the remaining components before building another flow tube.
        # Width 16 gives a common parent to the reference children from each group.
        span = 16
        groups = defaultdict(list)
        for tile, box in incoming:
            x, y, side = tile
            assert side <= span
            groups[x//span, y//span].append((tile, box))
        return [leaf for _, children in sorted(groups.items())
                for leaf in self.refine(target, children, slab, width, 3, localized=True)]


def stages(search, rows, args):
    area = search.area
    remaining = []
    for y in sorted({tile[1] for tile in rows}):
        row_tiles = [tile for tile in sorted(rows) if tile[1] == y]
        slab_values = search.strip["SLABS"]
        row_rect = bounds([tile_rect(tile) for tile in row_tiles])
        shared = {}
        for slab in slab_values:
            entries = defaultdict(list)
            for tile in row_tiles:
                for ref, box, interval in rows[tile][1]:
                    if tuple(map(Fraction, interval)) == slab:
                        entries[tuple(ref)].append(box)
            shared[slab] = search.refine(
                row_rect, [(ref, box_hull(boxes)) for ref, boxes in sorted(entries.items())],
                slab, 64, 2)
        for tile in row_tiles:
            groups, branches = rows[tile]
            rects = [tuple(rect) for group in groups for rect in group["rectangles"]]
            incoming = {}
            strip_hull = box_hull([box for group in groups for box in group["parameters_e12"]])
            for slab in slab_values:
                original = {tuple(ref): box for ref, box, interval in branches
                            if tuple(map(Fraction, interval)) == slab}
                incoming[slab] = []
                for ref, box in shared[slab]:
                    narrowed = search.upstream["intersect_ticks"](original[ref], box)
                    narrowed = search.upstream["intersect_ticks"](narrowed, strip_hull)
                    if all(a <= b for a, b in narrowed):
                        incoming[slab].append((ref, narrowed))
            cell_rect = tile_rect(tile)
            cell = {slab: search.refine(cell_rect, incoming[slab], slab, 32, 2)
                    for slab in slab_values}
            if any(cell.values()):
                for slab in slab_values:
                    cell[slab] = search.refine(cell_rect, cell[slab], slab, 16, 2,
                                               localized=True)
                    cell[slab] = search.local_refinement(cell_rect, cell[slab], slab,
                                                         args.reference_width)
            counts = Counter()
            if not any(cell.values()):
                counts["whole_cell"] = len(rects)
            if any(cell.values()):
                for group in groups:
                    local_rects = [tuple(r) for r in group["rectangles"]]
                    group_rect = bounds(local_rects)
                    group_live = {}
                    for slab in slab_values:
                        contracted = []
                        for ref, branch_box in cell[slab]:
                            overlaps = [search.upstream["intersect_ticks"](branch_box, old)
                                        for old in group["parameters_e12"]]
                            live = [box for box in overlaps if all(a <= b for a, b in box)]
                            if live:
                                contracted.append((ref, box_hull(live)))
                        group_live[slab] = search.local_refinement(
                            group_rect, contracted, slab, args.reference_width)
                    if not any(group_live.values()):
                        counts["group"] += len(local_rects)
                    if any(group_live.values()):
                        for rect in local_rects:
                            live = {str(slab[0]): search.local_refinement(
                                rect, group_live[slab], slab, args.reference_width)
                                    for slab in slab_values}
                            if any(live.values()):
                                remaining.append((tile, rect, live))
                            else:
                                counts["rectangle"] += 1
            new = [r for owner, r, _ in remaining if owner == tile]
            assert len(rects) - len(new) == sum(counts.values())
            search.emit(dict(kind="target", target=tile, original_rectangles=len(rects),
                             remaining_rectangles=len(new), remaining_units=area(new),
                             removed_units=area(rects)-area(new), exclusion_level=counts))
            print("target", tile, "remaining", len(new), area(new), file=sys.stderr, flush=True)
    return remaining


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("strip", type=Path)
    parser.add_argument("--reference-width", type=int, choices=(2, 4, 8, 16), default=4)
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    strip, upstream, refiner, pins, rows, global_before = read_inputs(args.parent, args.strip)
    with redirect_stdout(sys.stderr):
        gauge, used_pins = refiner["local_gauge"](upstream, pins)
    spectral = upstream["source"]("free-torus-newton-cover")
    search = Search(gauge, spectral, upstream, strip)
    remaining = stages(search, rows, args)
    units = strip["area"]([r for _, r, _ in remaining])
    pair_units = sum(strip["area"]([r])*sum(
        Fraction(tile[2]**2, 2) for branches in live.values() for tile, _ in branches)
        for _, r, live in remaining)
    target_area = Fraction(2*units, FINE**2)
    joint_measure = Fraction(2*pair_units, FINE**2*GRID**2)
    removed = Fraction(2809, 33554432)-target_area
    assert 0 <= joint_measure <= target_area
    search.emit(dict(kind="summary", parent_sha256=strip["INPUT_SHA"], strip_sha256=STRIP_DATA,
              source_sha256=used_pins, checks=search.counts, gaps_e12=search.gaps,
              inverse_alpha_lower_e12=search.floor,
              target_area_two_signs=str(target_area),
              global_target_area_two_signs=str(global_before-removed),
              angle_pair_strength_measure_two_signs=str(joint_measure),
              remaining=remaining))


if __name__ == "__main__":
    main()
