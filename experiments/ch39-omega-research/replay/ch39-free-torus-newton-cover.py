"""Replay a Krawczyk exclusion cover for the thirteen-tower joint condition."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import runpy
from unittest.mock import patch

for key in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
            "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
BASE_SIZE = 512
SIZE = 2 * BASE_SIZE
BASE_SHA = "afafdfcb65db297cc719aa85832cf3ec2d618edc03ab8d839f552f51126daf20"
SOURCE_SHA = "f3991a496c4bcbaa521011590affb1ee8008a892ccc4c03addcb7f924ca84076"
CORNERS = tuple(product(range(2), repeat=2))
TILE_WIDTH = 16
FINAL_TILE_WIDTH = 4
SCALE = 1 << 40


def digest(data):
    return sha256(json.dumps(data, separators=(",", ":"), sort_keys=True).encode()).hexdigest()


def read_cover(path):
    report = json.loads(path.read_text(encoding="utf-8").rstrip().splitlines()[-1])
    reps = [tuple(cell) for cell in report["remaining_representatives"]]
    assert report["size"] == BASE_SIZE and len(reps) == 6038
    assert reps == sorted(set(reps))
    assert all(0 <= i < BASE_SIZE//2 and 0 <= j < BASE_SIZE for i, j in reps)
    assert report["remaining_full_sha256"] == BASE_SHA
    assert digest(sorted([*reps, *((BASE_SIZE-1-i, BASE_SIZE-1-j) for i, j in reps)])) == BASE_SHA
    return [(2*i, 2*j, 2) for i, j in reps]


def source_loader(loaded):
    original = runpy.run_path

    def load(path, *args, **kwargs):
        path = Path(path).resolve()
        assert path.parent == ROOT
        fingerprint = sha256(path.read_bytes()).hexdigest()
        assert loaded.setdefault(path.name, fingerprint) == fingerprint
        return original(str(path), *args, **kwargs)

    return load


def endpoints(value):
    scaled = value*SCALE
    return [int(scaled.lower().floor().unique_fmpz()), int(scaled.upper().ceil().unique_fmpz())]


def split(tile):
    i, j, width = tile
    half = width//2
    return [(i+a*half, j+b*half, half) for a, b in CORNERS]


def mass_bands(bands):
    return [[lo.union(hi).log()/2-arb(32).log() for lo, hi in row]
            for row in bands.values()]


def spectral_tools(free, model, bands, weights):
    spectral_projection = free["SpectralProjection"]
    fourier = free["fourier"]
    fixed_blocks = []
    for q in bands:
        fixed, moving = free["tower"]["fixed_and_moving"](model, q)
        base = acb_mat(fixed)
        for i, j, _, _ in moving:
            base[i, i] += 1
            base[j, j] += 1
        out_degree = max(sum(i == k for i, _, _, _ in moving) for k in range(6))
        in_degree = max(sum(j == k for _, j, _, _ in moving) for k in range(6, 9))
        eta = max(abs(weight).upper() for _, _, _, weight in moving)
        assert (out_degree, in_degree) == (2, 4)
        fixed_blocks.append((base, moving, arb(out_degree*in_degree).sqrt()*eta*abs(q)))

    def matrix(block, phases):
        base, moving, _ = block
        result = acb_mat(base)
        for i, j, axis, weight in moving:
            result[i, j] = weight*phases[axis]
            result[j, i] = result[i, j].conjugate()
        return result

    def target_bands(tile):
        i, j, width = tile
        half = arb.pi()*width/SIZE
        angles = [arb.pi()*(2*k+width)/SIZE for k in (i, j)]
        result = {}
        for (q, energy), block in zip(bands.items(), fixed_blocks, strict=True):
            levels = free["tower"]["ordered_eigenvalues"](
                matrix(block, [acb(0, q*t).exp() for t in angles]))
            motion = (block[2]*half).upper()
            local = []
            for level, (floor, cap) in zip(levels, energy, strict=True):
                lo = max(floor, ((level-motion-arb("0.00007"))/arb("1.001")).lower())
                hi = min(cap, (level+motion).upper())
                assert 0 < lo <= hi
                local.append((lo, hi))
            result[q] = local
        return result

    class TargetProjection(spectral_projection):
        """Use the public Laurent interpolation with on-demand corner determinants."""

        def __init__(self):
            self.size, self.weights = SIZE, weights
            self.surfaces, self.floors, self.losses = [], [], []
            log32 = arb(32).log()
            self.normalization = [9*log32*sum(row) for row in weights]
            with patch.dict(fourier.__globals__, {"N": 8}):
                for q, row in bands.items():
                    fixed, moving = free["tower"]["fixed_and_moving"](model, q)
                    _, curvature = fourier(fixed, moving, q, arb(0))
                    self.surfaces.append((None, curvature))
                    self.floors.append(sum(lo.log() for lo, _ in row).exp().lower())
                    self.losses.append(sum((arb("1.001")+arb("0.00007")/lo).log()
                                           for lo, _ in row).upper())

        @cache
        def vertex(self, i, j):
            angles = [2*arb.pi()*k/self.size for k in (i, j)]
            values = []
            for q, block in zip(bands, fixed_blocks, strict=True):
                det = matrix(block, [acb(0, q*t).exp() for t in angles]).det()
                assert det.imag.contains(0) and det.real > 0
                values.append(det.real.log())
            return tuple(values)

        @cache
        def cell(self, i, j, width):
            result = super().cell(i, j, width)
            return tuple(v-c for v, c in zip(result, self.normalization, strict=True))

    return target_bands, TargetProjection()


def flow_with_sensitivities(refined, free):
    class Flow(refined["GaugeFlow"]):
        def sensitivity(self, w, initial, dt, grid, events, samples, reference_derivatives):
            parent = super().sensitivity
            jacobian = parent(w, initial, dt, grid, events, samples, False)
            # With the original counts and state tubes, select all threshold
            # responses. Undo the selection trick by weighting targets by 12.
            all_events = [[(event, 1) for event, _ in row] for row in events]
            responses = parent(w, initial, dt, grid, all_events, samples, True)
            assert all([copies for _, copies in row] == [12]*9+[1]*9 for row in events)
            return jacobian, responses
    return Flow(free)


def midpoint_table(bands):
    return [[v.mid() for v in row] for row in bands]


def taylor_offset(flow, target, reference, point, responses, dot):
    """F at the parameter midpoint minus the two compensated mass projections."""
    center_target = midpoint_table(target)
    center_reference = midpoint_table(reference)
    endpoint = flow.taylor(center_target, center_reference, *point)
    result = []
    for row, weights, slopes in zip(flow.rows, flow.weights, responses, strict=True):
        offset = dot(row, endpoint)
        for q, weight in enumerate(weights):
            for multiplicity, table, center, derivatives in (
                (12, target[q], center_target[q], slopes[q][:9]),
                (1, reference[q], center_reference[q], slopes[q][9:]),
            ):
                offset += multiplicity*sum(
                    (d-weight)*(bounds-anchor)-weight*anchor
                    for d, bounds, anchor in zip(derivatives, table, center, strict=True))
        result.append(offset)
    return result


def box_record(box):
    return [endpoints(x) for x in box]


class Search:
    def __init__(self, refined, flow, target_bands, target, reference, support):
        self.refined = refined
        self.flow = flow
        self.target_bands = target_bands
        self.target = target
        self.reference = reference
        self.support = support
        self.trace = []

    def test(self, tile, table, members, box, check_children):
        point = tuple(v.mid() for v in box)
        jacobian, responses = self.flow.enclosure(table, self.reference, *box, 64)
        inverse = self.refined["preconditioner"](jacobian)
        if inverse is None:
            self.trace.append([tile, box_record(box), None, [], []])
            return members, box
        dot = self.refined["dot"]
        offset = taylor_offset(self.flow, table, self.reference, point, responses, dot)

        def check(cell):
            values = [a+b+12*c for a, b, c in
                      zip(offset, self.support, self.target.cell(*cell), strict=True)]
            image, _ = self.refined["newton"](box, point, values, jacobian, inverse)
            for axis, (coordinate, bound) in enumerate(zip(box, image, strict=True)):
                if not coordinate.overlaps(bound):
                    gap = max((coordinate.lower()-bound.upper()).lower(),
                              (bound.lower()-coordinate.upper()).lower())
                    gap_ticks = endpoints(gap)[0]
                    assert gap_ticks > 0
                    return [cell, axis, gap_ticks], None
            return None, tuple(v.intersection(m) for v, m in zip(box, image, strict=True))

        excluded = []
        group_certificate, _ = check(tile)
        if group_certificate is not None:
            self.trace.append([tile, box_record(box), group_certificate, [], []])
            return [], None

        remaining, boxes = [], []
        for cell in members:
            certificate, inside = check(cell)
            if certificate is not None:
                excluded.append(certificate)
                continue
            candidates = split(cell) if check_children and cell[2] == 2 else [cell]
            for child in candidates:
                if child != cell:
                    certificate, inside = check(child)
                    if certificate is not None:
                        excluded.append(certificate)
                        continue
                remaining.append(child)
                boxes.append(inside)
        narrowed = (tuple(self.refined["hull"](column) for column in zip(*boxes, strict=True))
                    if boxes else None)
        self.trace.append([tile, box_record(box), None, excluded,
                           box_record(narrowed) if narrowed is not None else []])
        return remaining, narrowed

    def visit(self, tile, members, box):
        if not members:
            return []
        table = mass_bands(self.target_bands(tile))
        width = tile[2]
        leaf = width == FINAL_TILE_WIDTH
        for sweep in range(3 if leaf else 2):
            members, narrowed = self.test(tile, table, members, box, leaf and sweep == 0)
            if not members:
                return []
            stalled = all(v.rad() > u.rad()*arb("0.85")
                          for v, u in zip(narrowed, box, strict=True))
            box = narrowed
            if stalled:
                break
        if leaf:
            return [(cell, tile, box_record(box)) for cell in members]
        remaining = []
        for child in split(tile):
            i, j, width = child
            group = [cell for cell in members if i <= cell[0] < i+width and j <= cell[1] < j+width]
            remaining.extend(self.visit(child, group, box))
        return remaining


def cover(reps, free, refined, tile_limit):
    model = free["same"]["load_model"]()
    bands = free["tower"]["rank_bounds"](model)
    assert tuple(bands) == tuple(free["CHARGES"])
    flow = flow_with_sensitivities(refined, free)
    # Earlier switch times give smaller components by comparison of cooperative flows.
    assert all(v >= 0 for row in flow.b for v in row)
    assert all(v >= 0 for matrix in flow.m for row in matrix for v in row)
    assert all(flow.m0[i][j] >= 0 for i, j in product(range(3), repeat=2) if i != j)
    reference = mass_bands(bands)
    support = flow.reference_support(model, bands)
    target_bands, target = spectral_tools(free, model, bands, flow.weights)
    search = Search(refined, flow, target_bands, target, reference, support)
    groups = defaultdict(list)
    for cell in reps:
        i, j, _ = cell
        groups[i//TILE_WIDTH*TILE_WIDTH, j//TILE_WIDTH*TILE_WIDTH, TILE_WIDTH].append(cell)
    remaining = []
    for number, (tile, members) in enumerate(sorted(groups.items()), start=1):
        if tile_limit is None or number <= tile_limit:
            remaining.extend(search.visit(tile, members, flow.window))
        else:
            remaining.extend((cell, None, box_record(flow.window)) for cell in members)

    # Expand mixed widths to one grid. Reflect both coordinates on the angle torus.
    fine = {(i+a, j+b) for (i, j, w), _, _ in remaining for a, b in product(range(w), repeat=2)}
    baseline = {(i+a, j+b) for i, j, w in reps for a, b in product(range(w), repeat=2)}
    assert fine <= baseline and len(fine) == sum(cell[2]**2 for cell, _, _ in remaining)

    def reflected(cells):
        return sorted([*cells, *((SIZE-1-i, SIZE-1-j) for i, j in cells)])

    return {
        "baseline_size": BASE_SIZE,
        "baseline_full_cells": 2*len(reps),
        "baseline_full_cells_sha256": BASE_SHA,
        "base_tile_limit": tile_limit,
        "proof_boxes": len(search.trace),
        "fine_size": SIZE,
        "remaining_full_fine_cells": 2*len(fine),
        "remaining_full_fine_sha256": digest(reflected(fine)),
        "excluded_full_fine_cells": 2*(len(baseline)-len(fine)),
        "excluded_full_fine_sha256": digest(reflected(baseline-fine)),
        "area_upper": str(Fraction(2*len(fine), SIZE**2)),
        "trace_parameter_scale": SCALE,
        "trace_sha256": digest(search.trace),
        "remaining_sha256": digest(sorted(remaining)),
        "remaining": sorted(remaining),
        "trace": search.trace,
    }


def main():
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cover", type=Path, help="Baseline stdout ending in the 12,076-cell JSON")
    parser.add_argument("--tile-limit", type=int, help="Process this many initial tiles and retain the rest")
    args = parser.parse_args()
    assert args.tile_limit is None or args.tile_limit > 0
    reps = read_cover(args.cover)
    ctx.prec, ctx.threads = 160, 1
    loaded = {}
    with patch.object(runpy, "run_path", source_loader(loaded)):
        free = runpy.run_path(str(ROOT/"ch39-free-reference-chiral-gauge.py"))
        refined = runpy.run_path(str(ROOT/"ch39-refined-340-gauge.py"))
        assert len(loaded) == 37 and digest(sorted(loaded.items())) == SOURCE_SHA
        report = cover(reps, free, refined, args.tile_limit)
    assert len(loaded) == 37 and digest(sorted(loaded.items())) == SOURCE_SHA
    report["source_count"] = len(loaded)
    report["source_list_sha256"] = SOURCE_SHA
    print(json.dumps(report, separators=(",", ":"), sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
