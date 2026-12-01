"""Refine the fixed free-reference joint cover with closed two-loop bounds."""
from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import runpy
from unittest.mock import patch

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import acb, acb_mat, arb, ctx

BASE = "01e1ccff6bb123a34067a87dbe833f62285148b9"
REPRESENTATIVE_SHA = "22143c214dee0fb1e49f221b5e8f21e681b2615b54fda1663b7b6c68b1b2568f"
FULL_SHA = "afe38f767b309bf5ce8c2b912e3abea852d2f047487b3683ea0cd962ad90abf6"
SIZE = 512
PARTS = 64
STEPS = 128
SCALE = 1 << 30
ROOT = Path(__file__).resolve().parent


def digest(value):
    return sha256(json.dumps(value, separators=(",", ":")).encode()).hexdigest()


def read_cover(path):
    with path.open(encoding="utf-8") as stream:
        report = json.loads([line for line in stream if line.strip()][-1])["cover"]
    reps = [tuple(cell) for cell in report["representative_cells"]]
    assert report["size"] == SIZE and report["full_undecided"] == 12276
    assert len(reps) == 6138 and reps == sorted(set(reps))
    assert all(0 <= i < SIZE//2 and 0 <= j < SIZE for i, j in reps)
    assert digest(reps) == REPRESENTATIVE_SHA
    assert digest(full_cover(reps)) == FULL_SHA
    return reps


def full_cover(reps):
    return sorted([*reps, *((SIZE-1-i, SIZE-1-j) for i, j in reps)])


def fixed_sources(loaded):
    run_path = runpy.run_path

    def checked(path, *args, **kwargs):
        path = Path(path).resolve()
        assert path.parent == ROOT
        if path.name not in loaded:
            loaded[path.name] = sha256(path.read_bytes()).hexdigest()
        return run_path(str(path), *args, **kwargs)

    return patch.object(runpy, "run_path", checked)


def integer_endpoints(value):
    """Round outward to a common exact integer scale for the overlap tests."""
    scaled = value*SCALE
    return (
        int(scaled.lower().floor().unique_fmpz()),
        int(scaled.upper().ceil().unique_fmpz()),
    )


class Exposure:
    def __init__(self, threshold_constructor, intervals, shift):
        self.bounds = threshold_constructor([v+shift for v in intervals]).bounds

    @staticmethod
    def at(bounds, tick):
        times, sums = bounds
        count = bisect_right(times, tick)
        return count, tick*count-sums[count]

    def dynamics(self, ticks):
        late, early = ([self.at(bounds, t) for t in ticks] for bounds in self.bounds)
        for (n0, e0), (_, e1), (_, f0), (n1, f1) in zip(
            late[:-1], late[1:], early[:-1], early[1:], strict=True
        ):
            yield arb(n0).union(n1), e0.union(f1), (e1-e0).union(f1-f0)


class GaugeWindows:
    def __init__(self, free, rows):
        self.rows = rows
        self.flow = free["flow"]
        self.high = free["square"]["charged"]["high"]
        self.probe = free["gauge"]["probe"]
        self.specs = [free["gauge"]["projection"](u) for u in rows]
        self.dot, self.pi = self.flow["dot"], self.flow["pi"]
        self.beta = [b/(2*self.pi) for b in self.flow["sm"]["BETA"]]
        self.species_beta = [[b/(2*self.pi) for b in beta]
                             for beta, _ in self.flow["species"]]
        self.sm = [[v/(8*self.pi**2) for v in row] for row in self.flow["sm"]["B"]]
        self.heavy = [[[v/(8*self.pi**2) for v in row] for row in matrix]
                      for _, matrix in self.flow["species"]]
        self.log32 = arb(32).log()
        self.step = arb(8)/STEPS
        self.ticks = [k*self.step-8 for k in range(STEPS+1)]
        self.lengths = [(12+arb(k)/PARTS)*arb(10).log() for k in range(PARTS+1)]
        # The signs give a barrier above 3 and enclose the prefix between endpoints.
        assert -self.beta[0]-sum(min(v, arb(0)) for v in self.sm[0])/3 < 0
        for k in (1, 2):
            assert -self.beta[k]-sum(max(v, arb(0)) for v in self.sm[k])/3 > 0
        advance = free["square"]["equal"]["taylor"]["advance"]
        beta = [-b for b in self.beta]
        sm = [[-v for v in row] for row in self.sm]
        ends = [self.flow["source"][:]]
        previous = arb(8)
        for length in self.lengths:
            ends.append(advance(ends[-1][:], length-previous, beta, sm, 48))
            previous = length
        self.prefix_states = ends[1:]

    @cache
    def prefix(self, a, b):
        left, right = self.prefix_states[a], self.prefix_states[b]
        assert all(v > 3 for v in (*left, *right))
        start, stop = self.lengths[a], self.lengths[b]
        initial = [x.union(y) for x, y in zip(left, right, strict=True)]
        g = [1/x for x in initial]
        correction = [x-s+(start-8)*beta
                      for x, s, beta in zip(left, self.flow["source"], self.beta, strict=True)]
        extra_time = arb(0).union(stop-start)
        projected = [self.dot(row, correction)-extra_time*self.dot(spec[0], g)/(8*self.pi**2)
                     for row, spec in zip(self.rows, self.specs, strict=True)]
        return start.union(stop), initial, projected

    def window(self, tables, box, reference):
        wa, wb, la, lb = box
        left_w = -arb(9)/20+arb(wa)/(20*PARTS)
        right_w = -arb(9)/20+arb(wb)/(20*PARTS)
        w = left_w.union(right_w)
        length, initial, prefix = self.prefix(la, lb)
        shifts = self.flow["mass_shifts"](w)
        exposures = []
        for row, shift in zip(tables, shifts, strict=True):
            assert len(row) == 117 and all(-8 < v+shift < 0 for v in row)
            assert self.high+shift > 0
            exposure = Exposure(self.flow["Thresholds"], row, shift)
            exposures.append(exposure.dynamics(self.ticks))

        correction = [arb(0) for _ in range(3)]
        integrated = [arb(0) for _ in self.rows]
        rate_bound = 10
        pad = arb(0, rate_bound*self.step)
        for k, dynamics in enumerate(zip(*exposures, strict=True)):
            counts, cumulative, durations = zip(*dynamics, strict=True)
            elapsed = self.ticks[k].union(self.ticks[k+1])+8
            inverse = [
                initial[i]-self.beta[i]*elapsed
                -self.dot([beta[i] for beta in self.species_beta], cumulative)
                +correction[i]+pad
                for i in range(3)
            ]
            assert all(x > 3 for x in inverse), (box, k, inverse)
            g = [1/x for x in inverse]
            for i in range(3):
                weak_rate = self.dot(self.sm[i], g)
                heavy_rates = [self.dot(matrix[i], g) for matrix in self.heavy]
                assert abs(weak_rate+self.dot(counts, heavy_rates)) < rate_bound
                correction[i] -= weak_rate*self.step+self.dot(durations, heavy_rates)
            difference = [x-y for x, y in zip(g, self.probe, strict=True)]
            for i, (sm, heavy, _) in enumerate(self.specs):
                integrated[i] += self.step*self.dot(sm, g)
                integrated[i] += self.dot(durations, [self.dot(v, difference) for v in heavy])

        mid_shifts = self.flow["mass_shifts"](w.mid())
        derivative = (0, 5/(1+5*w), -5/(1-5*w), -1/(1-w)-4/(1+4*w), 0)
        windows = []
        for i, (row, (_, _, weights), ref) in enumerate(
            zip(self.rows, self.specs, reference, strict=True)
        ):
            shift = self.dot(weights, mid_shifts)+self.dot(weights, derivative)*(w-w.mid())
            base = self.dot(row, self.flow["source"])-self.dot(row, self.beta)*length
            base += 117*(shift-self.log32*sum(weights))
            base += prefix[i]-integrated[i]/(8*self.pi**2)
            windows.append((-base-ref)/12)
        return np.asarray([integer_endpoints(x) for x in windows], dtype=np.int64)


def children(box):
    wa, wb, la, lb = box
    wm, lm = (wa+wb)//2, (la+lb)//2
    return [(*w, *length) for w, length in product(((wa, wm), (wm, wb)), ((la, lm), (lm, lb)))]


def matches(scores, members, windows):
    selected = scores[members]
    mask = np.all(
        (selected[:, :, 0] <= windows[:, 1]) & (windows[:, 0] <= selected[:, :, 1]),
        axis=1,
    )
    return members[mask]


def search(flow, tables, reference, scores, pending, stop_width):
    active = []
    audit = Counter()
    while pending:
        box, members = pending.pop()
        width = box[1]-box[0]
        window = flow.window(tables, box, reference)
        audit[width] += 1
        live = matches(scores, members, window)
        if len(live) == 0:
            continue
        if width == stop_width:
            active.append((box, live))
        else:
            pending.extend((sub, live) for sub in children(box))
    return active, audit


def live_members(active):
    return set().union(*(set(map(int, group)) for _, group in active))


def tile_tables(tower, model, bands, ref_logs, i, j, width):
    """Use the Hermitian Weyl bound on an entire closed tile."""
    half = arb.pi()*width/SIZE
    angles = [arb.pi()*(2*k+width)/SIZE for k in (i, j)]
    tables = []
    for q, reference in zip(bands, ref_logs, strict=True):
        fixed, moving = tower["fixed_and_moving"](model, q)
        phases = [acb(0, q*a).exp() for a in angles]
        for a, b, axis, weight in moving:
            fixed[a, a] += 1
            fixed[b, b] += 1
            fixed[a, b] = weight*phases[axis]
            fixed[b, a] = fixed[a, b].conjugate()
        levels = tower["ordered_eigenvalues"](fixed)
        outer = max(sum(a == r for a, _, _, _ in moving) for r in range(6))
        inner = max(sum(b == r for _, b, _, _ in moving) for r in range(6, 9))
        weight_upper = max(abs(weight).upper() for _, _, _, weight in moving)
        # ||Delta|| <= sqrt(max row sum * max column sum) on the off-diagonal block.
        motion = (arb(outer*inner).sqrt()*weight_upper*abs(q)*half).upper()
        logs = []
        for level, (lower, upper) in zip(levels, bands[q], strict=True):
            lo = max(lower, ((level-motion-arb(".00007"))/arb("1.001")).lower())
            hi = min(upper, (level+motion).upper())
            assert 0 < lo <= hi
            logs.append(lo.union(hi).log()/2-arb(32).log())
        tables.append(reference+12*logs)
    return tables


def refine(free, reps, local):
    model = free["same"]["load_model"]()
    tower = free["tower"]
    bands = tower["rank_bounds"](model)
    assert tuple(bands) == tuple(free["CHARGES"])
    assert len(set(reps) & free["same"]["magnetic_cover"](SIZE)) == 0
    rows = free["ROWS"][:3]
    flow = GaugeWindows(free, rows)
    weights = [spec[2] for spec in flow.specs]
    # The reference search has the same integrand as the baseline with fewer rows.
    ref_grid = free["SpectralProjection"](model, bands, 256, weights)
    reference = free["hull"]
    ref_cells = [ref_grid.cell(i, j, 1) for i, j in product(range(128), range(256))]
    ref_support = tuple(reference(values) for values in zip(*ref_cells, strict=True))
    del ref_grid, ref_cells
    target = free["SpectralProjection"](model, bands, SIZE, weights)
    scores = np.asarray(
        [[integer_endpoints(c) for c in target.cell(i, j, 1)] for i, j in reps],
        dtype=np.int64,
    )
    del target
    general = free["make_tables"](bands, bands)
    all_members = np.arange(len(reps), dtype=np.int64)
    coarse = PARTS//8
    initial_boxes = [((w, w+coarse, length, length+coarse), all_members)
                     for w, length in product(range(0, PARTS, coarse), repeat=2)]
    active, global_counts = search(flow, general, ref_support, scores, initial_boxes, 2)
    global_live = live_members(active)
    print("Global threshold candidate representatives:", len(global_live), flush=True)
    final = global_live
    local_counts = Counter()
    if local:
        ref_logs = [table[:9] for table in general]
        width = 8
        tiles = defaultdict(list)
        for box, members in active:
            groups = defaultdict(list)
            for idx in members:
                i, j = reps[idx]
                groups[i//width*width, j//width*width].append(idx)
            for cell, group in groups.items():
                tiles[cell].append((box, np.asarray(group, dtype=np.int64)))
        final = set()
        for (i, j), pending in sorted(tiles.items()):
            tables = tile_tables(tower, model, bands, ref_logs, i, j, width)
            remaining, audit = search(flow, tables, ref_support, scores, pending, 1)
            final.update(live_members(remaining))
            local_counts.update(audit)
        assert final <= global_live

    remaining_reps = sorted(reps[i] for i in final)
    excluded_reps = sorted(set(reps)-set(remaining_reps))
    return {
        "size": SIZE,
        "baseline": BASE,
        "baseline_full_cells": len(reps)*2,
        "baseline_full_sha256": FULL_SHA,
        "global_remaining_full_cells": len(global_live)*2,
        "excluded_full_cells": len(excluded_reps)*2,
        "excluded_full_sha256": digest(full_cover(excluded_reps)),
        "remaining_full_cells": len(remaining_reps)*2,
        "remaining_full_sha256": digest(full_cover(remaining_reps)),
        "excluded_area": str(Fraction(2*len(excluded_reps), SIZE**2)),
        "area_upper": str(Fraction(2*len(remaining_reps), SIZE**2)),
        "checked_global_boxes_by_width": sorted(global_counts.items()),
        "checked_local_boxes_by_width": sorted(local_counts.items()),
        "remaining_representatives": remaining_reps,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cover", type=Path, help="Pinned baseline --part cover --size 512 --cells stdout")
    parser.add_argument("--global-only", action="store_true", help="Stop before local threshold refinement")
    args = parser.parse_args()
    reps = read_cover(args.cover)
    ctx.prec = 160
    ctx.threads = 1
    loaded = {}
    with fixed_sources(loaded):
        free = runpy.run_path(str(ROOT / "ch39-free-reference-chiral-gauge.py"))
        report = refine(free, reps, not args.global_only)
    report["loaded_baseline_sources"] = len(loaded)
    source_digest = digest(sorted(loaded.items()))
    assert source_digest == "f18393f6479e7f4ef621565fb84fd4d74509eaf91913ce9092694a250a926f47"
    report["loaded_baseline_source_list_sha256"] = source_digest
    print(json.dumps(report, sort_keys=True, separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()
