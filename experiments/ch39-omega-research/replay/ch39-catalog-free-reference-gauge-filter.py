"""Replay a gauge-only exclusion for the fixed free-reference catalogue."""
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
import re
from runpy import run_path

for variable in (
    "BLIS_NUM_THREADS", "GOTO_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
    "OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
):
    os.environ[variable] = "1"

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
BASELINE = "01e1ccff6bb123a34067a87dbe833f62285148b9"
EXPECTED = (
    (3376, "cb0bb6388aa9716b1b8aa1bcfcb0fdb37477d6d6ce7dc37e3019af8289ac5436"),
    (249, "fe050263241b0579c0c53aa4faffa0769528d8d2050e58723ca18ec9700dc3a6"),
)
HEIGHT_SHAS = (
    "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef",
    "845ab8056696d8f11d5fdd8d7128e34f872135925b8698263e564eb612ccf15b",
)
GRID_SHAS = (
    "b6b457db4bcd9ee39d1f5ea8e38bad1979e6ce670f8c528c69e183049f493986",
    "e68b58b607270812e15ffd36b062078d1168b012eed4fbc33157971ad756787e",
)
COVER_SHA = "afe38f767b309bf5ce8c2b912e3abea852d2f047487b3683ea0cd962ad90abf6"
SIZE = 512
PARTS = 8
TILE = 16
STEPS = 256
DEPTH = 3
KNOWN_GAUGE = {34}

ctx.prec = 160
ctx.threads = 1
free = run_path(str(ROOT / "ch39-free-reference-chiral-gauge.py"))
zeros = run_path(str(ROOT / "ch39-free-reference-real-zero-candidates.py"))
flow, tower, same = (free[k] for k in ("flow", "tower", "same"))
dot, pi = flow["dot"], flow["pi"]
charges = free["CHARGES"]
rows = free["ROWS"]
hull = free["hull"]


def digest(data):
    return sha256(zeros["compact"](data)).hexdigest()


def catalogue(cover_path, extension_path=None):
    cover = zeros["read_cover"](cover_path)
    assert digest(sorted(cover)) == COVER_SHA
    prior_magnetic = same["magnetic_cover"](SIZE)
    assert not cover & prior_magnetic
    slopes = zeros["arb_slopes"]()
    floors = zeros["integer_slope_floors"]()
    if extension_path is None:
        extension, counts = zeros["extension_codes"]()
        assert counts == [72152, 77152]
    else:
        raw = extension_path.read_bytes()
        assert len(raw) == 12*5000 and sha256(raw).hexdigest() == HEIGHT_SHAS[1]
        extension = [int.from_bytes(raw[i:i+12], "big") for i in range(0,len(raw),12)]
    batches = (zeros["frozen_codes"](), extension)
    start = 1
    candidates = {}
    for batch, (codes, (count, expected_sha)) in enumerate(zip(batches, EXPECTED, strict=True)):
        report, indices = zeros["scan"](start, codes, cover, slopes, floors)
        assert report["candidates"] == count and digest(indices) == expected_sha
        assert report["height_codes_sha256"] == HEIGHT_SHAS[batch]
        assert report["packed_cells_sha256"] == GRID_SHAS[batch]
        for index in indices:
            height = zeros["height_ball"](codes[index-start])
            turns = [height*s for s in slopes]
            lifts = [zeros["arb_cell"](x*SIZE, index, q)
                     for x, q in zip(turns, (724, 804), strict=True)]
            cell = tuple(k % SIZE for k in lifts)
            assert cell in cover
            phases = [(x-k//SIZE)*(2*pi) for x, k in zip(turns, lifts, strict=True)]
            representative = cell
            if cell[0] >= SIZE//2:
                representative = tuple(SIZE-1-k for k in cell)
                phases = [-x for x in phases]
            candidates[index] = (cell, representative, phases)
        start += len(codes)
    assert len(candidates) == 3625 and KNOWN_GAUGE <= candidates.keys()
    return cover, candidates


def energy_at_angles(model, bands, candidates):
    """Apply the published light Schur bounds to the exact height balls."""
    matrices = []
    for charge in charges:
        fixed, moving = tower["fixed_and_moving"](model, charge)
        for a, b, _, _ in moving:
            fixed[a, a] += 1
            fixed[b, b] += 1
        matrices.append((fixed, moving))
    entries = {}
    for index, (_, _, angles) in candidates.items():
        if index in KNOWN_GAUGE:
            continue
        ranks, log_dets = [], []
        for charge, (fixed, moving) in zip(charges, matrices, strict=True):
            phase = [acb(0, charge*x).exp() for x in angles]
            matrix = acb_mat(fixed)
            for a, b, axis, weight in moving:
                matrix[a, b] = weight*phase[axis]
                matrix[b, a] = matrix[a, b].conjugate()
            eigenvalues = tower["ordered_eigenvalues"](matrix)
            local_ranks = []
            for lam, (lo, hi) in zip(eigenvalues, bands[charge], strict=True):
                lower = max(lo, ((lam-arb(".00007"))/arb("1.001")).lower())
                upper = min(hi, lam.upper())
                assert 0 < lower <= upper
                local_ranks.append(lower.union(upper).log()/2)
            ranks.append(local_ranks)
            log_dets.append(sum(local_ranks))
        entries[index] = (ranks, log_dets)
    return entries


class Exposure:
    """Monotone enclosure for the integral of an uncertain step count."""

    def __init__(self, logs):
        self.bounds = flow["Thresholds"](logs).bounds

    @staticmethod
    def accumulated(bounds, z):
        times, sums = bounds
        count = bisect_right(times, z)
        return count, count*z-sums[count]

    def read(self, left, right):
        counts, cumulative, increments = [], [], []
        for bounds in self.bounds:
            n0, e0 = self.accumulated(bounds, left)
            n1, e1 = self.accumulated(bounds, right)
            counts.append((n0, n1))
            cumulative.append((e0, e1))
            increments.append(e1-e0)
        # The late curve is the lower bound and the early curve the upper.
        return (arb(counts[0][0]).union(counts[1][1]),
                cumulative[0][0].union(cumulative[1][1]),
                increments[0].union(increments[1]))


class Offsets:
    """Root conditions with shared pure-SM prefix and exact threshold durations."""

    def __init__(self, specs):
        self.specs = specs
        self.prefix_states = {}
        self.high = free["square"]["charged"]["high"]
        self.probe = free["gauge"]["probe"]
        self.beta_sm = [b/(2*pi) for b in flow["sm"]["BETA"]]
        self.beta_species = [[v/(2*pi) for v in b] for b, _ in flow["species"]]
        self.sm_matrix = [[v/(8*pi**2) for v in row] for row in flow["sm"]["B"]]
        self.species_matrices = [[[v/(8*pi**2) for v in row] for row in matrix]
                                 for _, matrix in flow["species"]]
        # On A_i>3, these bound the component slopes of the pure-SM prefix.
        assert -self.beta_sm[0]-sum(min(v,arb(0)) for v in self.sm_matrix[0])/3 < 0
        assert all(-self.beta_sm[k]-sum(max(v,arb(0)) for v in self.sm_matrix[k])/3 > 0
                   for k in (1, 2))

    @cache
    def length_at(self, j):
        return (12+arb(j.numerator)/j.denominator)*arb(10).log()

    def prepare_prefix(self):
        advance = free["square"]["equal"]["taylor"]["advance"]
        beta = [-b for b in self.beta_sm]
        matrix = [[-v for v in row] for row in self.sm_matrix]
        count = PARTS*2**DEPTH
        previous = arb(8)
        current = flow["source"][:]
        for k in range(count+1):
            j = Fraction(k,count)
            length = self.length_at(j)
            current = advance(current[:], length-previous, beta, matrix, 48)
            self.prefix_states[j] = current
            previous = length

    @cache
    def prefix(self, a, b):
        left, right = self.prefix_states[a], self.prefix_states[b]
        assert all(v > 3 for v in (*left, *right))
        length_left, length_right = self.length_at(a), self.length_at(b)
        tube = [x.union(y) for x, y in zip(left, right, strict=True)]
        g = [1/x for x in tube]
        remainder = [x-s+(length_left-8)*beta
                     for x,s,beta in zip(left,flow["source"],self.beta_sm,strict=True)]
        elapsed = arb(0).union(length_right-length_left)
        projected = [dot(row,remainder)-elapsed*dot(proj[0],g)/(8*pi**2)
                     for row,proj in zip(rows,self.specs,strict=True)]
        return length_left.union(length_right), tube, projected

    def window(self, tables, box, reference):
        wa, wb, la, lb = box
        w = (-arb(9)/20+arb(wa.numerator)/wa.denominator/20).union(
            -arb(9)/20+arb(wb.numerator)/wb.denominator/20)
        length, initial, prefix = self.prefix(la, lb)
        shifts = flow["mass_shifts"](w)
        exposure = []
        for table, shift in zip(tables, shifts, strict=True):
            shifted = [t+shift for t in table]
            assert len(shifted) == 117 and all(-8 < t < 0 for t in shifted)
            assert self.high+shift > 0
            exposure.append(Exposure(shifted))

        correction = [arb(0) for _ in range(3)]
        integral = [arb(0) for _ in rows]
        step = arb(8)/STEPS
        rate_bound = 10
        pad = arb(0,rate_bound*step)
        for k in range(STEPS):
            left, right = k*step-8, (k+1)*step-8
            counts, exposures, durations = zip(*(e.read(left,right) for e in exposure))
            g = []
            for i in range(3):
                cost = self.beta_sm[i]*(left.union(right)+8)
                cost += sum(beta[i]*e for beta,e in zip(self.beta_species,exposures,strict=True))
                inverse = initial[i]-cost+correction[i]+pad
                assert inverse > 3, (k, i, inverse)
                g.append(1/inverse)
            for i in range(3):
                weak = dot(self.sm_matrix[i], g)
                heavy = [dot(matrix[i], g) for matrix in self.species_matrices]
                assert abs(weak+dot(counts,heavy)) < rate_bound, (k, i, inverse, counts)
                correction[i] -= weak*step + dot(durations,heavy)
            difference = [x-y for x,y in zip(g,self.probe,strict=True)]
            for h, (sm, species, _) in enumerate(self.specs):
                heavy_projection = dot(durations, [dot(v,difference) for v in species])
                integral[h] += step*dot(sm,g) + heavy_projection

        wm = w.mid()
        mid_shifts = flow["mass_shifts"](wm)
        gradient = (0, 5/(1+5*w), -5/(1-5*w), -1/(1-w)-4/(1+4*w), 0)
        log32 = arb(32).log()
        necessary = []
        for i, (row, (_, _, weights), ref) in enumerate(
                zip(rows, self.specs, reference, strict=True)):
            shift = dot(weights,mid_shifts) + dot(weights,gradient)*(w-wm)
            base = dot(row,flow["source"])-dot(row,self.beta_sm)*length
            base += 117*(shift-log32*sum(weights))
            base += prefix[i]-integral[i]/(8*pi**2)
            necessary.append((-base-ref)/12)
        return tuple(necessary)


def split(box):
    wa, wb, la, lb = box
    wm, lm = (wa+wb)/2, (la+lb)/2
    for a, b in ((wa,wm), (wm,wb)):
        for c, d in ((la,lm), (lm,lb)):
            yield a,b,c,d


def matching(scores, bounds):
    return all(a.overlaps(b) for a,b in zip(scores,bounds,strict=True))


def local_tables(reference_bands, members, entries):
    log32 = arb(32).log()
    target = [[hull(entries[n][0][i][j] for n in members)-log32
               for j in range(9)] for i in range(len(charges))]
    return [ref+12*t for ref,t in zip(reference_bands,target,strict=True)]


def filter_catalogue(model, bands, candidates, entries):
    specs = [free["gauge"]["projection"](row) for row in rows]
    weights = [spec[2] for spec in specs]
    reference = free["free_support"](free["SpectralProjection"](model,bands,256,weights))
    scores = {n:[dot(w,logs) for w in weights] for n,(_,logs) in entries.items()}
    offsets = Offsets(specs)
    offsets.prepare_prefix()
    log32 = arb(32).log()
    ref_bands = [[lo.union(hi).log()/2-log32 for lo,hi in bands[q]] for q in charges]
    ticks = [Fraction(k,PARTS) for k in range(PARTS+1)]
    pairs = list(zip(ticks,ticks[1:]))
    parents = [(*w,*length) for w,length in product(pairs,repeat=2)]

    global_tables = free["make_tables"](bands,bands)
    active = {}
    checked = Counter()
    for box in parents:
        window = offsets.window(global_tables,box,reference)
        active[box] = {n for n,score in scores.items() if matching(score,window)}
        checked[0] += 1
    initial = set().union(*active.values())
    print("point candidates after common parameters",len(initial),flush=True)
    groups = defaultdict(set)
    for n in sorted(initial):
        _, (i,j), _ = candidates[n]
        groups[i//TILE,j//TILE].add(n)

    survivors = set()
    per_depth = defaultdict(set)
    for members in groups.values():
        tables = local_tables(ref_bands,members,entries)
        pending = [(box,0,live & members) for box,live in active.items() if live & members]
        while pending:
            box, depth, live = pending.pop()
            window = offsets.window(tables,box,reference)
            checked[depth+1] += 1
            remaining = {n for n in live if matching(scores[n],window)}
            per_depth[depth+1].update(remaining)
            if remaining and depth < DEPTH:
                pending.extend((child,depth+1,remaining) for child in split(box))
            elif remaining:
                survivors.update(remaining)
    assert per_depth[DEPTH+1] == survivors
    return survivors, [len(initial)]+[len(per_depth[k]) for k in range(1,DEPTH+2)], checked


def old_magnetic_rows():
    evidence = (ROOT / "ch39-free-reference-candidate-magnetic-index.md").read_text()
    rows = re.findall(r"^\| \d+ \| ([0-9,]+) \| \d+ \| \d+ \| (\d+) \| \d+ \| \d+ \|$",
                      evidence,re.MULTILINE)
    assert len(rows) == 64
    by_index = {int(n.replace(",","")):int(index) for n,index in rows}
    assert len(by_index) == 64 and by_index[34] == 3
    return {n for n,index in by_index.items() if index != 3}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cover", type=Path, help="Pinned free-reference --part cover --size 512 --cells stdout")
    parser.add_argument("--extension-codes", type=Path, help="Reuse verified extension bytes with the published SHA-256")
    args = parser.parse_args()
    cover, candidates = catalogue(args.cover,args.extension_codes)
    print("verified baseline candidates",len(candidates),flush=True)
    model = same["load_model"]()
    bands = tower["rank_bounds"](model)
    entries = energy_at_angles(model,bands,candidates)
    live, stages, boxes = filter_catalogue(model,bands,candidates,entries)
    tested = set(entries)
    assert tested == candidates.keys()-KNOWN_GAUGE
    excluded = tested-live
    magnetic = old_magnetic_rows()
    assert len(magnetic) == 48 and magnetic <= tested
    confirmed = excluded | magnetic | KNOWN_GAUGE
    source_cells = {cell for cell,_,_ in candidates.values()}
    surviving_cells = {candidates[n][0] for n in live}
    assert surviving_cells <= source_cells <= cover
    report = {
        "baseline": BASELINE,
        "baseline_indices": len(candidates),
        "baseline_indices_sha256": digest(sorted(candidates)),
        "baseline_cover_cells": len(cover),
        "baseline_cover_sha256": COVER_SHA,
        "baseline_cells_occupied_by_indices": len(source_cells),
        "baseline_indices_inside_prior_net_zero_boxes": 0,
        "tested": len(tested),
        "prior_all_reference_gauge_indices": sorted(KNOWN_GAUGE),
        "point_gauge_excluded": len(excluded),
        "point_gauge_excluded_frozen_and_extension": [
            sum(n <= 72152 for n in excluded), sum(n > 72152 for n in excluded)],
        "point_gauge_excluded_indices_sha256": digest(sorted(excluded)),
        "point_gauge_undecided": len(live),
        "point_gauge_undecided_indices_sha256": digest(sorted(live)),
        "point_gauge_undecided_occupied_cells": len(surviving_cells),
        "point_gauge_undecided_occupied_cells_sha256": digest(sorted(surviving_cells)),
        "overlap_with_prior_48_magnetic_exclusions": sorted(excluded & magnetic),
        "new_joint_excluded_beyond_prior_magnetic_and_34": len(excluded-magnetic),
        "joint_undecided_after_union_with_public_48_and_34": len(candidates)-len(confirmed),
        "point_survivors_by_stage": stages,
        "parameter_boxes_by_stage": sorted(boxes.items()),
        "gauge_excluded_indices": sorted(excluded),
        "gauge_undecided_indices": sorted(live),
    }
    print(json.dumps(report,sort_keys=True,separators=(",",":")),flush=True)


if __name__ == "__main__":
    main()
