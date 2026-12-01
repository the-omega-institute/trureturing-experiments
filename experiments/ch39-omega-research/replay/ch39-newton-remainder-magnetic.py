"""Certify closed boxes in the fixed Newton target remainder using the Wilson kernel."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import multiprocessing
import os
from pathlib import Path
import runpy

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
COVER_SHA = "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5"
INPUT_SHA = "054bb67648f8a98e05504200f244638f9fbad4f9fc227daf467cb79c61cd56ee"
CELLS_SHA = "819cca9e5ff5241149b1df850f6aef51331e0f45e415d2220f4c89522407bc4b"
GRID = 1024
ERROR = Fraction(1, 10**9)
TICKS = 10**12


def encode(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(obj):
    return sha256(encode(obj).encode("ascii")).hexdigest()


def inputs(path):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == INPUT_SHA
    last = json.loads(raw.splitlines()[-1])
    cells = {tuple(row[0][:2]) for row in last["remaining"]}
    assert last["fine_size"] == GRID and len(cells) == 359
    assert all(r[0][2] == 1 for r in last["remaining"])
    assert (min(i for i, _ in cells), max(i for i, _ in cells)) == (245, 267)
    assert (min(j for _, j in cells), max(j for _, j in cells)) == (757, 778)
    full = cells | {(GRID-1-i, GRID-1-j) for i, j in cells}
    assert len(full) == last["remaining_full_fine_cells"] == 718
    assert digest(sorted(full)) == last["remaining_full_fine_sha256"] == CELLS_SHA
    return cells


def prepare():
    path = ROOT / "ch39-free-torus-magnetic-cover.py"
    assert sha256(path.read_bytes()).hexdigest() == COVER_SHA
    prior = runpy.run_path(str(path))
    base, hops, links, _ = prior["prepare"](prior["load_magnetic"]())
    return base, [np.array(h.tolist(), dtype=complex) for h in hops], hops, links


def as_arb(value):
    return arb(value.numerator)/value.denominator


def norm_upper(mat):
    """Induced infinity norm bound, also bounds the 2-norm for Hermitian matrices."""
    largest = arb(0)
    for row in range(mat.nrows()):
        total = sum(abs(mat[row, col]) for col in range(mat.ncols()))
        largest = largest.max(total)
    return largest.upper()


def norm_thin(mat):
    """Spectral norm bound from the small Hermitian Gram matrix."""
    return norm_upper(mat.conjugate().transpose()*mat).sqrt().upper()


def hermitian_gap(mat, vectors, counts):
    """Strict lower signed gap by Arb congruence on proposed small subspaces."""
    gap = None
    for sign, start, end in ((-1, 0, counts), (1, counts, mat.nrows())):
        if start == end:
            continue
        trial = acb_mat(vectors[:, start:end].tolist())
        gram = trial.conjugate().transpose()*(mat*sign*trial)
        metric = trial.conjugate().transpose()*trial
        lower = min((gram[i, i].real
                     - sum(abs(gram[i, j]) for j in range(end-start) if j != i)).lower()
                    for i in range(end-start))
        if not lower > 0:
            return arb(0)
        bound = (lower / norm_upper(metric)).lower()
        gap = bound if gap is None else min(gap, bound)
    return gap


def round_gap(value):
    """Rational gap to carry in the proof trace."""
    if not value > 0:
        return 0
    ticks = max(0, int(float(value)*TICKS)-1)
    assert value > arb(ticks)/TICKS
    return ticks


class Kernel:
    def __init__(self, data):
        self.base, self.hops_float, self.hops, self.links = data
        self.base_float = np.array(self.base.tolist(), dtype=complex)
        self.n = self.base.nrows()
        self.tau = 2*arb.pi()/GRID
        self.coordinates = sorted({(row, col)
                                   for x, y, *_ in self.links
                                   for a, b in product(range(4), repeat=2)
                                   for row, col in ((x+a, y+b), (y+b, x+a))})

    def matrix(self, i, j):
        """Arb encloses the entire center matrix, including the phase computation."""
        result = self.base*1
        phases = {}
        for x, y, k, p, q in self.links:
            key = k, p, q
            if key not in phases:
                theta = self.tau*(as_arb(p*i+q*j))
                phases[key] = self.hops[k]*(acb(0, theta).exp()-1)
            block = phases[key]
            for a, b in product(range(4), repeat=2):
                value = block[a, b]
                result[x+a, y+b] += value
                result[y+b, x+a] += value.conjugate()
        return result

    def numeric_matrix(self, i, j):
        result = self.base_float.copy()
        for x, y, k, p, q in self.links:
            phi = 2j*np.pi*float(p*i+q*j)/GRID
            block = self.hops_float[k]*np.expm1(phi)
            result[x:x+4, y:y+4] += block
            result[y:y+4, x:x+4] += block.conj().T
        return result

    def changes(self, i, j, u, v, columns):
        """Linear differential applied to thin columns and bounds on the full remainder."""
        derivative = acb_mat(self.n, columns.ncols())
        blocks = {}
        quadratic = Counter()
        for x, y, k, p, q in self.links:
            kappa = p*u+q*v
            frequency = abs(kappa)
            for endpoint in (x, y):
                quadratic[endpoint] += frequency**2
            key = k, p, q
            if key not in blocks:
                phi = self.tau*as_arb(p*i+q*j)
                blocks[key] = self.hops[k]*(acb(0, phi).exp()*acb(0, self.tau*as_arb(kappa)))
            block = blocks[key]
            for a, b in product(range(4), repeat=2):
                entry = block[a, b]
                if entry.is_zero():
                    continue
                for col in range(columns.ncols()):
                    derivative[x+a, col] += entry*columns[y+b, col]
                    derivative[y+b, col] += entry.conjugate()*columns[x+a, col]
        remainder = self.tau**2*as_arb(max(quadratic.values()))/2
        return derivative, remainder.upper()

    def variation(self, u, v):
        """Uniform operator variation on a centered rectangle, in grid units."""
        limits = []
        for dx, dy in ((u, v), (u, -v)):
            rows = Counter()
            for x, y, _, p, q in self.links:
                frequency = abs(p*dx+q*dy)
                rows[x] += frequency
                rows[y] += frequency
            limits.append(max(rows.values()))
        return (self.tau*as_arb(max(limits))).upper()

    def eigh_certificate(self, rigorous, approximate):
        """Enclose V* S(center) V - diag(w) and V*V - 1 in operator norm.

        The full reduction uses binary64 products and their universal dot-product
        error bounds. The exact center matrix and the inverse error are Arb balls.
        """
        eigenvalues, vectors = np.linalg.eigh(approximate)
        # The exact off-diagonal entries of the dyadic base cancel. The support
        # contains both orientations of each modified entry.
        difference = sum(abs(rigorous[row, col]-acb(complex(approximate[row, col])))**2
                         for row, col in self.coordinates).sqrt().upper()
        assert difference < arb(1)/10**10

        identity = np.eye(self.n)
        gram = vectors.conj().T @ vectors - identity
        residual = approximate @ vectors - vectors*eigenvalues
        gram_norm = checked_frobenius(gram, self.n)
        residual_norm = checked_frobenius(residual, self.n)
        # Roundoff for the real dot products with at most 2n terms. The
        # componentwise absolute product majorant's Frobenius norm is bounded
        # by the product of the two operand Frobenius norms.
        eps = arb(8*(self.n+2))/2**53
        vec_square = checked_operand_frobenius(vectors)**2
        eigen_bound = arb(float(np.max(abs(eigenvalues))))
        g = gram_norm + eps*(vec_square+self.n) + arb(2)**-900
        assert g < arb(1)/1000
        vn = (1+g).sqrt().upper()
        av_error = eps*(checked_operand_frobenius(approximate)*vec_square.sqrt()
                        + eigen_bound*vec_square.sqrt()) + arb(2)**-900
        r = residual_norm + av_error + (difference+as_arb(ERROR))*vn
        e = (vn*r + eigen_bound*g).upper()
        return eigenvalues, vectors, g.upper(), e

    def certificate(self, box):
        i, j, w, h = box
        u, v = w/2, h/2
        i, j = i+u, j+v
        # Eigenvectors are witnesses only. They need no repeat when coarse Weyl suffices.
        approximate = self.numeric_matrix(i, j)
        matrix = self.matrix(i, j)
        eigenvalues, vectors, gram, residual = self.eigh_certificate(matrix, approximate)
        vn = 1+gram
        variation = self.variation(u, v)
        negatives = int(np.count_nonzero(eigenvalues < 0))
        direct_gap = (arb(float(np.min(abs(eigenvalues))))-residual-vn*variation)/vn
        ticks = round_gap(direct_gap)
        if ticks:
            return negatives-518, ticks, "norm"

        threshold = max(0.09, float(variation)*3.5)
        active = abs(eigenvalues) < threshold
        if not active.any() or active.sum() > 32:
            return None
        high_gap = arb(float(np.min(abs(eigenvalues[~active]))))-residual-vn*variation
        if not high_gap > 0:
            return None
        high_negative = int(np.count_nonzero(eigenvalues[~active] < 0))
        columns = acb_mat(vectors[:, active].tolist())
        adjoint = columns.conjugate().transpose()
        if max(w, h) < Fraction(1, 4):
            # The tested full residual also bounds the low principal block.
            low_w = eigenvalues[active]
            low_v = np.eye(len(low_w))
            center = acb_mat(np.diag(low_w).tolist())
            center_error = residual
        else:
            center = adjoint*(matrix*columns)
            low_w, low_v = np.linalg.eigh(np.array(center.tolist(), dtype=complex))
        low_negative = int(np.count_nonzero(low_w < 0))
        low_range = None
        cross = arb(0)
        remainder = arb(0)
        for du, dv in ((u, v), (u, -v)):
            evaluation, vertex_remainder = self.changes(i, j, du, dv, columns)
            linear = adjoint*evaluation
            vertex_gap = min(hermitian_gap(center+linear, low_v, low_negative),
                             hermitian_gap(center-linear, low_v, low_negative))
            low_range = vertex_gap if low_range is None else min(low_range, vertex_gap)
            cross = cross.max(norm_thin(evaluation)).upper()
            remainder = remainder.max(vertex_remainder).upper()
        if max(w, h) < Fraction(1, 4):
            interpolation_error = vn*remainder+center_error
        else:
            interpolation_error = vn*(remainder+as_arb(ERROR))
        loss = interpolation_error + (residual+vn.sqrt()*cross+vn*remainder)**2/high_gap
        ticks = round_gap((low_range-loss).lower())
        if ticks:
            # Congruence and the Schur step certify inertia and invertibility.
            # The tick bounds the low margin, not the original spectrum.
            return high_negative+low_negative-518, ticks, "projection"
        return None


def checked_operand_frobenius(matrix):
    # Bound the operands using exact 64-bit sums of outward dyadic squares.
    scale = 2**14
    total = 0
    for component in (matrix.real, matrix.imag):
        assert np.isfinite(component).all() and np.max(np.abs(component)) < 16
        ticks = np.floor(np.abs(component)*scale).astype(np.int64)+1
        assert component.size*int(ticks.max())**2 < 2**63
        total += int(np.sum(ticks*ticks))
    return (arb(total).sqrt()/scale).upper()


def checked_frobenius(matrix, n):
    # Round the two components outward to multiples of 2^-42 before taking
    # a simple integer upper bound, with no floating sum or norm assumption.
    scale = 2**42
    assert np.isfinite(matrix).all() and np.max(np.abs(matrix)) < 1
    # The maximum component, rather than a float summation, controls this bound.
    component = max(float(np.max(np.abs(matrix.real))), float(np.max(np.abs(matrix.imag))))
    ticks = int(component*scale)+1
    return 2*arb(n)*ticks/scale


def refine_boxes(kernel, leaves, depth):
    scale = 2**depth

    def visit(i, j, side):
        placement = (i, j, side)
        box = (Fraction(i, scale), Fraction(j, scale),
               Fraction(side, scale), Fraction(side, scale))
        certified = kernel.certificate(box)
        if certified is not None:
            yield (*placement, *certified)
        elif side == 1:
            yield (*placement, None, 0, "unresolved")
        else:
            yield from children(i, j, side)

    def children(i, j, side):
        half = side//2
        for dx, dy in product((0, half), repeat=2):
            yield from visit(i+dx, j+dy, half)

    for i, j, side, index, ticks, method in leaves:
        if method == "new":
            yield from visit(i, j, side)
        elif index is None:
            yield from children(i, j, side)
        else:
            yield i, j, side, index, ticks, method


def resume_groups(path, expected_sha, cells, depth):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == expected_sha
    records = [json.loads(line) for line in raw.splitlines()]
    summary = records[-1]
    assert summary["input_file_sha256"] == INPUT_SHA
    divisor = summary["coordinate_denominator"]
    assert divisor % GRID == 0
    old_scale = divisor//GRID
    assert 0 < old_scale < 2**depth and 2**depth % old_scale == 0
    factor = 2**depth//old_scale
    groups = defaultdict(list)
    used = set()
    rows = [line["box"] for line in records[1:-1]]
    assert digest(rows) == summary["closed_cover_digest"]
    for i, j, w, index, ticks, method in rows:
        cell = i//old_scale, j//old_scale
        assert w > 0 and cell in cells
        assert cell == ((i+w-1)//old_scale, (j+w-1)//old_scale)
        assert (index is None) == (method == "unresolved") == (ticks == 0)
        for tile in product(range(i, i+w), range(j, j+w)):
            assert tile not in used
            used.add(tile)
        groups[cell].append((i*factor, j*factor, w*factor, index, ticks, method))
    assert len(used) == len(cells)*old_scale**2
    return groups


def init_worker(kernel):
    global WORKER_KERNEL
    WORKER_KERNEL = kernel


def check_cell(job):
    leaves, depth = job
    return list(refine_boxes(WORKER_KERNEL, leaves, depth))


def crossing_bounds(kernel, cells):
    """Certify a narrower crossing bracket inside an original candidate cell."""
    assert all((257, j) in cells for j in range(760, 768))
    a = Fraction(515, 2)
    lo, hi = Fraction(760), Fraction(768)
    zero = Fraction(0)
    low = kernel.certificate((a, lo, zero, zero))
    high = kernel.certificate((a, hi, zero, zero))
    assert low[0] == 3 and high[0] == 2
    for _ in range(12):
        midpoint = (lo+hi)/2
        value = kernel.certificate((a, midpoint, zero, zero))
        if value is None or value[0] not in (2, 3):
            break
        if value[0] == 3:
            lo, low = midpoint, value
        else:
            hi, high = midpoint, value
    assert 764 < lo < hi < 765
    return {"a": str(a/GRID), "b": [str(lo/GRID), str(hi/GRID)],
            "cells_b": [lo.numerator//lo.denominator, hi.numerator//hi.denominator],
            "schur_gap_ticks": [low[1], high[1]]}


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--depth", type=int, default=2)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--from-cover", type=Path, help="previously verified coarser partition")
    parser.add_argument("--cover-sha", help="expected SHA-256 of the coarser JSONL")
    parser.add_argument("--crossing-only", action="store_true")
    args = parser.parse_args()
    assert 0 <= args.depth <= 8 and args.jobs >= 1
    assert (args.from_cover is None) == (args.cover_sha is None)
    cells = inputs(args.candidate)
    ctx.prec = 128
    ctx.threads = 1
    kernel = Kernel(prepare())
    if args.crossing_only:
        print(encode(crossing_bounds(kernel, cells)), flush=True)
        return
    # Probe the whole bounding rectangle before subdivision. Opposite certified
    # inertias reproduce a crossing on a segment in the candidate union.
    whole = kernel.certificate(tuple(map(Fraction, (245, 757, 23, 22))))
    witness_a = kernel.certificate((Fraction(257), Fraction(768), Fraction(0), Fraction(0)))
    witness_b = kernel.certificate((Fraction(257), Fraction(760), Fraction(0), Fraction(0)))
    assert witness_a[0] == 2 and witness_b[0] == 3
    assert all((257, j) in cells for j in range(760, 768))
    print(encode({"whole_cluster": whole, "witnesses": [[257, 768, witness_a],
                                                        [257, 760, witness_b]]}), flush=True)
    counts = Counter()
    whole_cells = Counter()
    rows = []

    def emit_groups(groups):
        for group in groups:
            indices = {row[3] for row in group}
            whole_cells[next(iter(indices)) if len(indices) == 1 else "mixed"] += 2
            for row in group:
                i, j, side, index, _, _ = row
                counts[index] += 2*side**2
                rows.append(row)
                print(encode({"box": row}), flush=True)

    scale = 2**args.depth
    if args.from_cover is None:
        groups = {(i, j): [(i*scale, j*scale, scale, None, 0, "new")] for i, j in cells}
    else:
        groups = resume_groups(args.from_cover, args.cover_sha, cells, args.depth)
    jobs = [(groups[cell], args.depth) for cell in sorted(cells)]
    init_worker(kernel)
    if args.jobs == 1:
        emit_groups(map(check_cell, jobs))
    else:
        with ProcessPoolExecutor(args.jobs, mp_context=multiprocessing.get_context("fork"),
                                 initializer=init_worker, initargs=(kernel,)) as pool:
            emit_groups(pool.map(check_cell, jobs))
    denominator = GRID*2**args.depth
    assert sum(counts.values()) == 718*(2**args.depth)**2
    excluded = sum(count for index, count in counts.items() if index is not None and index != 3)
    print(encode({
        "area_by_index": {str(key): str(Fraction(val, denominator**2))
                          for key, val in counts.items()}, "boxes": len(rows),
        "closed_cover_digest": digest(rows),
        "coordinate_denominator": denominator, "input_cells": 718,
        "whole_cells": {str(k): v for k, v in whole_cells.items()},
        "input_file_sha256": INPUT_SHA, "input_cells_sha256": CELLS_SHA,
        "joint_candidate_upper_area": str(Fraction(sum(counts.values())-excluded, denominator**2)),
        "magnetic_excluded_area": str(Fraction(excluded, denominator**2)),
        "unresolved_area": str(Fraction(counts[None], denominator**2)),
        **({"coarser_cover_file_sha256": args.cover_sha} if args.cover_sha else {}),
    }), flush=True)


if __name__ == "__main__":
    main()
