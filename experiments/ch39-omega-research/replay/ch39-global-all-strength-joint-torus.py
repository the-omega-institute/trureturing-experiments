"""Refine the full-strength closed joint cover for arbitrary target turns."""

from argparse import ArgumentParser
import ast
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

for name in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
             "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

from flint import arb, ctx
import numpy as np


ROOT = Path(__file__).resolve().parent
ARCHIVES = ROOT / "feedback-inputs"
GRID, FINE, TICKS = 1024, 32768, 10**12
ROOT_REFERENCE = (0, 0, GRID)
FOUR = {(256, 272, 8), (264, 272, 8), (272, 256, 8), (272, 264, 8)}
COVER_SHA = "b1c27ece9fad151e1bdfe71785e17838d16aa15542c6b7d114ca99fddd7a1bf9"
SOURCES = {
    "light-yukawa-global-cover": "8606b26d3bc5465336ea984d8e4f79fcdafee8a5bc1a1ba74284809f365adb0c",
    "free-torus-newton-cover": "7d1a30149430c13b64bba66fe4fcdf523547c082178bd5b2f96467b22e4b53c4",
    "free-reference-chiral-gauge": "8a28264ba1ac774c36c95e29b42bedf97e4ac44206c243600fefb1cd2c0b54c5",
    "refined-340-gauge": "c9d4be61dd8cdafc764999419e6722ee4bfb495d0ebb6b7a8f2d196d33657acc",
    "flavour-symmetry-gap": "bfc33ba61b9a55088cdb2018405986e2f63d34ba9969fd3f66289afdff4f6990",
    "light-yukawa-magnetic-targets": "eb962ae1bfddc446e89c88b872428d2b1bc3801f79dfd2e2baf3fcb92bc4bbfc",
    "light-yukawa-full-magnetic-rectangles": "bc4cf51fffac80a062daf363561473ba775498501b47d489771d5343cc81a250",
    "newton-remainder-magnetic": "c2c79b17f2c0aa5e5075a9ce63814624d9288a1bdfb5af3a6e20e3b40482765c",
    "free-torus-magnetic-cover": "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "newton-remainder-reference": "6c5ff2ba6124dfd04ae863147f1e6d6b0705fafaf2d11a3b53bd0b6688072fec",
    "light-feedback-joint-cover": "6c6e8f77580e9377140e115cbf2bfdf507ff0ad04d01580e227f18c07df8129a",
}


def source(name):
    path = ROOT / f"ch39-{name}.py"
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], name
    return runpy.run_path(str(path))


def audit_cover(cover, partition):
    path = ROOT / "ch39-all-strength-feedback-cover.py"
    tree = ast.parse(path.read_bytes(), filename=str(path))
    node, = [node for node in tree.body
             if isinstance(node, ast.FunctionDef) and node.name == "audit_slabs"]
    fingerprint = sha256(ast.dump(node).encode()).hexdigest()
    assert fingerprint == "6006e4ae84366ace94ba92f93b7cad9dae35d657d8655f5f8cc7f789ab1ae9d7"
    scope = dict(Fraction=Fraction, GRID=GRID, TICKS=TICKS, REF=ROOT_REFERENCE,
                 defaultdict=defaultdict)
    exec(compile(ast.Module(body=[node], type_ignores=[]), str(path), "exec"), scope)
    return scope["audit_slabs"](cover, partition)


def ball(a, b):
    return (arb(a)/TICKS).union(arb(b)/TICKS)


def strength_ball(interval):
    a, b = (arb(v.numerator)/v.denominator for v in interval)
    return a.union(b)


def shift_slope(weights, w):
    return (5*weights[1]/(1+5*w) - 5*weights[2]/(1-5*w)
            - weights[3]*(1/(1-w)+4/(1+4*w)))


def intersect_ticks(box, image):
    return [[max(a, c), min(b, d)] for (a, b), (c, d) in zip(box, image, strict=True)]


class Gauge:
    def __init__(self, slab, strength, steps):
        self.outer = source("light-yukawa-global-cover")
        spectral = source("free-torus-newton-cover")
        loaded = {}
        with patch.object(runpy, "run_path", spectral["source_loader"](loaded)):
            free, refined, self.light, homotopy, flavour = [
                source(name) for name in (
                    "free-reference-chiral-gauge", "refined-340-gauge",
                    "light-yukawa-magnetic-targets", "light-yukawa-full-magnetic-rectangles",
                    "flavour-symmetry-gap")]
            model = free["same"]["load_model"]()
            bounds = free["tower"]["rank_bounds"](model)
        ctx.prec, ctx.threads = 160, 1
        self.hashes = dict(sorted(loaded.items()))
        self.flow = spectral["flow_with_sensitivities"](refined, free)
        self.homotopy = homotopy
        homotopy["check_inputs"](self.flow, self.light, flavour["ckm"])
        self.bands, self.projection = spectral["spectral_tools"](
            free, model, bounds, self.flow.weights)
        self.all_logs = self.light["bands_as_logs"](bounds, free["CHARGES"])
        self.mass_bands = spectral["mass_bands"]
        self.dot = refined["dot"]
        self.bounds = self.light["outward_bounds"]
        anchor = self.logs((255, 767, 1))
        reference = self.logs((512, 0, 1))
        jac, _ = self.flow.enclosure(anchor, reference, -arb(2)/5, arb(28), 64)
        transform = refined["preconditioner"](jac)
        assert transform is not None
        self.rows = self.transform(transform, self.flow.rows)
        self.weights = self.transform(transform, self.flow.weights)
        _, self.direct_projection = spectral["spectral_tools"](free, model, bounds, self.weights)
        self.pure = source("newton-remainder-reference")["tight_flow"](refined, free, arb)
        self.pure.rows, self.pure.weights = self.rows, self.weights
        self.direct_support = self.pure.reference_support(model, bounds)
        self.taylor_offset = spectral["taylor_offset"]
        common = [ball(*p) for p in slab["common_projected_feedback_e12"]]
        self.common = [self.dot(row, common) for row in transform]
        self.strength = strength_ball(strength)
        self.steps = steps
        self.stats = Counter()
        self.minimum_inverse = None
        self.strips = [tuple(ball(*p) for p in row)
                       for row in slab["two_projection_strips_e12"]]
        self.normalization = [9*arb(32).log()*sum(row) for row in self.flow.weights]
        self.partitions = self.parameter_grid(slab["parameter_partition"]["strip_parts_per_axis"])

    def parameter_grid(self, parts):
        flow = self.flow
        w = [-arb(9)/20+arb(i)/(20*parts) for i in range(parts+1)]
        length = [(12+arb(i)/parts)*flow.log10 for i in range(parts+1)]
        return [self.bounds((w[i].union(w[i+1]), length[j].union(length[j+1])))
                for i, j in product(range(parts), repeat=2)]

    def strip_gap(self, target, box):
        score = [v+n for v, n in zip(self.projection.cell(*target), self.normalization, strict=True)]
        parts = [i for i, bounds in enumerate(self.partitions)
                 if all(a <= d and c <= b for (a, b), (c, d) in zip(box, bounds, strict=True))]
        gap = self.outer["gap_ticks"]
        assert parts
        return min(max(gap(a, b) for a, b in zip(score, self.strips[i], strict=True))
                   for i in parts)

    @cache
    def logs(self, tile):
        return self.all_logs if tile == ROOT_REFERENCE else self.mass_bands(self.bands(tile))

    @cache
    def scores(self, tile):
        if tile == ROOT_REFERENCE:
            return self.direct_support
        return tuple(a.intersection(b) for a, b in
                     zip(self.direct_projection.cell(*tile), self.direct_support, strict=True))

    def transform(self, matrix, vectors):
        return [tuple(self.dot(row, column) for column in zip(*vectors, strict=True))
                for row in matrix]

    def direct_context(self, target, reference, box):
        """Integrate the projected compensation on the coupled orbit."""
        self.stats["direct_tubes"] += 1
        flow, dot, n = self.flow, self.dot, self.steps
        w, length = (ball(*p).intersection(v) for p, v in zip(box, flow.window, strict=True))
        active_strength = self.strength
        p_w, p_l = w.mid(), length.mid()
        span = self.light["SPAN"]
        pi = arb.pi()
        sm = flow.flow["sm"]
        # A_pure at L-8 and its mean-value derivative in L. The pure
        # prefix components are monotone on the fixed window.
        end_prefix = flow.prefix(p_l)
        pure_prefix = [a.union(b) for a, b in
                       zip(flow.prefix(length.lower()), flow.prefix(length.upper()), strict=True)]
        prefix_velocity = [-b-dot(row, [1/a for a in pure_prefix])
                           for b, row in zip(flow.b0, flow.m0, strict=True)]
        rows, weights = self.rows, self.weights
        anchor_shift = flow.flow["mass_shifts"](p_w)
        anchor = [dot(row, end_prefix)-span*dot(row, flow.b0)+117*dot(weight, anchor_shift)
                  for row, weight in zip(rows, weights, strict=True)]
        jac = [(117*shift_slope(weight, w), dot(row, prefix_velocity))
               for row, weight in zip(rows, weights, strict=True)]
        _, _, exposure = flow.exposure(self.logs(target), self.logs(reference), w, n)
        grid = [arb(k*span)/n-span for k in range(n+1)]
        yukawa = [[v/(32*pi**3) for v in row] for row in sm["D"]]
        projected_sm = [tuple(dot(row, c) for c in zip(*flow.m0, strict=True)) for row in rows]
        projected_heavy = [[tuple(dot(row, c) for c in zip(*matrix, strict=True))
                            for matrix in flow.m] for row in rows]
        projected_y = [tuple(dot(row, c) for c in zip(*yukawa, strict=True)) for row in rows]

        correction = [arb(0)]*3
        normalized = [arb(0)]*3
        remainder = [arb(0)]*2
        logs = [2*arb(y).log() for y in self.light["YUKAWA"]]
        minimum = min(flow.source).lower()
        for tail in (False, True):
            dt = (arb(span) if tail else length-span)/n
            assert dt > 0
            if tail:
                # A_t at L-span is enclosed both by direct prefix integration
                # and by its difference from the sharp pure prefix solution.
                correction = [
                    a.intersection(p-flow.source[i]+flow.b0[i]*(length-span)
                                   +active_strength*normalized[i])
                    for i, (a, p) in enumerate(zip(correction, pure_prefix, strict=True))]
            for k in range(n):
                if tail:
                    time = length+grid[k].union(grid[k+1])
                    active = [late[k][1].union(early[k+1][1]) for late, early in exposure]
                    duration = [(late[k+1][1]-late[k][1]).union(early[k+1][1]-early[k][1])
                                for late, early in exposure]
                    counts = [arb(late[k][0]).union(early[k+1][0]) for late, early in exposure]
                else:
                    time = arb(k).union(k+1)*dt
                    active = duration = counts = [arb(0)]*5
                one_loop = [
                    flow.source[i]-flow.b0[i]*time-sum(
                        b[i]*value for b, value in zip(flow.b, active, strict=True))
                    for i in range(3)]
                tube = [a+c+arb(0, (10*dt).upper())
                        for a, c in zip(one_loop, correction, strict=True)]
                assert all(a > 3 for a in tube), ("coupled tube", target, reference, box, k)
                g = [1/a for a in tube]
                minimum = min(minimum, *(a.lower() for a in tube))
                squares = [(v+arb(0, (dt/2).upper())).exp() for v in logs]
                traces = [sum(squares[i:i+3]) for i in (0, 3, 6)]
                force = [active_strength*dot(row, traces) for row in yukawa]
                for i in range(3):
                    rate = (force[i]-dot(flow.m0[i], g)
                            -sum(c*dot(m[i], g) for c, m in zip(counts, flow.m, strict=True)))
                    assert abs(rate) < 10
                    correction[i] += dt*(force[i]-dot(flow.m0[i], g))-sum(
                        d*dot(m[i], g) for d, m in zip(duration, flow.m, strict=True))
                if tail:
                    difference = [a-b for a, b in zip(g, flow.probe, strict=True)]
                    for i, (m0, heavy, dy) in enumerate(zip(
                            projected_sm, projected_heavy, projected_y, strict=True)):
                        remainder[i] += dt*(active_strength*dot(dy, traces)-dot(m0, g))-sum(
                            d*dot(m, difference) for d, m in zip(duration, heavy, strict=True))
                else:
                    # Z=(A_t-A_0)/t stays defined at t=0. Only the prefix
                    # needs Z, because the tail is integrated on A_t itself.
                    z = [v+arb(0, dt.upper()) for v in normalized]
                    pure_tube = [a-active_strength*b for a, b in zip(tube, z, strict=True)]
                    assert all(a > 3 for a in pure_tube)
                    response = [a*b/c for a, b, c in zip(z, g, pure_tube, strict=True)]
                    rates = [dot(row, response)+dot(dy, traces)
                             for row, dy in zip(flow.m0, yukawa, strict=True)]
                    assert all(abs(v) < 1 for v in rates)
                    normalized = [v+dt*r for v, r in zip(normalized, rates, strict=True)]
                    for i, (m0, dy) in enumerate(zip(projected_sm, projected_y, strict=True)):
                        remainder[i] += active_strength*dt*(dot(m0, response)+dot(dy, traces))
                trace = 3*(traces[0]+traces[1])+traces[2]
                log_rates = []
                for family, row in enumerate(sm["C"]):
                    other = arb(0).union(traces[1-family].upper()) if family < 2 else 0
                    common = 2*(trace-4*pi*dot(row, g))
                    log_rates.extend((3*(y-other)+common)/(16*pi**2)
                                     for y in squares[3*family:3*family+3])
                assert all(abs(v) < arb(1)/2 for v in log_rates)
                logs = [v+dt*r for v, r in zip(logs, log_rates, strict=True)]

        floor = int((minimum*TICKS).floor().unique_fmpz())
        self.minimum_inverse = floor if self.minimum_inverse is None else min(self.minimum_inverse, floor)
        return (p_w, p_l), jac, tuple(a+r for a, r in zip(anchor, remainder, strict=True))

    def pure_context(self, target, reference, box, local):
        self.stats["companion_contexts"] += 1
        w, length = (ball(*p).intersection(v) for p, v in zip(box, self.flow.window, strict=True))
        anchor = w.upper(), length.mid()
        tar, ref = self.logs(target), self.logs(reference)
        jac, response = self.pure.enclosure(tar, ref, w, length, 64)
        offset = self.taylor_offset(self.pure, tar, ref, anchor, response, self.dot)
        feedback = self.common
        if local:
            self.stats["local_feedback_tubes"] += 1
            _, signed, floor = self.homotopy["normalized_feedback"](
                self.pure, self.light, tar, ref, (w, length), self.rows, self.strength)
            feedback = [a.intersection(self.strength*b) for a, b in zip(self.common, signed, strict=True)]
            self.minimum_inverse = floor if self.minimum_inverse is None else min(self.minimum_inverse, floor)
        return anchor, jac, [a+b for a, b in zip(offset, feedback, strict=True)]

    def check(self, target, reference, box, context):
        point, jac, offset = context
        dot = self.dot
        tar, ref = self.scores(target), self.scores(reference)
        values = [v+12*a+b for v, a, b in zip(offset, tar, ref, strict=True)]
        displacement = [ball(*x)-a for x, a in zip(box, point, strict=True)]
        residual = self.bounds(v+dot(row, displacement) for v, row in zip(values, jac, strict=True))
        gap = max(max(lo, -hi) for lo, hi in residual)
        if gap > 0:
            return None, {"residual_e12": residual, "gap_e12": gap}
        image = self.bounds(
            point[i]-v+sum((int(i == j)-derivative)*displacement[j]
                           for j, derivative in enumerate(row))
            for i, (v, row) in enumerate(zip(values, jac, strict=True)))
        narrower = intersect_ticks(box, image)
        gap = max(a-b for a, b in narrower)
        if gap > 0:
            return None, {"image_e12": image, "gap_e12": gap}
        return narrower, {"image_e12": image}


def endpoint_mask(args, joint, masks, inputs):
    digest = "6a7e4225aa05265bf747f6893467f348db07c9892a2b9e8acab91620d27cc8d2"
    record = json.loads(joint["pinned"](args.endpoint_cover, digest, last_line=True))
    closed = record["representative_closed_remainder"]
    assert record["denominator"] == FINE
    assert record["remainder_rectangles_sha256"] == joint["digest"](closed)
    assert len(closed) == 18
    boxes = [tuple(box) for _, rects in closed for box in rects]
    area = Fraction(2*sum((b-a)*(d-c) for a, b, c, d in boxes), FINE**2)
    assert str(area) == record["target_area_upper_by_stage"]["binary64_magnetic_two"]
    assert area == Fraction(40039, 33554432)
    permitted = joint["masks_for_targets"](masks, boxes)
    full = (1 << joint["TILE"])-1
    for key, field in masks.items():
        masks[key] = [old | (full ^ keep) for old, keep in zip(field, permitted[key], strict=True)]
    inputs["endpoint_cover_last_line"] = digest
    inputs["endpoint_area_input"] = str(area)


def load_inputs(args, joint):
    raw = joint["pinned"](args.cover, COVER_SHA)
    cover = json.loads(raw.splitlines()[-1])
    outer = source("light-yukawa-global-cover")
    (slab, _, _), = audit_cover(cover, outer["partition_units"])
    branches = defaultdict(list)
    for branch in slab["pair_partition"]["remaining"]:
        branches[tuple(branch["target"])].append(
            (tuple(branch["reference"]), branch["parameters_e12"]))
    assert len(branches) == 431 and sum(map(len, branches.values())) == 572
    old, magnet = joint["old_and_magnetic"](args.magnetic)
    six = joint["six_rectangles"](args.six, magnet[3])
    refined = joint["refined_magnetic"](args.refined)
    collar_sha = "a65b36c9eeee1a5070bdf9516ed32f87978f4e9d0f3655748f1c717fbf55a01f"
    collar = json.loads(joint["pinned"](args.collar, collar_sha))
    assert list(map(Fraction, collar["strength"])) == [0, 1]
    assert collar["input_sha256"]["cover.jsonl"] == COVER_SHA
    four = set()
    for proof in collar["four_target_tiles"]:
        tile = tuple(proof["target"])
        assert branches[tile] == [(ROOT_REFERENCE, proof["parameter_box_e12"])]
        assert proof["all_strengths_residual"]["residual_e12"][0][1] < 0
        rect = joint["square"](*tile)
        four.update((rect, joint["reflect"](rect)))
    assert {tuple(row["target"]) for row in collar["four_target_tiles"]} == FOUR
    magnetic = old | magnet[0] | magnet[2] | refined | six
    _, area, _, _ = joint["geometry"](branches, [("magnetic_and_six", magnetic)])
    assert area["magnetic_and_six"] == "5098677/536870912"
    keys = {(i//8, j//8) for i, j, _ in branches}
    masks = joint["masks_for_targets"](keys, magnetic | four)
    inputs = {**area, "collar_sha256": collar_sha}
    if args.strength == [1, 1] and args.endpoint_cover is not None:
        endpoint_mask(args, joint, masks, inputs)
    return slab, branches, masks, inputs


class Partition:
    def __init__(self, gauge, joint, masks, args):
        self.gauge, self.joint, self.masks, self.args = gauge, joint, masks, args
        self.split = gauge.outer["split"]
        self.audit = gauge.outer["partition_units"]
        self.traces = []
        self.remaining = []
        self.target_leaves = []
        self.counts = Counter()

    def closed_remainder(self, tile):
        i, j, _ = tile
        a, b, c, d = self.joint["square"](*tile)
        key = i//8, j//8
        u, v = key[0]*self.joint["TILE"], key[1]*self.joint["TILE"]
        bits = ((1 << (d-c))-1) << (c-v)
        occupied = tuple(self.masks[key][k] | ~bits for k in range(a-u, b-u))
        cuts = [0, *(k for k in range(1, len(occupied)) if occupied[k] != occupied[k-1]), len(occupied)]
        return [[a+x, a+y, v+q, v+r] for x, y in zip(cuts, cuts[1:])
                for q, r in self.joint["intervals_from_mask"](bits & ~occupied[x])]

    def refine_reference(self, target, reference, box, inherited, per_target):
        if self.gauge.strip_gap(target, box) > 0:
            self.counts["strip_reference_leaves"] += 1
            return [], [reference]
        context = inherited
        if context is not None:
            old = box
            box, proof = self.gauge.check(target, reference, box, context)
            self.traces.append([target, reference, old, proof])
            if box is None:
                self.counts["inherited_exclusions"] += 1
                return [], [reference]
        if context is None:
            context = self.gauge.direct_context(target, reference, box)
            old = box
            box, proof = self.gauge.check(target, reference, box, context)
            self.traces.append([target, reference, old, {"method": "direct", **proof}])
            if box is None:
                self.counts["direct_exclusions"] += 1
                return [], [reference]
        if inherited is None or (reference[2] == self.args.local_width
                                 and self.gauge.stats["local_feedback_tubes"] < per_target):
            old = box
            local = reference[2] <= self.args.local_width
            context = self.gauge.pure_context(target, reference, box, local)
            box, proof = self.gauge.check(target, reference, box, context)
            self.traces.append([target, reference, old, {"method": "companion", **proof}])
            if box is None:
                self.counts["companion_exclusions"] += 1
                return [], [reference]
        if reference[2] <= self.args.reference_width:
            return [(reference, box)], [reference]
        remain, leaves = [], []
        for ref in self.split(reference):
            subremain, subleaves = self.refine_reference(target, ref, box, context, per_target)
            remain.extend(subremain)
            leaves.extend(subleaves)
        return remain, leaves

    def target(self, tile, branches):
        rects = self.closed_remainder(tile)
        if not rects:
            self.counts["covered_target_leaves"] += 1
            self.target_leaves.append(tile)
            return
        live = []
        for ref, box in branches:
            margin = self.gauge.strip_gap(tile, box)
            if margin > 0:
                self.traces.append([tile, ref, box, {"strip_gap_e12": margin}])
                self.counts["strip_branches"] += 1
            else:
                live.append((ref, box))
        if not live:
            self.target_leaves.append(tile)
            return
        if tile[2] > self.args.target_width:
            for target in self.split(tile):
                self.target(target, live)
            return
        self.target_leaves.append(tile)
        residual = []
        limit = self.gauge.stats["local_feedback_tubes"] + self.args.tube_budget
        for ref, box in live:
            pending, leaves = self.refine_reference(tile, ref, box, None, limit)
            self.audit([list(candidate) for candidate in leaves], ref)
            residual.extend(pending)
        if residual:
            self.remaining.append({"target": tile, "target_closed_rectangles": rects,
                                   "reference_parameter_branches": residual})



    def refine_target_children(self, tile, branches, rows):
        rects = self.closed_remainder(tile)
        if not rects:
            return [tile]
        if tile[2] > self.args.deep_target_width:
            return [leaf for child in self.split(tile)
                    for leaf in self.refine_target_children(child, branches, rows)]

        in_hull = [[min(box[k][0] for _, box in branches),
                    max(box[k][1] for _, box in branches)] for k in range(2)]
        if self.gauge.strip_gap(tile, in_hull) > 0:
            self.counts["deep_strip_exclusions"] += 1
            return [tile]
        context = self.gauge.pure_context(tile, ROOT_REFERENCE, in_hull, True)
        _, whole = self.gauge.check(tile, ROOT_REFERENCE, in_hull, context)
        self.traces.append([tile, ROOT_REFERENCE, in_hull, {"method": "deep-companion", **whole}])
        if "gap_e12" in whole:
            self.counts["deep_global_exclusions"] += 1
            return [tile]
        narrowed = []
        for ref, box in branches:
            new, proof = self.gauge.check(tile, ref, box, context)
            self.traces.append([tile, ref, box, {"method": "deep-inherited", **proof}])
            if new is not None:
                narrowed.append((ref, new))
        if narrowed:
            rows.append({"target": tile, "target_closed_rectangles": rects,
                         "reference_parameter_branches": narrowed})
        else:
            self.counts["deep_reference_exhausted"] += 1
        return [tile]


class Magnetic:
    """Test the relevant one-sided inertia cut on each closed target tile."""

    def __init__(self, budget, arb_checks):
        implementation = source("newton-remainder-magnetic")
        self.kernel = implementation["Kernel"](implementation["prepare"]())
        self.tick = implementation["round_gap"]
        self.signed_inertia = source("free-torus-magnetic-cover")["fixed_inertia"]
        self.budget = budget
        self.arb_checks = arb_checks
        self.trace = []

    def check(self, tile):
        i, j, side = tile
        half = Fraction(side, 2)
        a, b = i+half, j+half
        matrix = self.kernel.matrix(a, b)
        reduction = self.kernel.eigh_certificate(matrix, self.kernel.numeric_matrix(a, b))
        eigenvalues, _, gram, error = reduction
        # The numerical eigenvalues are sorted.  For a potential I=3 the
        # exact Schur matrix must have 521 negative and 515 positive modes.
        # Congruence plus the norm error and closed-box variation protect
        # the required positive or negative trial dimensions.
        variation = self.kernel.variation(half, half)
        loss = error + (1+gram)*variation
        nminus = int(np.count_nonzero(eigenvalues < 0))
        assert len(eigenvalues) == 1036
        upper_cut = arb(float(eigenvalues[520]))
        lower_cut = -arb(float(eigenvalues[521]))
        cut = max(upper_cut.lower(), lower_cut.lower())
        gap = self.tick(((cut-loss)/(1+gram)).lower())
        record = {"target": tile, "center_index_proposal": nminus-518, "one_sided_gap_e12": gap}
        excluded = gap > 0
        stable = nminus == 521 and all(arb(abs(float(eigenvalues[k]))) > loss for k in (520, 521))
        if excluded:
            record["negative_count"] = "at_most_520" if upper_cut >= lower_cut else "at_least_522"
        elif not stable:
            # The verified center reduction is the same one used by the
            # published small-subspace Schur test on this exact closed tile.
            with patch.object(self.kernel, "eigh_certificate", return_value=reduction):
                proof = self.kernel.certificate(tuple(map(Fraction, (i, j, side, side))))
            if proof is not None:
                index, margin, method = proof
                record["closed_inertia"] = {"index": index, "margin_e12": margin, "method": method}
                excluded = index != 3
                stable = index == 3
        if excluded and self.arb_checks and nminus != 521:
            # A strict center subspace gap can be checked without binary64
            # matrix products. Its complement on the box follows by Weyl.
            proposal = arb(float(np.min(abs(eigenvalues))))
            center_gap = self.tick(((proposal+variation)/2).lower())
            if center_gap and arb(center_gap)/TICKS > variation+arb(1)/10**9:
                counts = self.signed_inertia(matrix, arb(center_gap)/TICKS)
                assert counts == [nminus, 1036-nminus]
                record["independent_arb"] = {
                    "inertia": counts, "center_gap_e12": center_gap,
                    "closed_gap_e12": self.tick(
                        (arb(center_gap)/TICKS-variation-arb(1)/10**9).lower())}
                self.arb_checks -= 1
        record["excluded"] = excluded
        record["certified_index_three"] = stable
        self.trace.append(record)
        return excluded, stable

    def refine(self, partition):
        # Visit every wide tile before spending remaining certificates on
        # children. Record each original tile's closed partition separately.
        pending = [(row["target"], row["target"], row["reference_parameter_branches"])
                   for row in partition.remaining]
        leaves = defaultdict(list)
        rows = []
        while pending:
            wave, pending = pending, []
            for original, tile, refs in wave:
                rects = partition.closed_remainder(tile)
                if rects and len(self.trace) < self.budget:
                    excluded, stable = self.check(tile)
                    if excluded:
                        rects = []
                    elif not stable and tile[2] > partition.args.magnetic_width:
                        pending.extend((original, child, refs) for child in partition.split(tile))
                        continue
                leaves[original].append(tile)
                if rects:
                    rows.append({"target": tile, "target_closed_rectangles": rects,
                                 "reference_parameter_branches": refs})
        for original, items in leaves.items():
            partition.audit(items, original)
        return sorted(rows, key=lambda row: row["target"])


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cover", type=Path, default=ROOT / "cover.jsonl")
    parser.add_argument("--magnetic", type=Path, default=ARCHIVES/"magnetic-refined-torus-cover.out")
    parser.add_argument("--six", type=Path, default=ARCHIVES/"light-feedback-area-six.out")
    parser.add_argument("--refined", type=Path, default=ARCHIVES/"magnetic-independent-depth3.out")
    parser.add_argument("--collar", type=Path, default=ROOT / "collar.json")
    parser.add_argument("--endpoint-cover", type=Path, default=
                        ROOT / "joint-cover.jsonl")
    parser.add_argument("--strength", type=Fraction, nargs=2, default=[Fraction(0), Fraction(1)])
    parser.add_argument("--steps", type=int, default=96)
    parser.add_argument("--target-width", type=int, choices=(1, 2, 4, 8), default=8)
    parser.add_argument("--reference-width", type=int, choices=(8, 16, 32, 64, 128, 256, 512, 1024), default=64)
    parser.add_argument("--local-width", type=int, default=64)
    parser.add_argument("--tube-budget", type=int, default=16)
    parser.add_argument("--magnetic-budget", type=int, default=100)
    parser.add_argument("--magnetic-width", type=int, choices=(1, 2, 4, 8), default=4)
    parser.add_argument("--arb-checks", type=int, default=2)
    parser.add_argument("--deep-target-width", type=int, choices=(1, 2, 4, 8), default=8)
    args = parser.parse_args()
    assert 0 <= args.strength[0] <= args.strength[1] <= 1
    assert args.steps > 0 and args.tube_budget >= 0 and args.magnetic_budget >= 0
    ctx.prec, ctx.threads = 160, 1
    joint = source("light-feedback-joint-cover")
    slab, branches, masks, inputs = load_inputs(args, joint)
    gauge = Gauge(slab, args.strength, args.steps)
    partition = Partition(gauge, joint, masks, args)
    for tile, refs in sorted(branches.items()):
        start = len(partition.target_leaves)
        partition.target(tile, refs)
        partition.audit(partition.target_leaves[start:], tile)
    magnet_trace = []
    area_before_magnetic = sum(
        (b-a)*(d-c) for row in partition.remaining
        for a,b,c,d in row["target_closed_rectangles"])
    if args.magnetic_budget and partition.remaining:
        # The published algebraic root and inverse replay uses 128-bit Arb.
        ctx.prec = 128
        magnetic = Magnetic(args.magnetic_budget, args.arb_checks)
        partition.remaining = magnetic.refine(partition)
        magnet_trace = magnetic.trace
        ctx.prec = 160
    if args.deep_target_width < args.target_width:
        rows = []
        for row in partition.remaining:
            tile = row["target"]
            leaves = partition.refine_target_children(tile, row["reference_parameter_branches"], rows)
            partition.audit(leaves, tile)
        partition.remaining = rows
    units = 0
    pair_units = 0
    closed_rectangles = 0
    for row in partition.remaining:
        rects = row["target_closed_rectangles"]
        area = sum((b-a)*(d-c) for a, b, c, d in rects)
        units += area
        closed_rectangles += len(rects)
        pair_units += area*sum(ref[2]**2 for ref, _ in row["reference_parameter_branches"])
    inputs.update({arg.name: sha256(arg.read_bytes()).hexdigest() for arg in
                   (args.cover, args.magnetic, args.six, args.refined, args.collar)})
    emit = joint["encode"]
    for target, ref, box, proof in partition.traces:
        print(emit({"target": target, "reference": ref, "input_e12": box, **proof}))
    for proof in magnet_trace:
        print(emit({"method": "closed-Wilson", **proof}))
    print(emit(dict(
        schema="ch39-global-all-strength-joint-torus-v1", angle_denominator=GRID,
        rectangle_denominator=FINE, strength=list(map(str, args.strength)),
        steps=args.steps, target_width=args.target_width, reference_width=args.reference_width,
        deep_target_width=args.deep_target_width,
        local_width=args.local_width, tube_budget=args.tube_budget,
        target_area_upper=str(Fraction(2*units, FINE**2)),
        target_area_before_fresh_magnetic=str(Fraction(2*area_before_magnetic, FINE**2)),
        magnetic_budget=args.magnetic_budget, magnetic_width=args.magnetic_width,
        magnetic_excluded=sum(row["excluded"] for row in magnet_trace),
        independent_arb_boxes=sum("independent_arb" in row for row in magnet_trace),
        new_magnetic_rows_sha256=joint["digest"](magnet_trace),
        angle_pair_area_upper=str(Fraction(2*pair_units, FINE**2*GRID**2)),
        representative_closed_rectangles=closed_rectangles,
        representative_target_leaves=len(partition.remaining),
        representative_parameter_branches=sum(len(r["reference_parameter_branches"]) for r in partition.remaining),
        minimum_inverse_alpha_lower_e12=gauge.minimum_inverse, tube_counts=dict(gauge.stats),
        counts=dict(partition.counts), source_sha256={**SOURCES, **gauge.hashes},
        input_sha256=inputs, remaining_sha256=joint["digest"](partition.remaining),
        remaining=partition.remaining,
    )))


if __name__ == "__main__":
    main()
