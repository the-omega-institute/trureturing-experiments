"""Replay the full-strength nine-Yukawa/Wilson test on 77,152 actual zeros."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import pairwise
import json
import os
from pathlib import Path
import runpy
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
INPUTS = {
    "feedback-deep-1664.out": "da7fae095b0bda2201857d27ba074edabdf1e8569f2ffe07358aa34818156929",
    "magnetic-refined-torus-cover.out": "538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be",
    "magnetic-independent-depth3.out": "e378ecff967ba74329ca95277b8393a012e8627a25a1c99444332f6d9a2c62b4",
    "light-feedback-area-six.out": "4f50d5bca214bbf34fc1b24855a227a95fee36e9d249d486dd3d3b8784717f78",
}
JOINT_SHA = "6c6e8f77580e9377140e115cbf2bfdf507ff0ad04d01580e227f18c07df8129a"
POINT_SCANNER_SHA = "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328"
REFINEMENT_INPUTS = {
    "92594e670c05aa471bd92f220d54b21488417088547d7d3549d43d61aa142140": 41,
    "0657ffaf2232a6d663d3ceba250fe534a96f06a4cece8717d9bb510cd404c5fd": 1,
}
GRID, FINE, TICKS = 1024, 32768, 10**12
REF = (0, 0, GRID)
COUNT = 77152


def read_pinned(path, expected):
    raw = path.read_bytes()
    actual = sha256(raw).hexdigest()
    if actual != expected:
        raise ValueError(f"{path}: SHA-256 {actual}, expected {expected}")
    return raw


def closed(a, b):
    return (arb(a)/TICKS).union(arb(b)/TICKS)


def phase_cells(codes, floors):
    denominator = 2**177
    rows, margin = [], denominator
    for number, code in enumerate(codes, 1):
        absolute = []
        for floor in floors:
            lo = (2*code-1)*floor*FINE
            hi = (2*code+1)*(floor+1)*FINE
            cell, offset = divmod(lo, denominator)
            gap = min(offset, (cell+1)*denominator-hi)
            assert gap > 0, (number, cell, gap)
            margin = min(margin, gap)
            absolute.append(cell)
        rows.append((number, *absolute))
    return rows, margin*TICKS//denominator


def representative(a, b):
    if a % FINE < FINE//2:
        return a % FINE, b % FINE, 1
    return FINE-1-a % FINE, FINE-1-b % FINE, -1


def catalogue(args, joint):
    for name, digest in INPUTS.items():
        read_pinned(args.inputs/name, digest)
    data, pairs = joint["read_global"](args.inputs/"feedback-deep-1664.out")
    old, magnets = joint["old_and_magnetic"](args.inputs/"magnetic-refined-torus-cover.out")
    refined = joint["refined_magnetic"](args.inputs/"magnetic-independent-depth3.out")
    six = joint["six_rectangles"](args.inputs/"light-feedback-area-six.out", magnets[3])
    manifest = args.magnetic_points/"candidates.json"
    if args.magnetic_table is not None:
        table, continuation = args.magnetic_table, None
    else:
        table = args.magnetic_points/"magnetic-prefix64.jsonl"
        continuation = args.magnetic_points/"full-magnetic-index"
    point_rows, audit, shards = joint["point_indices"](manifest, table, continuation, full_rows=True)

    zeros, codes = joint["read_heights"](args.extension)
    assert len(codes) == COUNT and all(a < b for a, b in pairwise(codes))
    floors = zeros["integer_slope_floors"]()
    slopes = zeros["arb_slopes"]()
    assert all(arb(f)/2**96 < s < arb(f+1)/2**96
               for f, s in zip(floors, slopes, strict=True))
    rows, margin = phase_cells(codes, floors)
    targets = {(i//8, j//8) for i, j, _ in pairs}
    targets |= {(127-i, 127-j) for i, j in targets}
    archived_magnetic = json.loads((args.inputs/"magnetic-refined-torus-cover.out")
                                  .read_bytes().splitlines()[-1])["cover"]
    assert archived_magnetic["size"] == 512 and archived_magnetic["fine_size"] == FINE
    clipped = {joint["square"](i, j, 1, 512)
               for i, j, index in archived_magnetic["whole"] if index != 3}
    clipped.update((i, i+1, start, end)
                   for i, start, end, index in archived_magnetic["fine_rows"] if index != 3)
    groups = {
        "old_magnetic_zero": old,
        "magnetic_zero_two": clipped,
        "refined_magnetic_two": refined,
        "six_feedback_rectangles": six,
    }
    masks = {label: joint["masks_for_targets"](targets, boxes)
             for label, boxes in groups.items()}
    actual, status = [], {}
    for number, a, b in rows:
        i, j = a % FINE, b % FINE
        key = i//256, j//256
        if key not in targets:
            status[number] = "archived_full_feedback_cover"
            continue
        actual.append([number, i, j])
        for label, mask in masks.items():
            if mask[key][i % 256] >> (j % 256) & 1:
                status[number] = label
                break
    assert len(actual) == 4062 and len(rows)-len(actual) == 73090
    assert joint["digest"](actual) == "bedcea7b1c1e757ae44675b9ac4d378601f482310553172ac6f4634987387529"
    for number, label in status.items():
        if label in ("magnetic_zero_two", "refined_magnetic_two"):
            expected = 0 if label == "magnetic_zero_two" else 2
            assert point_rows[number]["I"] == expected
    remaining = [n for n, _, _ in actual if n not in status]
    assert len(remaining) == 736
    assert joint["digest"](remaining) == "2d2387a7d61b021a78274e1ab494a236b970bed2eb94100ed53b487df1ad0586"

    # Carry the previous *full-feedback* reference branches, including every
    # excluded sibling. The inherited partition is checked in integer area.
    previous_excluded = {}
    for tile, ref in data["pair_partition"]["reference_excluded"]:
        previous_excluded.setdefault(tuple(tile), []).append(tuple(ref))
    whole_magnetic = joint["masks_for_targets"](targets, magnets[0] | magnets[2])
    live = set(remaining)
    newly_covered = {n for n,i,j in actual if n in live
                     and whole_magnetic[i//256,j//256][i%256] >> (j%256) & 1}
    assert len(newly_covered) == 6
    return (rows, status, remaining, newly_covered, codes, slopes, margin, data, pairs,
            previous_excluded, point_rows, audit, shards, zeros)


class Direct:
    def __init__(self, joint, data):
        spectral = joint["checked_source"]("free-torus-newton-cover")
        global_source = joint["checked_source"]("light-yukawa-global-cover")
        loaded = {}
        with patch.object(runpy, "run_path", spectral["source_loader"](loaded)):
            free, refined, light = [runpy.run_path(str(ROOT / f"ch39-{name}.py"))
                                    for name in ("free-reference-chiral-gauge",
                                                 "refined-340-gauge", "light-yukawa-magnetic-targets")]
        spectral_name = "ch39-free-torus-newton-cover.py"
        loaded[spectral_name] = joint["SOURCE_PINS"]["free-torus-newton-cover"]
        assert loaded == data["source_sha256"]
        ctx.prec = 160
        self.flow = spectral["flow_with_sensitivities"](refined, free)
        self.spectral, self.refined, self.light = spectral, refined, light
        self.global_source = global_source
        self.model = free["same"]["load_model"]()
        ctx.prec = 160
        self.bounds = free["tower"]["rank_bounds"](self.model)
        self.tower = free["tower"]
        self.all_logs = light["bands_as_logs"](self.bounds, free["CHARGES"])
        self.target_bands, self.projection = spectral["spectral_tools"](
            free, self.model, self.bounds, self.flow.weights)
        self.support = self.flow.reference_support(self.model, self.bounds)
        self.feedback = tuple(closed(*v) for v in data["common_projected_feedback_e12"])
        self.strips = [tuple(closed(*v) for v in row)
                       for row in data["two_projection_strips_e12"]]
        self.normalization = [9*arb(32).log()*sum(row) for row in self.flow.weights]
        self.blocks = []
        for q in self.bounds:
            fixed, moving = self.tower["fixed_and_moving"](self.model, q)
            for i, j, _, _ in moving:
                fixed[i, i] += 1
                fixed[j, j] += 1
            self.blocks.append((q, fixed, moving))

    def target(self, turns, *, eigenvalues, weights=None):
        log32 = arb(32).log()
        logs, determinants = [], []
        for q, fixed, moving in self.blocks:
            matrix = acb_mat(fixed)
            phases = [acb(0, 2*arb.pi()*q*turn).exp() for turn in turns]
            for i, j, axis, weight in moving:
                matrix[i, j] = weight*phases[axis]
                matrix[j, i] = matrix[i, j].conjugate()
            det = matrix.det()
            assert det.imag.contains(0) and det.real > 0
            loss = sum((arb("1.001")+arb("0.00007")/lo).log()
                       for lo, _ in self.bounds[q])
            determinants.append((det.real.log()+(-loss).union(0))/2-9*log32)
            if eigenvalues:
                levels = self.tower["ordered_eigenvalues"](matrix)
                row = []
                for val, (floor, cap) in zip(levels, self.bounds[q], strict=True):
                    lo = max(floor, ((val-arb("0.00007"))/arb("1.001")).lower())
                    hi = min(cap, val.upper())
                    assert 0 < lo <= hi
                    row.append(lo.union(hi).log()/2-log32)
                logs.append(row)
                determinants[-1] = determinants[-1].intersection(sum(row))
        if weights is None:
            weights = self.flow.weights
        scores = tuple(self.refined["dot"](w, determinants) for w in weights)
        return logs, scores

    def strip(self, scores):
        corrected = [a+b for a, b in zip(scores, self.normalization, strict=True)]
        gaps = []
        for stripe in self.strips:
            distance = [self.global_source["gap_ticks"](a, b)
                        for a, b in zip(corrected, stripe, strict=True)]
            axis = max(range(2), key=distance.__getitem__)
            if distance[axis] <= 0:
                return None
            gaps.append([axis, distance[axis]])
        return gaps

    @cache
    def reference(self, tile):
        if tile == REF:
            return self.all_logs, self.support
        return (self.spectral["mass_bands"](self.target_bands(tile)),
                self.projection.cell(*tile))

    def contract(self, target, score, tile, box, passes, local):
        reference, ref_score = self.reference(tile)
        dot = self.refined["dot"]
        ticks = self.light["outward_bounds"]
        gap_ticks = self.global_source["gap_ticks"]
        trace = []
        for _ in range(passes):
            midpoint = tuple(b.mid() for b in box)
            jacobian, responses = self.flow.enclosure(target, reference, *box, 64)
            inverse = self.refined["preconditioner"](jacobian)
            if inverse is None:
                break
            offset = self.spectral["taylor_offset"](
                self.flow, target, reference, midpoint, responses, dot)
            values = [a+12*b+c for a, b, c in zip(offset, score, ref_score, strict=True)]
            image, _ = self.refined["newton"](box, midpoint, values, jacobian, inverse)
            feedback = [dot(row, self.feedback) for row in inverse]
            if local:
                directions = [tuple(dot(row, col) for col in zip(*self.flow.rows))
                              for row in inverse]
                _, direct = self.light["feedback"](
                    self.flow, target, reference, *box, directions, steps=512)
                feedback = [a.intersection(b) for a,b in zip(feedback, direct, strict=True)]
            image = tuple(x-y for x, y in zip(image, feedback, strict=True))
            record = {"input_e12": ticks(box), "image_e12": ticks(image),
                      "projected_feedback_e12": ticks(feedback), "local": local}
            trace.append(record)
            for axis, (x, y) in enumerate(zip(box, image, strict=True)):
                gap = gap_ticks(x, y)
                if gap > 0:
                    record["separation"] = [axis, gap]
                    return None, trace
            if not all(x.overlaps(y) for x, y in zip(box, image, strict=True)):
                break
            box = tuple(x.intersection(y) for x, y in zip(box, image, strict=True))
        return box, trace

    def scan(self, target, score, initial, archived, depth, passes):
        leaves, unresolved, trace = list(archived), [], []
        stack = [(ref, box) for ref, box in reversed(initial)]
        min_width = GRID >> depth
        while stack:
            tile, box = stack.pop()
            local = tile[2] <= min_width
            box, steps = self.contract(target, score, tile, box, passes, local)
            trace.append([tile, steps])
            if box is None:
                leaves.append(tile)
            elif tile[2] > min_width:
                stack.extend((child, box) for child in reversed(self.global_source["split"](tile)))
            else:
                leaves.append(tile)
                unresolved.append([tile, self.light["outward_bounds"](box)])
        self.global_source["partition_units"](leaves, REF)
        return unresolved, trace


class ReferenceRefinement:
    def __init__(self, direct):
        self.direct = direct
        self.dot = direct.refined["dot"]
        anchor = direct.spectral["mass_bands"](direct.target_bands((255, 767, 1)))
        ref = direct.spectral["mass_bands"](direct.target_bands((512, 0, 1)))
        jac, _ = direct.flow.enclosure(anchor, ref, -arb(2)/5, arb(28), 64)
        self.inverse = direct.refined["preconditioner"](jac)
        assert self.inverse is not None
        name = "ch39-newton-remainder-reference.py"
        read_pinned(ROOT/name, "6c5ff2ba6124dfd04ae863147f1e6d6b0705fafaf2d11a3b53bd0b6688072fec")
        implementation = runpy.run_path(str(ROOT/name))
        self.flow = implementation["tight_flow"](direct.refined, direct.flow.free, arb)
        self.flow.rows = self.transform(direct.flow.rows)
        self.flow.weights = self.transform(direct.flow.weights)
        self.bands, self.projection = direct.spectral["spectral_tools"](
            self.flow.free, direct.model, direct.bounds, self.flow.weights)
        self.feedback = tuple(self.dot(row, direct.feedback) for row in self.inverse)
        self.partition = direct.global_source["partition_units"]
        self.split = direct.global_source["split"]
        self.bounds = direct.light["outward_bounds"]

    def transform(self, rows):
        return tuple(tuple(self.dot(row, column) for column in zip(*rows, strict=True))
                     for row in self.inverse)

    def context(self, target, reference, box, *, local):
        point = box[0].upper(), box[1].mid()
        jacobian, derivatives = self.flow.enclosure(target, reference, box[0].union(point[0]), box[1], 64)
        center = self.direct.spectral["midpoint_table"]
        endpoint = self.flow.taylor(center(target), center(reference), *point)
        offsets, ref_terms = [], []
        for row, weights, slopes in zip(self.flow.rows, self.flow.weights, derivatives, strict=True):
            offset = self.dot(row, endpoint)
            terms = []
            for weight, t, r, slope in zip(weights, target, reference, slopes, strict=True):
                offset += 12*sum((d-weight)*(b-b.mid())-weight*b.mid()
                                 for b,d in zip(t,slope[:9],strict=True))
                offset -= weight*sum(b.mid() for b in r)
                terms.append(tuple((d-weight, b.mid()) for d,b in zip(slope[9:],r,strict=True)))
            offsets.append(offset)
            ref_terms.append(terms)
        feedback = self.feedback
        if local:
            _, variation = self.direct.light["feedback"](
                self.flow, target, reference, *box, self.flow.rows)
            feedback = tuple(a.intersection(b) for a,b in zip(feedback, variation, strict=True))
        return point, jacobian, offsets, ref_terms, feedback

    @cache
    def masses(self, tile):
        return self.direct.spectral["mass_bands"](self.bands(tile))

    def check(self, tile, box, score, reference, context):
        point, jac, offsets, terms, feedback = context
        ref_score = self.projection.cell(*tile)
        values = []
        for constant, st, sr, errors in zip(offsets, score, ref_score, terms, strict=True):
            error = sum(slope*(level-center)
                        for levels, row in zip(reference, errors, strict=True)
                        for level, (slope,center) in zip(levels,row,strict=True))
            values.append(constant+12*st+sr+error)
        for axis, (f, row, d) in enumerate(zip(values, jac, feedback, strict=True)):
            displacement = [x-a for x,a in zip(box,point,strict=True)]
            value = f+d+self.dot(row, displacement)
            lo, hi = self.bounds([value])[0]
            if lo > 0 or hi < 0:
                return None, {"axis": axis, "residual_e12": [lo,hi]}
        image, _ = self.direct.refined["newton"](box, point, values, jac, ((1,0),(0,1)))
        image = tuple(m-d for m,d in zip(image, feedback, strict=True))
        ticks_box, ticks_image = self.bounds(box), self.bounds(image)
        for axis, ((a,b),(c,d)) in enumerate(zip(ticks_box,ticks_image,strict=True)):
            if c > b or a > d:
                return None, {"axis": axis, "box_e12": ticks_box, "image_e12": ticks_image}
        if not all(x.overlaps(y) for x,y in zip(box,image,strict=True)):
            return box, None
        return tuple(x.intersection(y) for x,y in zip(box,image,strict=True)), None

    def scan(self, target, score, initial, minimum_width, local_width):
        leaves, trace = [], []
        for root, original in initial:
            global_ref = self.direct.all_logs
            shared = self.context(target, global_ref, original, local=False)
            stack = [(root, original, global_ref, shared)]
            region = []
            while stack:
                tile, box, reference, context = stack.pop()
                narrowed, proof = self.check(tile, box, score, reference, context)
                if narrowed is not None and tile[2] <= local_width:
                    ref = self.masses(tile)
                    narrowed, proof = self.check(tile, narrowed, score, ref, context)
                    if narrowed is not None:
                        reference = ref
                        context = self.context(target, reference, narrowed, local=True)
                        narrowed, proof = self.check(tile, narrowed, score, reference, context)
                if narrowed is None:
                    trace.append([tile, proof])
                    region.append(tile)
                elif tile[2] == minimum_width:
                    leaves.append([tile, self.bounds(narrowed)])
                    region.append(tile)
                else:
                    stack.extend((child, narrowed, reference, context)
                                 for child in reversed(self.split(tile)))
            self.partition(region, root)
        return leaves, trace


def refine_catalogue(args, direct, joint, rows, codes, slopes, zeros):
    raw = args.refine.read_bytes()
    prior_sha = sha256(raw).hexdigest()
    terminal = raw.splitlines()[-1]
    expected_targets = REFINEMENT_INPUTS[sha256(terminal).hexdigest()]
    prior = json.loads(terminal)
    digest = joint["digest"]
    assert prior["stage"] == "complete"
    assert digest(prior["rows"]) == prior["rows_sha256"]
    assert digest(prior["remaining"]) == prior["remaining_sha256"]
    assert len(prior["remaining"]) == prior["counts"]["unresolved"] == expected_targets
    first_id, last_id = 1, len(rows)
    assert [row[0] for row in prior["rows"]] == list(range(first_id,last_id+1))
    pipeline = ReferenceRefinement(direct)
    emit = lambda row: print(joint["encode"](row), flush=True)
    emit(dict(stage="refinement", prior_sha256=prior_sha,
              min_reference_width=args.minimum_width, local_reference_width=args.local_width))
    labels = {}
    unresolved = []
    for n, regions in prior["remaining"]:
        _, a, b = rows[n-1]
        _, _, sign = representative(a,b)
        height = zeros["height_ball"](codes[n-1])
        turns = [(s*height-k//FINE)*sign for s,k in zip(slopes,(a,b),strict=True)]
        logs, scores = direct.target(turns, eigenvalues=True, weights=pipeline.flow.weights)
        initial = [(tuple(tile), joint["parameter_box"](direct, box)) for tile,box in regions]
        left, trace = pipeline.scan(logs, scores, initial, args.minimum_width, args.local_width)
        label = "unresolved" if left else "point_feedback_refined"
        if left:
            unresolved.append([n,left])
        labels[n] = label
        emit(dict(number=n, status=label, initial=regions, trace=trace, remaining=left))
    full = [[n,a,b,labels.get(n,label)] for n,a,b,label in prior["rows"]]
    counts = Counter(row[-1] for row in full)
    assert len(full) == sum(counts.values()) == COUNT
    assert [n for n,_,_,label in full if label=="unresolved"] == [n for n,_ in unresolved]
    emit(dict(stage="complete", counts=counts, remaining=unresolved, rows=full,
              rows_sha256=digest(full), remaining_sha256=digest(unresolved),
              initial_remaining_sha256=prior["initial_remaining_sha256"]))


def main():
    global ROOT
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--replay-source", type=Path, default=ROOT)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--extension", type=Path)
    parser.add_argument("--magnetic-points", type=Path, required=True)
    parser.add_argument("--magnetic-table", type=Path, help="complete 1..3625 magnetic scanner JSONL")
    parser.add_argument("--depth", type=int, default=1)
    parser.add_argument("--passes", type=int, default=2)
    parser.add_argument("--magnetic-missing", action="store_true")
    parser.add_argument("--refine", type=Path, help="The audited first whole-catalogue run")
    parser.add_argument("--minimum-width", type=int, choices=(1,2,4,8,16,32), default=16)
    parser.add_argument("--local-width", type=int, choices=(8,16,32,64), default=32)
    args = parser.parse_args()
    if args.minimum_width > args.local_width:
        parser.error("minimum-width cannot exceed local-width")
    if not 0 <= args.depth <= 10 or args.passes < 1:
        parser.error("depth must be in 0..10 and passes must be positive")

    ROOT = args.replay_source.resolve()
    ctx.prec, ctx.threads = 160, 1
    path = ROOT/"ch39-light-feedback-joint-cover.py"
    read_pinned(path, JOINT_SHA)
    joint = runpy.run_path(str(path))
    (rows, status, remaining, newly_covered, codes, slopes, margin, data, pairs, archived,
     point_rows, audit, shards, zeros) = catalogue(args, joint)
    encode, digest = joint["encode"], joint["digest"]
    emit = lambda value: print(encode(value), flush=True)
    emit(dict(stage="input", samples=COUNT, remaining=remaining, phase_margin_e12=margin,
              inputs=INPUTS, public_joint_source_sha256=JOINT_SHA,
              point_manifest_sha256="bb37365629841148e8c177eace2554afc9d66b776734ae388a9e819d4d9151aa",
              point_rows_sha256=audit["rows_sha256"], point_shards=shards,
              first_height_sha256=zeros["HEIGHTS_SHA"], extension_height_sha256=joint["EXTENSION_SHA"],
              strength=1, reference_denominator=GRID, target_denominator=FINE,
              parameter_window=["[-9/20,-2/5]", "[12*log(10),13*log(10)]"],
              depth=args.depth, passes=args.passes))
    direct = Direct(joint, data)
    if args.refine is not None:
        refine_catalogue(args, direct, joint, rows, codes, slopes, zeros)
        return
    carry, strip_excluded = [], []
    for n in remaining:
        _, a, b = rows[n-1]
        i, j, sign = representative(a, b)
        height = zeros["height_ball"](codes[n-1])
        turns = [(s*height-k//FINE)*sign for s, k in zip(slopes, (a,b), strict=True)]
        _, score = direct.target(turns, eigenvalues=False)
        gaps = direct.strip(score)
        magnet = point_rows.get(n)
        if gaps is not None:
            strip_excluded.append(n)
            status[n] = "point_feedback_strips"
            emit(dict(number=n, fragment=[i,j], status=status[n], strip_gaps_e12=gaps,
                      magnetic=magnet))
        elif magnet is not None and magnet["I"] != 3:
            status[n] = "point_magnetic"
            emit(dict(number=n, fragment=[i,j], status=status[n], magnetic=magnet))
        elif n in newly_covered:
            status[n] = "whole_magnetic_zero_two"
            emit(dict(number=n, fragment=[i,j], status=status[n]))
        else:
            carry.append((n, i, j, turns, magnet))
    emit(dict(stage="point_strips_complete", strip_excluded=len(strip_excluded),
              pending=[item[0] for item in carry]))

    if args.magnetic_missing and any(m is None for _, _, _, _, m in carry):
        import sys
        sys.path.insert(0, str(ROOT))
        path = ROOT/"ch39-free-reference-candidate-magnetic-index.py"
        read_pinned(path, POINT_SCANNER_SHA)
        scanner = runpy.run_path(str(path))
        ctx.prec = 128
        magnetic_data = scanner["prepare"]()
        ctx.prec = 160
    else:
        scanner = None

    unresolved = []
    for n, i, j, turns, magnet in carry:
        if scanner is not None and magnet is None:
            magnet = scanner["certify"](magnetic_data, [2*arb.pi()*turn for turn in turns])
            if magnet["status"] == "invertible" and magnet["I"] != 3:
                status[n] = "fresh_point_magnetic"
                emit(dict(number=n, fragment=[i,j], status=status[n], magnetic=magnet))
                continue
        parent = i//256*8, j//256*8, 8
        logs, score = direct.target(turns, eigenvalues=True)
        initial = [(tuple(row["reference"]), joint["parameter_box"](direct, row["parameters_e12"]))
                   for row in pairs[parent]]
        left, trace = direct.scan(logs, score, initial, archived.get(parent, []),
                                  args.depth, args.passes)
        status[n] = "unresolved" if left else "point_feedback_newton"
        if left:
            unresolved.append([n, left])
        emit(dict(number=n, fragment=[i,j], status=status[n], magnetic=magnet,
                  prior_feedback_target=parent, prior_feedback_excluded=archived.get(parent, []),
                  scores_e12=direct.light["outward_bounds"](score), trace=trace, remaining=left))

    full = [[n, a % FINE, b % FINE, status[n]] for n, a, b in rows]
    counts = Counter(status.values())
    assert len(status) == sum(counts.values()) == COUNT
    assert counts["unresolved"] == len(unresolved)
    assert [n for n, _, _, label in full if label == "unresolved"] == [n for n, _ in unresolved]
    emit(dict(stage="complete", counts=counts, remaining=unresolved, rows=full,
              rows_sha256=digest(full), remaining_sha256=digest(unresolved),
              initial_remaining_sha256=digest(remaining)))


if __name__ == "__main__":
    main()
