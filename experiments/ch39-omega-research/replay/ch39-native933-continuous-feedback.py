"""Replay the 933 restored closed leaves at continuous light-Yukawa strength."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parent
CACHE = Path(".cache")
NATIVE_PATH = CACHE/"ch39-sshx30-1796064143087/spin-native-leaves-dec1-leaves.out"
NATIVE_SHA = "4ce36f6860371d4e3d633c7dc322f161a8811b7da5c32291ff2aae0b9b410b6d"
NATIVE_SOURCE = "f1f65ff7d42cb452c0dde5d76cbf69ff0cf67f7198b3286817bf7a6313a0991d"
SEVEN_SOURCE = "b8a491a394799edb18043530e5e446db9023bd3daac3c9fb830c69225c473bb6"
GRID, FINE, TICKS = 1024, 32768, 10**12
REF = (0, 0, GRID)
HALVES = ((Fraction(0), Fraction(1, 2)), (Fraction(1, 2), Fraction(1)))
COARSE_REFS = {(x, y, 64) for x, y in product(range(0, GRID, 64), repeat=2)}


def load_inputs(args):
    path = ROOT/"ch39-deep-leaves-native-gauge.py"
    assert sha256(path.read_bytes()).hexdigest() == NATIVE_SOURCE
    native = runpy.run_path(str(path))
    pinned = native["pinned"]
    strip_path = ROOT/"ch39-all-strength-crossing-strip.py"
    pinned(strip_path, native["STRIP_SOURCE_SHA"])
    strip = runpy.run_path(str(strip_path))
    diagonal = strip["load"]("ch39-all-strength-diagonal-sixteen.py", strip["DIAGONAL_SHA"])
    refiner = strip["load"]("ch39-all-strength-refined-joint-cells.py", diagonal["REFINER_SHA"])
    upstream = strip["load"](refiner["SOURCE"], refiner["SOURCE_SHA"])
    seven = strip["load"]("ch39-seven-cells-reference-envelope.py", SEVEN_SOURCE)
    paths = {key: (getattr(args, key), digest) for key, (_, digest) in native["INPUTS"].items()}
    paths["native"] = args.native, NATIVE_SHA
    raw = {key: pinned(path, digest) for key, (path, digest) in paths.items()}
    pins = {key: digest for key, (_, digest) in paths.items()}
    rows = list(map(json.loads, raw["native"].splitlines()))
    summary = rows[-1]
    assert summary["input_sha256"] == {k: v for k, v in pins.items() if k != "native"}
    geometry = json.loads(raw["leaves"])
    crossing = list(map(json.loads, raw["strip"].splitlines()))
    original = native["records"](geometry, [r for r in crossing if r["kind"] == "target"], strip)
    native_tiles = {tuple(r["tile"]): r for r in rows if r["kind"] == "target"}
    assert set(native_tiles) == set(original)
    for tile, row in native_tiles.items():
        assert {(tuple(r["box"]), tuple(r["add_back_leaf"]) if r["add_back_leaf"] else None)
                for r in row["closed_rectangles"]} == set(original[tile])
        assert all(refiner["in_box"](box, row["original_parameter_hull_e12"])
                   for box in row["pending_e12"])
    groups = defaultdict(lambda: defaultdict(list))
    seen = set()
    for leaf in summary["closed_residue"]:
        if leaf["add_back_leaf"] is None:
            continue
        code, rect, tile = map(tuple, (leaf["add_back_leaf"], leaf["box"], leaf["tile"]))
        assert code not in seen and (rect, code) in original[tile]
        assert native_tiles[tile]["pending_e12"] and native["containing_tile"](rect, 2) == tile
        seen.add(code)
        groups[native["containing_tile"](rect, 4)][tile].append(rect)
    rects = [rect for tiles in groups.values() for leaves in tiles.values() for rect in leaves]
    assert len(seen) == len(rects) == summary["remaining_add_back_leaves"] == 933
    assert len(groups) == 12 and sum(map(len, groups.values())) == 36
    assert all(not strip["overlap"](a, b) for a, b in combinations(rects, 2))
    assert strip["area"](rects) == 101232
    assert Fraction(summary["independent_add_back_area_upper"]) == target_area(101232)

    early, late, cover = (json.loads(raw[key].splitlines()[-1])
                          for key in ("global_feedback", "parent", "uncut"))
    assert early["remaining_sha256"] == refiner["GEOMETRY_SHA"] == refiner["digest"](early["remaining"])
    assert late["remaining_sha256"] == refiner["digest"](late["remaining"])
    assert late["input_sha256"] == pins["global_feedback"]
    assert geometry["original_remainder_sha256"] == late["parent_geometry_sha256"] == early["remaining_sha256"]
    outer = upstream["source"]("light-yukawa-global-cover")
    (slab, lookup, _), = upstream["audit_cover"](cover, outer["partition_units"])
    assert tuple(map(Fraction, slab["strength"])) == (0, 1)
    restored = set(map(tuple, geometry["replayed_gauge_tiles"]))
    assert groups.keys() <= restored
    early_rows, late_rows = (
        {tuple(r["target"]): r["reference_parameter_branches"] for r in entry["remaining"]}
        for entry in (early, late)
    )
    inputs = {
        tile: initial(tile, lookup, early_rows, late_rows, upstream, refiner, strip)
        for tile in sorted(groups)
    }
    return (strip, diagonal, refiner, upstream, seven, groups, native_tiles, inputs,
            late["source_sha256"], pins)


def initial(tile, lookup, early, late, upstream, refiner, strip):
    x, y, _ = tile
    owner, branches = lookup[x//8, y//8]
    rect = strip["rectangle"](tile)
    assert strip["intersection"](rect, strip["rectangle"](owner)) == rect
    (parent,) = branches
    assert tuple(parent["reference"]) == REF
    uncut_box = parent["parameters_e12"]
    prior = {tuple(ref): box for ref, box in early.get(tile, [])}
    if tile in early:
        assert prior.keys() == COARSE_REFS and len(early[tile]) == len(COARSE_REFS)
    else:
        assert tile not in late
        prior = dict.fromkeys(COARSE_REFS, uncut_box)
    per_slab = dict.fromkeys(HALVES, prior)
    if tile in late:
        per_slab = {slab: {} for slab in HALVES}
        for ref, box, interval in late[tile]:
            ref, slab = tuple(ref), tuple(map(Fraction, interval))
            assert ref not in per_slab[slab] and refiner["in_box"](box, prior[ref])
            per_slab[slab][ref] = box
        assert all(boxes.keys() == COARSE_REFS for boxes in per_slab.values())
    provenance = dict(uncut_tile=owner, uncut_parameter_e12=uncut_box,
                      full_tile_before_feedback_refinement=tile if tile in early else None,
                      full_tile_after_feedback_refinement=tile if tile in late else None)
    result = {}
    for slab, boxes in per_slab.items():
        clipped = [(ref, upstream["intersect_ticks"](box, uncut_box))
                   for ref, box in sorted(boxes.items())]
        result[slab] = ([(ref, box) for ref, box in clipped if nonempty(box)],
                        [(ref, box) for ref, box in clipped if not nonempty(box)])
    return result, provenance


def nonempty(box):
    return all(lo <= hi for lo, hi in box)


def target_area(units):
    return Fraction(2*units, FINE**2)


def strength(interval):
    return list(map(str, interval))


def reference_groups(branches, span):
    groups = defaultdict(list)
    for ref, box in branches:
        x, y, side = ref
        assert side <= span and x % side == y % side == 0
        groups[x//span, y//span].append((ref, box))
    return [groups[key] for key in sorted(groups)]


class Replay:
    def __init__(self, search, seven, diagonal, width, strength_depth):
        self.search = search
        self.emit = search.emit
        self.seven = seven
        self.param_cover = diagonal["param_cover"]
        self.width = width
        self.strength_depth = strength_depth
        self.parameter_gaps = []
        self.parameter_checks = 0

    def contract(self, branches, box):
        overlap = self.search.upstream["intersect_ticks"]
        narrowed = [(ref, overlap(prior, box)) for ref, prior in branches]
        return [(ref, piece) for ref, piece in narrowed if nonempty(piece)]

    def local_refs(self, target, branches, slab, width, budget):
        if not branches:
            return []
        span = max(16, max(ref[2] for ref, _ in branches))
        groups = reference_groups(branches, span)
        while len(groups) > budget:
            span *= 2
            groups = reference_groups(branches, span)
        return [item for group in groups
                for item in self.search.refine(target, group, slab, width, 1, localized=True)]

    def wide(self, tile, branches, slab):
        if not branches:
            return []
        target = self.seven["tile_rect"](tile)
        box = self.seven["box_hull"]([box for _, box in branches])
        trace = []
        pending = self.param_cover(self.search.gauge, tile, REF, box, slab, 2, trace)
        self.parameter_checks += len(trace)
        self.parameter_gaps.extend(r["gap_e12"] for r in trace if r["output_e12"] is None)
        self.emit(dict(kind="parameter_tree", target=tile, strength=strength(slab),
                       input_e12=box, checks=trace, pending_e12=pending))
        if not pending:
            return []
        branches = self.contract(branches, self.seven["box_hull"](pending))
        branches = self.search.refine(target, branches, slab, 32, 2)
        return self.local_refs(target, branches, slab, 16, 12)

    def target_checks(self, region, leaves, branches, context, trace, remaining):
        pending = []
        for ref, box in branches:
            new, proof = self.search.check(region, ref, box, context, True)
            trace.append((region, ref, box, new, proof))
            if new is not None:
                pending.append((ref, new))
            else:
                kind, gap = proof["method"], proof["gap_e12"]
                assert gap > 0
                gaps = self.search.gaps
                gaps[kind] = min(gap, gaps.get(kind, gap))
        if not pending:
            return
        if len(leaves) == 1 and leaves[0] == region:
            remaining[region].extend(pending)
            return
        a, b, c, d = region
        x, y = (a+b)//2, (c+d)//2
        assert a < x < b and c < y < d
        children = [(u, v, z, w) for (u, v), (z, w) in
                    product(((a, x), (x, b)), ((c, y), (y, d)))]
        subsets = [[r for r in leaves if u <= r[0] < r[1] <= v and z <= r[2] < r[3] <= w]
                   for u, v, z, w in children]
        assert sorted(r for group in subsets for r in group) == sorted(leaves)
        for child, subset in zip(children, subsets, strict=True):
            if subset:
                self.target_checks(child, subset, pending, context, trace, remaining)

    def closed_leaves(self, tile, leaves, branches, slab, depth):
        if not branches:
            return {}
        target = self.seven["tile_rect"](tile)
        pending = self.search.refine(target, branches, slab, 16, 2, localized=True)
        remaining = defaultdict(list)
        for group in reference_groups(pending, 16):
            group = self.search.refine(target, group, slab, self.width, 1, localized=True)
            if not group:
                continue
            refs = [ref for ref, _ in group]
            box = self.seven["box_hull"]([box for _, box in group])
            context = self.search.context(target, refs, box, slab, local=True)
            trace = []
            self.target_checks(target, leaves, group, context, trace, remaining)
            self.emit(dict(kind="target_tree", target=tile, leaves=leaves, strength=strength(slab),
                           context_box_e12=box, reference_tiles=refs, checks=trace))
        if not remaining:
            return {}

        # Preserve each target leaf's inherited parameter and reference cover.
        # Identical surviving covers can share an integration at the next slab.
        if depth == 0:
            return {rect: [(strength(slab), cover)] for rect, cover in remaining.items()}
        shared = defaultdict(list)
        for rect, cover in remaining.items():
            shared[canonical(cover)].append(rect)
        mid = sum(slab)/2
        narrowed = defaultdict(list)
        for cover_key, rectangles in sorted(shared.items()):
            cover = [(tuple(ref), box) for ref, box in json.loads(cover_key)]
            # A single remaining leaf supports a smaller spectral enclosure.
            for sub in ((slab[0], mid), (mid, slab[1])):
                self.emit(dict(kind="strength_split", strength=strength(slab),
                               child_strength=strength(sub), target=tile,
                               leaves=rectangles, inherited=cover))
                for rect, pieces in self.strength_leaves(
                    rectangles, cover, sub, depth-1
                ).items():
                    narrowed[rect].extend(pieces)
        return narrowed

    def strength_leaves(self, rects, cover, slab, depth):
        bounds = self.seven["bounds"](rects)
        live = self.local_refs(bounds, cover, slab, 1, 16)
        if not live:
            return {}
        pending = defaultdict(list)
        if len(rects) == 1:
            pending[rects[0]] = live
        else:
            for rect in rects:
                pending[rect].extend(self.local_refs(rect, live, slab, 1, 16))
        remaining = defaultdict(list)
        for rect, branches in sorted(pending.items()):
            if not branches:
                continue
            if depth == 0:
                remaining[rect].append((strength(slab), branches))
                continue
            middle = sum(slab)/2
            for sub in ((slab[0], middle), (middle, slab[1])):
                self.emit(dict(kind="strength_split", strength=strength(slab),
                               child_strength=strength(sub), leaves=[rect], inherited=branches))
                remaining[rect].extend(self.strength_leaves(
                    [rect], branches, sub, depth-1
                ).get(rect, []))
            if not remaining[rect]:
                del remaining[rect]
        return remaining

    def run(self, groups, native_tiles, inputs):
        results = []
        for tile, children in sorted(groups.items()):
            slabs, provenance = inputs[tile]
            remaining = defaultdict(list)
            all_leaves = [r for leaves in children.values() for r in leaves]
            per_slab = []
            for slab in HALVES:
                branches, empty = slabs[slab]
                self.emit(dict(kind="wide_input", target=tile, strength=strength(slab),
                               provenance=provenance, branches=branches, empty_intersections=empty))
                branches = self.wide(tile, branches, slab)
                slab_remaining = {}
                for child, leaves in sorted(children.items()):
                    native = native_tiles[child]["pending_e12"]
                    pending = self.contract(branches, self.seven["box_hull"](native))
                    self.emit(dict(kind="child_input", target=child, strength=strength(slab),
                                   native_parameter_boxes_e12=native, branches=pending, leaves=leaves))
                    slab_remaining.update(self.closed_leaves(
                        child, leaves, pending, slab, self.strength_depth))
                for rect, pieces in slab_remaining.items():
                    remaining[rect].extend(pieces)
                per_slab.append(dict(strength=strength(slab),
                                     remaining_leaves=len(slab_remaining),
                                     remaining_units=self.search.area(slab_remaining)))
            assert remaining.keys() <= set(all_leaves)
            row = dict(kind="target", target=tile, input_leaves=len(all_leaves),
                       input_units=self.search.area(all_leaves),
                       remaining_leaves=len(remaining), remaining_units=self.search.area(remaining),
                       slabs=per_slab,
                       remaining=[dict(leaf=rect, branches=pieces)
                                  for rect, pieces in sorted(remaining.items())])
            self.emit(row)
            print(tile, len(all_leaves), per_slab, flush=True, file=sys.stderr)
            results.append(row)
        return results


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


def covered_strength(rows):
    # Every reported interval is a closed over-cover of all candidates. The
    # complement has open endpoints unless a boundary of [0,1] is certified.
    pending = sorted(tuple(map(Fraction, slab)) for row in rows for leaf in row["remaining"]
                     for slab, branches in leaf["branches"] if branches)
    union = []
    for lo, hi in pending:
        assert 0 <= lo < hi <= 1
        if union and lo <= union[-1][1]:
            union[-1] = union[-1][0], max(hi, union[-1][1])
        else:
            union.append((lo, hi))
    certified = []
    cursor = Fraction(0)
    for lo, hi in union:
        if cursor < lo:
            certified.append(dict(strength=strength((cursor, lo)),
                                  closed=[cursor == 0, False]))
        cursor = hi
    if cursor < 1:
        certified.append(dict(strength=strength((cursor, Fraction(1))),
                              closed=[not union, True]))
    return [strength(slab) for slab in union], certified


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, default=NATIVE_PATH)
    parser.add_argument("--reference-width", type=int, choices=(1, 2, 4, 8), default=2)
    parser.add_argument("--strength-depth", type=int, choices=range(0, 7), default=2,
                        help="additional closed bisections after the two inherited halves")
    for key, path in (
        ("parent", "ch39-sshx30-1796064143087/all-t-joint-local-feedback-1201-two.out"),
        ("strip", "ch39-crossing-strip-6b0e-cover.jsonl"),
        ("leaves", "ch39-sshx30-1796064143087/real-overlap-magnetic-1201-arb.out"),
        ("uncut", "ch39-all-strength-6b0e7055/cover.jsonl"),
        ("global_feedback", "ch39-sshx30-1796064143087/dec1-public-all-strength.jsonl"),
    ):
        parser.add_argument("--"+key.replace("_", "-"), type=Path, default=CACHE/path)
    args = parser.parse_args()
    data = load_inputs(args)
    strip, diagonal, refiner, upstream, seven, groups, native_tiles, inputs, upstream_pins, pins = data
    with redirect_stdout(sys.stderr):
        gauge, source_pins = refiner["local_gauge"](upstream, upstream_pins)
    search = seven["Search"](gauge, upstream["source"]("free-torus-newton-cover"), upstream, strip)
    replay = Replay(search, seven, diagonal, args.reference_width, args.strength_depth)
    results = replay.run(groups, native_tiles, inputs)
    before = sum(row["input_units"] for row in results)
    units = sum(row["remaining_units"] for row in results)
    assert before == 101232 and sum(r["input_leaves"] for r in results) == 933
    retained = sum(row["remaining_leaves"] for row in results)
    pending_strength, certified = covered_strength(results)
    search.emit(dict(kind="summary", schema="ch39-native933-continuous-feedback-v1",
                     strength=["0", "1"], slabs=[strength(slab) for slab in HALVES],
                     reference_width=args.reference_width, strength_depth=args.strength_depth,
                     input_sha256=pins, source_sha256=source_pins,
                     leaf_angle_denominator=FINE, reference_angle_denominator=GRID,
                     parameter_denominator=TICKS, input_leaves=933, input_units=before,
                     excluded_leaves=933-retained, remaining_leaves=retained, remaining_units=units,
                     input_area_both_signs=str(target_area(before)),
                     remaining_area_both_signs=str(target_area(units)),
                     parameter_checks=replay.parameter_checks,
                     minimum_parameter_gap_e12=min(replay.parameter_gaps, default=None),
                     minimum_inverse_alpha_lower_e12=min(x for x in (gauge.minimum_inverse, search.floor)
                                                         if x is not None),
                     search_counts=search.counts, minimum_gap_e12=search.gaps,
                     pending_strength=pending_strength, certified_strength=certified,
                     target_ledger_sha256=sha256(canonical(results).encode()).hexdigest()))


if __name__ == "__main__":
    main()
