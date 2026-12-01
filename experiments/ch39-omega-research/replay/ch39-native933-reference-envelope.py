"""Replay closed gauge exclusions for the 933 add-back leaves at full feedback."""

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
PRIOR_RUN = CACHE/"ch39-sshx30-1796064143087"
DIAGONAL_RESULT = "5e072499c9ae822274e22ba84ec3ebcbe9c8ac15b7a7746d6c06f7ff41de9a5e"
SOUTH_RESULT = "876d005b8b885f30a046351a32de0b4b23cbf96d8eca000d78ff9ee956e08c4d"
SOUTH_SOURCE = "8e54dbc7a7b95c64f2ecb7b47ff24f38fca7cec8a1595b8718546487577b2983"
NORTH_RESULT = "b50e9f15bb244c2c7ea5d561695e61fbf3e231b64ba6662120b5e26e2fa0a148"
NATIVE = "4ce36f6860371d4e3d633c7dc322f161a8811b7da5c32291ff2aae0b9b410b6d"
NATIVE_SOURCE = "f1f65ff7d42cb452c0dde5d76cbf69ff0cf67f7198b3286817bf7a6313a0991d"
SEVEN = "258252db4fd21770ba1e58021b09fd143ab877966bb93d54b4e0fdcc1cf67862"
SEVEN_SOURCE = "b8a491a394799edb18043530e5e446db9023bd3daac3c9fb830c69225c473bb6"
ENDPOINT = (Fraction(1), Fraction(1))
REFERENCE = (0, 0, 1024)
GRID, FINE = 1024, 32768


def json_lines(raw):
    return [json.loads(line) for line in raw.splitlines()]


def unit_rows(rectangles):
    rows = {}
    for a, b, c, d in rectangles:
        assert a <= b and c <= d
        if a == b or c == d:
            continue
        bits = ((1 << (b-a))-1) << a
        for y in range(c, d):
            rows[y] = rows.get(y, 0) | bits
    return rows


def southern_area(parent, strip, crossing, previous, pinned):
    diagonal = json_lines(pinned(PRIOR_RUN/"diagonal-sixteen-worker-verified.jsonl",
                                 DIAGONAL_RESULT))
    north = json_lines(pinned(PRIOR_RUN/"northern-strip-worker-verified.jsonl", NORTH_RESULT))
    assert all(rows[-1]["input_sha256"] == previous["parent_sha256"]
               for rows in (diagonal, north, crossing))
    assert diagonal[-1]["remaining_targets"] == north[-1]["remaining_targets"] == []
    base = {tuple(row["target"]): row["target_closed_rectangles"] for row in parent["remaining"]}
    diagonal_tiles = {tuple(row["target"]) for row in diagonal[:-1] if "target" in row}
    north_tiles = {tuple(row["target"]): row["covered_rectangles"] for row in north[:-1]}
    crossing_tiles = {tuple(row["target"]): row["original_rectangles"]
                      for row in crossing if row["kind"] == "target"}
    used = diagonal_tiles | north_tiles.keys() | crossing_tiles.keys()
    south_tiles = base.keys() - used
    assert len(used) == 48 and tuple(map(len, (diagonal_tiles, north_tiles, crossing_tiles,
                                             south_tiles))) == (16, 12, 20, 20)
    assert all(unit_rows(rects) == unit_rows(base[tile])
               for group in (north_tiles, crossing_tiles) for tile, rects in group.items())
    assert all(base[tile] == [list(strip["rectangle"](tile))] for tile in diagonal_tiles | south_tiles)
    assert {tile[1] for tile in south_tiles} == {752, 756, 760}
    count = lambda tiles: Fraction(2*sum(strip["area"](base[tile]) for tile in tiles), FINE**2)
    diagonal_area = count(diagonal_tiles)
    north_area = count(north_tiles)
    south_area = count(south_tiles)
    assert diagonal_area == Fraction(diagonal[-1]["target_area_before"])
    assert north_area == Fraction(north[-1]["removed_area_both_signs"])
    assert Fraction(previous["global_target_area_two_signs"]) - diagonal_area - north_area == south_area
    assert south_area == Fraction(5, 8192)

    southern = json_lines(pinned(PRIOR_RUN/"southern-strip-final.jsonl", SOUTH_RESULT))
    southern_summary = southern[-1]
    southern_source = "ch39-all-strength-southern-strip.py"
    pinned(ROOT/southern_source, SOUTH_SOURCE)
    assert southern_summary["schema"] == "ch39-all-strength-southern-strip-v1"
    assert southern_summary["input_sha256"] == previous["parent_sha256"]
    assert southern_summary["source_sha256"]["ch39-all-strength-diagonal-sixteen.py"] == (
        strip["DIAGONAL_SHA"])
    assert tuple(map(Fraction, southern_summary["strength"])) == (0, 1)
    assert (southern_summary["angle_denominator"], southern_summary["rectangle_denominator"],
            southern_summary["parameter_denominator"]) == (GRID, FINE, 10**12)
    assert not southern_summary["remaining"] and southern_summary["remaining_rectangles"] == 0
    assert Fraction(southern_summary["strip_area_removed"]) == south_area
    assert Fraction(southern_summary["mask_overlap_removed"]) == 0
    assert min(southern_summary["minimum_gap_e12"].values()) > 0
    targets = [row for row in southern if row["kind"] == "target"]
    assert len(targets) == len(south_tiles)
    assert {tuple(row["target"]) for row in targets} == south_tiles
    assert sum(len(row["excluded_rectangles"]) for row in targets) == 68
    for row in targets:
        assert not row["remaining"]
        tile = tuple(row["target"])
        rectangles = row["excluded_rectangles"]
        assert all(strip["intersection"](r, base[tile][0]) == tuple(r) for r in rectangles)
        assert all(not strip["overlap"](r, s) for r, s in combinations(rectangles, 2))
        assert unit_rows(rectangles) == unit_rows(base[tile])
    return south_area


def read_inputs(args):
    path = ROOT/"ch39-deep-leaves-native-gauge.py"
    assert sha256(path.read_bytes()).hexdigest() == NATIVE_SOURCE
    native = runpy.run_path(str(path))
    pinned = native["pinned"]
    strip_path = ROOT/"ch39-all-strength-crossing-strip.py"
    pinned(strip_path, native["STRIP_SOURCE_SHA"])
    strip = runpy.run_path(str(strip_path))
    seven = strip["load"]("ch39-seven-cells-reference-envelope.py", SEVEN_SOURCE)
    diagonal = strip["load"]("ch39-all-strength-diagonal-sixteen.py", strip["DIAGONAL_SHA"])
    refiner = strip["load"]("ch39-all-strength-refined-joint-cells.py", diagonal["REFINER_SHA"])
    upstream = strip["load"](refiner["SOURCE"], refiner["SOURCE_SHA"])
    rows = json_lines(pinned(args.native, NATIVE))
    data = {key: pinned(CACHE/name, digest) for key, (name, digest) in native["INPUTS"].items()}
    parent = json.loads(data["parent"].splitlines()[-1])
    early = json.loads(data["global_feedback"].splitlines()[-1])
    cover = json.loads(data["uncut"].splitlines()[-1])
    old_strip = json_lines(data["strip"])
    previous = json_lines(pinned(args.seven, SEVEN))[-1]
    summary = rows[-1]
    assert summary["input_sha256"] == {key: digest for key, (_, digest) in native["INPUTS"].items()}
    assert previous["parent_sha256"] == summary["input_sha256"]["parent"]
    assert previous["strip_sha256"] == summary["input_sha256"]["strip"]
    assert previous["remaining"] == [] and Fraction(previous["target_area_two_signs"]) == 0

    geometry = json.loads(data["leaves"])
    original = native["records"](geometry, [r for r in old_strip if r["kind"] == "target"], strip)
    native_tiles = {tuple(row["tile"]): row for row in rows if row["kind"] == "target"}
    assert set(native_tiles) == set(original)
    for tile, row in native_tiles.items():
        assert {(tuple(r["box"]), tuple(r["add_back_leaf"]) if r["add_back_leaf"] else None)
                for r in row["closed_rectangles"]} == set(original[tile])
        assert all(refiner["in_box"](box, row["original_parameter_hull_e12"])
                   for box in row["pending_e12"])
    source_leaves = defaultdict(lambda: defaultdict(list))
    seen = set()
    strip_rectangles = []
    for leaf in summary["closed_residue"]:
        rect, tile = tuple(leaf["box"]), tuple(leaf["tile"])
        code = tuple(leaf["add_back_leaf"]) if leaf["add_back_leaf"] else None
        assert (rect, code) in original[tile] and native_tiles[tile]["pending_e12"]
        if code is None:
            strip_rectangles.append(rect)
            continue
        assert code not in seen
        seen.add(code)
        wide = native["containing_tile"](rect, 4)
        source_leaves[wide][tile].append(rect)
    assert len(seen) == summary["remaining_add_back_leaves"] == 933
    crossing_rectangles = [tuple(rect) for row in old_strip if row["kind"] == "target"
                           for group in row["remaining"] for rect in group["rectangles"]]
    assert sorted(strip_rectangles) == sorted(crossing_rectangles)
    add_back_units = sum(strip["area"](rects) for child in source_leaves.values()
                         for rects in child.values())
    assert native["number_area"](add_back_units) == Fraction(summary["independent_add_back_area_upper"])
    assert Fraction(summary["independent_add_back_area_upper"]) == Fraction(6327, 33554432)

    outer = upstream["source"]("light-yukawa-global-cover")
    (slab, lookup, _), = upstream["audit_cover"](cover, outer["partition_units"])
    assert tuple(map(Fraction, slab["strength"])) == (0, 1)
    assert early["remaining_sha256"] == refiner["digest"](early["remaining"])
    assert geometry["original_remainder_sha256"] == early["remaining_sha256"]
    assert parent["parent_geometry_sha256"] == early["remaining_sha256"]
    assert parent["remaining_sha256"] == refiner["digest"](parent["remaining"])
    restored = set(map(tuple, geometry["replayed_gauge_tiles"]))
    early_by_tile = {tuple(r["target"]): r["reference_parameter_branches"] for r in early["remaining"]}
    late_by_tile = {tuple(r["target"]): r["reference_parameter_branches"] for r in parent["remaining"]}
    south_area = southern_area(parent, strip, old_strip, previous, pinned)
    assert south_area+native["number_area"](add_back_units) == Fraction(26807, 33554432)
    before = native["number_area"](add_back_units)
    return (strip, seven, diagonal, refiner, upstream, lookup, restored, early_by_tile, late_by_tile,
            source_leaves, native_tiles, parent["source_sha256"], before)


def positive(box):
    return all(lo <= hi for lo, hi in box)


def initial(target, lookup, restored, early, late, strip, refiner, interval):
    x, y, _ = target
    assert target in restored
    owner, uncut = lookup[x//8, y//8]
    assert strip["intersection"](strip["rectangle"](target), strip["rectangle"](owner)) == (
        strip["rectangle"](target))
    (uncut_branch,) = uncut
    assert tuple(uncut_branch["reference"]) == REFERENCE
    uncut_box = uncut_branch["parameters_e12"]
    provenance = {"uncut_target": owner, "uncut_box_e12": uncut_box}
    if target not in early:
        assert target not in late
        branches = [(ref, uncut_box) for ref in product(range(0, GRID, 64), repeat=2)]
        return [(ref+(64,), box) for ref, box in branches], provenance

    early_boxes = {tuple(ref): box for ref, box in early[target]}
    assert len(early_boxes) == 256
    assert set(early_boxes) == {(x, y, 64) for x, y in product(range(0, GRID, 64), repeat=2)}
    provenance["early_full_tile"] = target
    if target in late:
        provenance["late_full_tile"] = target
        narrowed = {}
        for ref, box, slab in late[target]:
            ref = tuple(ref)
            assert refiner["in_box"](box, early_boxes[ref])
            if tuple(map(Fraction, slab)) == interval:
                assert ref not in narrowed
                narrowed[ref] = box
        assert set(narrowed) == set(early_boxes)
        early_boxes = narrowed
    branches = []
    for ref, box in sorted(early_boxes.items()):
        overlap = [[max(a, c), min(b, d)] for (a, b), (c, d) in zip(box, uncut_box, strict=True)]
        if positive(overlap):
            branches.append((ref, overlap))
    return branches, provenance


def ref_groups(branches, span):
    groups = defaultdict(list)
    for tile, box in branches:
        x, y, width = tile
        assert width <= span
        groups[x//span, y//span].append((tile, box))
    return [groups[key] for key in sorted(groups)]


def contract(search, branches, box):
    matches = [(ref, search.upstream["intersect_ticks"](old, box)) for ref, old in branches]
    return [(ref, narrowed) for ref, narrowed in matches if positive(narrowed)]


def with_shared_spectra(search, seven, tile, branches, rects, minimum, reference_width):
    """Share one tube per reference parent when refining the closed target quadtree."""
    unresolved = defaultdict(list)

    def visit(region, rectangles, incoming, context, checks):
        pending = []
        for ref, box in incoming:
            new, proof = search.check(region, ref, box, context, True)
            checks.append((region, ref, box, new, proof))
            if new is None:
                mode = proof["method"]
                search.gaps[mode] = min(proof["gap_e12"], search.gaps.get(mode, proof["gap_e12"]))
            else:
                pending.append((ref, new))
        if not pending:
            return
        a, b, c, d = region
        # Original leaf sizes are dyadic and aligned. Do not split a leaf.
        retained = [rect for rect in rectangles if rect == region]
        if b-a <= minimum or retained:
            for rect in rectangles:
                unresolved[rect].extend(pending)
            return
        x, y = (a+b)//2, (c+d)//2
        subregions = [(u, v, z, w) for (u, v), (z, w) in
                      product(((a, x), (x, b)), ((c, y), (y, d)))]
        subsets = [[r for r in rectangles if u <= r[0] < r[1] <= v and z <= r[2] < r[3] <= w]
                   for u, v, z, w in subregions]
        assert sum(map(len, subsets)) == len(rectangles)
        for child, subset in zip(subregions, subsets, strict=True):
            if subset:
                visit(child, subset, pending, context, checks)

    target = seven["tile_rect"](tile)
    for group in ref_groups(branches, 16):
        if reference_width <= 2:
            group = search.refine(target, group, ENDPOINT, 1, 1, localized=True)
        if not group:
            continue
        refs = [ref for ref, _ in group]
        box = seven["box_hull"]([box for _, box in group])
        context = search.context(target, refs, box, ENDPOINT, local=True)
        checks = []
        visit(target, rects, group, context, checks)
        search.emit(dict(kind="target_subdivision", target=tile, reference_tiles=refs,
                         context_box_e12=box, checks=checks))
    return unresolved


def localized(search, target, branches, minimum, budget):
    if not branches:
        return []
    # A shared tube can cover many disjoint references. Subdivide the
    # grouping only when the number of occupied boxes fits the budget.
    span = max(16, max(tile[2] for tile, _ in branches))
    while len(ref_groups(branches, span)) > budget:
        span *= 2
    return [b for group in ref_groups(branches, span)
            for b in search.refine(target, group, ENDPOINT, minimum, 1, localized=True)]


def wide_parameters(search, seven, diagonal, tile, branches):
    if not branches:
        return []
    box = seven["box_hull"]([b for _, b in branches])
    trace = []
    live = diagonal["param_cover"](search.gauge, tile, REFERENCE, box, ENDPOINT, 2, trace)
    search.emit(dict(kind="wide_parameters", target=tile, input_e12=box, trace=trace,
                     remaining_e12=live))
    return contract(search, branches, seven["box_hull"](live)) if live else []


def run_search(search, seven, diagonal, args, groups, native_tiles, lookup, restored, early, late,
               refiner):
    stats = []
    for target, child_groups in sorted(groups.items()):
        incoming, provenance = initial(target, lookup, restored, early, late, search.strip, refiner,
                                       (Fraction(1, 2), Fraction(1)))
        search.emit(dict(kind="wide_input", target=target, provenance=provenance, branches=incoming))
        wide = seven["tile_rect"](target)
        incoming = wide_parameters(search, seven, diagonal, target, incoming)
        pending = search.refine(wide, incoming, ENDPOINT, 32, 2)
        pending = localized(search, wide, pending, 16, 12)
        counts = Counter()
        residual = []
        if not pending:
            counts["wide"] = sum(map(len, child_groups.values()))
        else:
            for tile, rects in sorted(child_groups.items()):
                box = seven["box_hull"](native_tiles[tile]["pending_e12"])
                contracted = contract(search, pending, box)
                child = seven["tile_rect"](tile)
                live = search.refine(child, contracted, ENDPOINT, 16, 2)
                live = localized(search, child, live, args.reference_width, 8)
                if not live:
                    counts["child"] += len(rects)
                    continue
                if len(ref_groups(live, 16)) <= 16:
                    unresolved = with_shared_spectra(search, seven, tile, live, rects,
                                                     args.target_width, args.reference_width)
                else:
                    unresolved = {r: live for r in rects}
                counts["shared_spectra"] += len(rects)-len(unresolved)
                residual.extend(dict(box=rect, reference_branches=branches)
                                for rect, branches in sorted(unresolved.items()))
        all_rects = [r for rects in child_groups.values() for r in rects]
        assert sum(counts.values())+len(residual) == len(all_rects)
        assert len({r["box"] for r in residual}) == len(residual)
        area = search.area(all_rects)
        remaining = search.area([r["box"] for r in residual])
        row = dict(kind="target", target=target, input_leaves=len(all_rects),
                   input_units=area, wide_reference_branches=len(pending),
                   counts=counts, removed_units=area-remaining, remaining_units=remaining,
                   remaining=residual)
        stats.append(row)
        search.emit(row)
        print(target, len(all_rects), counts, len(residual), file=sys.stderr, flush=True)
    return stats


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path,
                        default=PRIOR_RUN/"spin-native-leaves-dec1-leaves.out")
    parser.add_argument("--seven", type=Path,
                        default=CACHE/"ch39-seven-cells-reference-envelope-6b0e-local.jsonl")
    parser.add_argument("--reference-width", type=int, choices=(2, 4, 8, 16), default=2)
    parser.add_argument("--target-width", type=int, choices=(4, 8, 16, 32, 64), default=4,
                        help="smallest target subdivision in units of 1/32768 turn")
    args = parser.parse_args()
    (strip, seven, diagonal, refiner, upstream, lookup, restored, early, late, groups,
     native_tiles, pins, before) = read_inputs(args)
    from flint import ctx
    ctx.prec, ctx.threads = 160, 1
    with redirect_stdout(sys.stderr):
        gauge, used_pins = refiner["local_gauge"](upstream, pins)
    search = seven["Search"](gauge, upstream["source"]("free-torus-newton-cover"), upstream, strip)
    stats = run_search(search, seven, diagonal, args, groups, native_tiles, lookup, restored, early, late, refiner)
    remaining = sum(row["remaining_units"] for row in stats)
    removed = sum(row["removed_units"] for row in stats)
    assert Fraction(2*(remaining+removed), FINE**2) == Fraction(6327, 33554432)
    assert sum(row["input_leaves"] for row in stats) == 933
    assert sum(len(row["remaining"]) for row in stats)+sum(
        sum(row["counts"].values()) for row in stats) == 933
    assert all(not strip["overlap"](x, y) for x, y in combinations(
        [r["box"] for row in stats for r in row["remaining"]], 2))
    removed_area = Fraction(2*removed, FINE**2)
    search.emit(dict(kind="summary", feedback_strength=["1", "1"],
                     source_sha256=used_pins, native_sha256=NATIVE, seven_sha256=SEVEN,
                     north_sha256=NORTH_RESULT, diagonal_sha256=DIAGONAL_RESULT,
                     south_sha256=SOUTH_RESULT, south_source_sha256=SOUTH_SOURCE,
                     south_excluded_area="5/8192",
                     reference_width=args.reference_width, target_width=args.target_width,
                     wide_tiles=len(stats), wide_closed_excluded=sum(
                         row["wide_reference_branches"] == 0 for row in stats),
                     input_leaves=933, excluded_leaves=sum(sum(r["counts"].values()) for r in stats),
                     remaining_leaves=sum(len(r["remaining"]) for r in stats),
                     excluded_area=str(removed_area), remaining_add_back_area=str(Fraction(2*remaining, FINE**2)),
                     global_area_before=str(before), global_area_upper=str(before-removed_area),
                     global_closed_exclusion=all(not row["remaining"] for row in stats),
                     inverse_alpha_lower_e12=min(v for v in (search.floor, gauge.minimum_inverse)
                                                 if v is not None),
                     checks=search.counts, gaps_e12=search.gaps))


if __name__ == "__main__":
    main()
