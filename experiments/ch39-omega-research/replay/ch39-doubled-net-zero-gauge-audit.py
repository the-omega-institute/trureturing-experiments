"""Audit closed gauge branches and prove the doubled Wilson conclusion."""
from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import runpy

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

ROOT = Path(__file__).resolve().parent
GRID = 1024
FINE = 32768
REFERENCE = (0, 0, GRID)
SOURCE_PINS = {
    "light-feedback-joint-cover": "6c6e8f77580e9377140e115cbf2bfdf507ff0ad04d01580e227f18c07df8129a",
    "free-torus-magnetic-cover": "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "unit-gauge-root-index-range-zero": "2cb9c0ec272e47ebe0fee5b7b099b0596892a38285f35aa919eb34130035edbd",
    "all-strength-feedback-cover": "1df43f3fca678b9ffd8c759ab4f243682af682008c62b1f3089f251c3016f18a",
    "global-all-strength-joint-torus": "d4dc1a09c5a32522e231c45900cc629be3d89cb303c369140afeb352700da3eb",
    "all-strength-refined-joint-cells": "a3423d97cb5370c54429b642e59e28f76dbd9a319b74b3f3e49c18db97b2c1ab",
}
INPUT_PINS = {
    "cover": "b1c27ece9fad151e1bdfe71785e17838d16aa15542c6b7d114ca99fddd7a1bf9",
    "parent": "f61059d98ea252fae5b8d04ff542773676ffc2401a4e8ba281d4f98401e3e061",
    "refined": "f04acc22de5f6f92119bb6813fc51c5c50c880918d5765f41eb6b1f83117390b",
    "magnetic": "538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be",
    "six": "4f50d5bca214bbf34fc1b24855a227a95fee36e9d249d486dd3d3b8784717f78",
    "depth3": "e378ecff967ba74329ca95277b8393a012e8627a25a1c99444332f6d9a2c62b4",
    "collar": "a65b36c9eeee1a5070bdf9516ed32f87978f4e9d0f3655748f1c717fbf55a01f",
}
COARSE_SOURCE = [(240, 752, 32), (248, 248, 16)]


def pinned(path, expected):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == expected, path
    return raw


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def records(raw):
    return [json.loads(line) for line in raw.splitlines() if line.startswith(b"{")]


def children(tile):
    i, j, width = tile
    half = width // 2
    assert width == 2 * half and half > 0
    return [(i+a, j+b, half) for a, b in product((0, half), repeat=2)]


def partition(root, tiles):
    pending = set(tiles)
    assert len(pending) == len(tiles)

    def visit(tile):
        if tile in pending:
            pending.remove(tile)
        else:
            for child in children(tile):
                visit(child)

    visit(root)
    assert not pending


def intersection(left, right):
    box = [[max(a, c), min(b, d)] for (a, b), (c, d) in zip(left, right, strict=True)]
    return box, max(a-b for a, b in box)


def includes(outer, inner):
    return all(a <= c <= d <= b for (a, b), (c, d) in zip(outer, inner, strict=True))


def hull(refs):
    return [[min(box[k][0] for _, box in refs), max(box[k][1] for _, box in refs)]
            for k in range(2)]


def check_newton_chain(trace, starting):
    """9eaa Arb intersections are saved with outward endpoints at each pass."""
    for index, step in enumerate(trace):
        assert includes(step["input_e12"], starting)
        starting, gap = intersection(step["input_e12"], step["image_e12"])
        if "separation" in step:
            axis, bound = step["separation"]
            assert axis in (0, 1) and bound > 0
            assert 0 < starting[axis][0]-starting[axis][1]
            assert index == len(trace)-1
            return None
        assert gap <= 0
    return starting


def audit_broad(data):
    from flint import arb

    slab, = data["slabs"]
    assert slab["strength"] == ["0", "1"] and slab["grid"] == GRID
    assert slab["minimum_inverse_alpha_lower_e12"] > 3 * 10**12
    target, pairs = slab["target_partition"], slab["pair_partition"]
    strip = {tuple(row["target"]): row["strip_gaps_e12"] for row in target["strip_excluded"]}
    assert len(strip) == 848
    for gaps in strip.values():
        assert len(gaps) == 64 and all(axis in (0, 1) and gap > 0 for axis, gap in gaps)
    assert slab["parameter_partition"]["strip_parts_per_axis"] == 8
    excluded = list(map(tuple, target["newton_excluded"]))
    exhausted = list(map(tuple, target["reference_exhausted"]))
    remaining = list(map(tuple, target["remaining"]))
    assert all(tile[2] == 8 for tile in remaining)
    partition((0, 0, GRID), [(GRID//2, 0, GRID//2), (GRID//2, GRID//2, GRID//2),
                             *strip, *excluded, *exhausted, *remaining])

    initial = slab["parameters_initial_e12"]
    for (lo, hi), a, b in zip(initial, (-arb(9)/20, 12*arb(10).log()),
                               (-arb(2)/5, 13*arb(10).log()), strict=True):
        assert arb(lo)/10**12 < a and b < arb(hi)/10**12
    outputs = {}
    for row in slab["target_trace"]:
        tile = tuple(row["target"])
        i, j, w = tile
        ancestor = (i//(2*w)*2*w, j//(2*w)*2*w, 2*w)
        assert tile not in outputs
        start = outputs.get(ancestor, initial)
        assert start is not None
        outputs[tile] = check_newton_chain(row["trace"], start)
    assert {tile for tile, box in outputs.items() if box is None} == set(excluded)

    visited = {}
    for row in slab["reference_trace"]:
        tile, ref = tuple(row["target"]), tuple(row["reference"])
        assert (tile, ref) not in visited and ref[2] == 512
        visited[tile, ref] = check_newton_chain(row["trace"], outputs[tile])
    deleted = {(tuple(tile), tuple(ref)) for tile, ref in pairs["reference_excluded"]}
    assert deleted == {key for key, box in visited.items() if box is None}
    live = defaultdict(list)
    for row in pairs["remaining"]:
        tile, ref = tuple(row["target"]), tuple(row["reference"])
        box = row["parameters_e12"]
        assert includes(box, visited.get((tile, ref), outputs.get(tile, initial)))
        live[tile].append([list(ref), box])
    assert set(live) == set(remaining)
    for tile in remaining + exhausted:
        partition(REFERENCE, [tuple(ref) for ref, _ in live.get(tile, [])]
                  + [ref for target_tile, ref in deleted if target_tile == tile])
    assert len(live) == 431 and sum(map(len, live.values())) == 572
    return live, {"strips": len(strip), "target_newton": len(excluded), "reference": len(deleted)}


def contract(row, box):
    assert row["input_e12"] == box
    if "residual_e12" in row:
        gap = max(max(lo, -hi) for lo, hi in row["residual_e12"])
        assert gap > 0 and row["gap_e12"] == gap
        return None
    result, gap = intersection(box, row["image_e12"])
    if gap > 0:
        assert row["gap_e12"] == gap
        return None
    assert "gap_e12" not in row
    return result


def check_rectangle_paint(rects, tile, mask, joint):
    a, b, c, d = joint["square"](*tile)
    tile_width = joint["TILE"]
    u, v = a//tile_width*tile_width, c//tile_width*tile_width
    bits = ((1 << (d-c))-1) << (c-v)
    expected = [bits & ~mask[i-u] for i in range(a, b)]
    actual = [0] * (b-a)
    for x, X, y, Y in rects:
        assert a <= x < X <= b and c <= y < Y <= d
        part = ((1 << (Y-y))-1) << (y-v)
        for i in range(x-a, X-a):
            assert not actual[i] & part
            actual[i] |= part
    assert actual == expected


def audit_parent(parent, trace, broad, masks, joint):
    assert parent["strength"] == ["0", "1"]
    assert parent["target_width"] == 8 and parent["reference_width"] == 64
    assert parent["deep_target_width"] == 4 and parent["tube_budget"] == 16
    assert parent["local_width"] == 64 and parent["magnetic_excluded"] == 0
    assert parent["minimum_inverse_alpha_lower_e12"] > 0
    remaining = {tuple(row["target"]): row for row in parent["remaining"]}
    assert len(remaining) == 120
    assert digest(parent["remaining"]) == parent["remaining_sha256"]
    assert parent["remaining_sha256"] == "f571719a27a472d097c33d48d6688fedb6b7cad000fe932175236980cb4a15f4"
    proves = defaultdict(deque)
    stats = Counter()
    magnetic = []
    for row in trace:
        method = row.get("method")
        stats[method or "inherited"] += 1
        if method == "closed-Wilson":
            assert not row["excluded"] and row["one_sided_gap_e12"] == 0
            magnetic.append({k: v for k, v in row.items() if k != "method"})
        else:
            proves[tuple(row["target"]), tuple(row["reference"])].append(row)
    assert len(magnetic) == 120 and digest(magnetic) == parent["new_magnetic_rows_sha256"]

    def take(tile, ref, box, method):
        row = proves[tile, ref].popleft()
        assert row.get("method") == method
        return contract(row, box)

    def is_covered(tile, mask):
        a, b, c, d = joint["square"](*tile)
        width = joint["TILE"]
        bits = ((1 << (d-c))-1) << (c % width)
        return all(bits & ~row == 0 for row in mask[a % width:a % width + b-a])

    seen = set()
    for tile, refs in sorted(broad.items()):
        i, j, _ = tile
        mask = masks[i//8, j//8]
        if is_covered(tile, mask):
            continue
        local = 0

        def descend(ref, box, root=False):
            nonlocal local
            box = take(tile, ref, box, "direct" if root else None)
            if box is None:
                return []
            if root or (ref[2] == 64 and local < 16):
                box = take(tile, ref, box, "companion")
                local += ref[2] <= 64
                if box is None:
                    return []
            if ref[2] == 64:
                return [[list(ref), box]]
            return [entry for child in children(ref) for entry in descend(child, box)]

        refs = [item for ref, box in refs for item in descend(tuple(ref), box, root=True)]
        if not refs:
            continue
        for child in children(tile):
            if is_covered(child, mask):
                check_rectangle_paint([], child, mask, joint)
                continue
            whole = take(child, REFERENCE, hull(refs), "deep-companion")
            if whole is None:
                continue
            survivors = []
            for ref, box in refs:
                output = take(child, tuple(ref), box, "deep-inherited")
                if output is not None:
                    survivors.append([ref, output])
            if survivors:
                row = remaining[child]
                assert survivors == row["reference_parameter_branches"]
                check_rectangle_paint(row["target_closed_rectangles"], child, mask, joint)
                seen.add(child)
    assert seen == set(remaining) and all(not queue for queue in proves.values())
    return remaining, dict(stats)


def audit_refined(summary, trace, parent):
    assert summary["strength_parts"] == 2 and summary["strength"] == ["0", "1"]
    assert summary["input_sha256"] == INPUT_PINS["parent"]
    assert summary["parent_geometry_sha256"] == digest(list(parent.values()))
    assert summary["remaining_sha256"] == digest(summary["remaining"])
    assert summary["remaining_sha256"] == "8a9c916b45ea1fc392635638ca21e781aa0673b640d1684b295e41b3243e455f"
    assert summary["target_limit"] == 120
    survivors = {tuple(row["target"]): row for row in summary["remaining"]}
    removed = {tuple(tile): rects for tile, rects in summary["excluded_targets"]}
    assert not survivors.keys() & removed.keys() and survivors.keys() | removed.keys() == parent.keys()
    by_target = defaultdict(deque)
    for row in trace:
        assert row["minimum_inverse_alpha_lower_e12"] > 0
        by_target[tuple(row["target"])].append(row)
    tightened = 0
    for tile, old_row in parent.items():
        refs = old_row["reference_parameter_branches"]
        queue = by_target[tile]

        def take(box, strength, method):
            row = queue.popleft()
            assert tuple(row["reference"]) == REFERENCE
            assert row["strength"] == strength and row["method"] == method
            output = contract(row, box)
            assert output == row["output_e12"]
            return output

        narrowed = take(hull(refs), ["0", "1"], "parameter-hull")
        live = []
        if narrowed is not None:
            for strength in (["0", "1/2"], ["1/2", "1"]):
                slab = take(narrowed, strength, "parameter-hull-slab")
                if slab is None:
                    continue
                for ref, box in refs:
                    inter, gap = intersection(box, slab)
                    assert gap <= 0
                    tightened += inter != box
                    live.append([ref, inter, strength])
        assert not queue
        old_rects = old_row["target_closed_rectangles"]
        if live:
            assert survivors[tile]["reference_parameter_branches"] == live
            assert survivors[tile]["target_closed_rectangles"] == old_rects
        else:
            assert removed[tile] == old_rects
    assert len(survivors) == 68 and len(removed) == 52 and tightened == 1488
    return survivors


def doubled_atoms(tiles, old):
    outside = set()
    used = set()
    for i, j, width in tiles:
        for x, y in product(range(i, i+width), range(j, j+width)):
            if (x % 512, y % 512) in old:
                used.add((x, y))
            else:
                outside.add((x, y))
    return used, outside


def covered_by_coarse(x, y):
    return any(i <= x < i+w and j <= y < j+w for i, j, w in COARSE_SOURCE)


def broad_routes(broad, old, depth, parent, survivors, joint):
    """The proof needs the joint refinement only on the other 18 tiles."""
    routes = Counter()
    remaining = {}
    for tile in broad:
        i, j, width = tile
        for x, y in product(range(i, i+width), range(j, j+width)):
            if (x//2, y//2) in old:
                routes["first_zero"] += 1
            elif (x % 512, y % 512) in old:
                routes["doubled_zero"] += 1
            else:
                remaining.setdefault(tile, set()).add((x, y))
    assert len(remaining) == 18 and all(len(atoms) == 64 for atoms in remaining.values())
    assert routes == {"first_zero": 22336, "doubled_zero": 4096}
    needed = []
    for tile in sorted(remaining):
        a, b, c, d = joint["square"](*tile)
        assert all(b < x or X < a or d < y or Y < c for x, X, y, Y in depth)
        by_refinement = [child for child in children(tile) if child in parent]
        assert not set(by_refinement) & survivors.keys()
        needed.append({"target": tile, "gauge_continuation_exclusions": by_refinement})
    assert sum(len(row["gauge_continuation_exclusions"]) for row in needed) == 16
    return dict(routes), needed


def main():
    if not __debug__:
        raise SystemExit("Python assertions must be enabled")
    parser = ArgumentParser(description=__doc__)
    for name in INPUT_PINS:
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    raw = {name: pinned(getattr(args, name), pin) for name, pin in INPUT_PINS.items()}
    paths = {name: ROOT/f"ch39-{name}.py" for name in SOURCE_PINS}
    for name, pin in SOURCE_PINS.items():
        pinned(paths[name], pin)
    joint = runpy.run_path(str(paths["light-feedback-joint-cover"]))
    broad, statistics = audit_broad(records(raw["cover"])[-1])

    old_boxes, other = joint["old_and_magnetic"](args.magnetic)
    old = {(a//64, c//64) for a, b, c, d in old_boxes}
    assert len(old) == 14400
    assert digest(sorted(old)) == "fb91c03c0c4cfe195827c48ad10ebd570212972da556ab0413c482c2b09557e3"
    zero = runpy.run_path(str(paths["unit-gauge-root-index-range-zero"]))
    boxes = zero["covering"]()
    ordinary = {(x % 512, y % 512) for i, j, w in boxes
                for x, y in product(range(2*i, 2*(i+w)), range(2*j, 2*(j+w)))}
    assert ordinary | {(511-x, 511-y) for x, y in ordinary} == old
    schur_gap = Fraction(1, 256)-Fraction(1, 10**6)-Fraction(1036+80, 2**20)
    free_inverse = Fraction(50, 7)
    wilson_gap = 1/(free_inverse+free_inverse**2*(20+400/schur_gap))
    assert wilson_gap == Fraction(570189921, 4096585899235150)
    six = joint["six_rectangles"](args.six, other[3])
    collar, = records(raw["collar"])
    assert list(map(Fraction, collar["strength"])) == [0, 1]
    assert collar["input_sha256"]["cover.jsonl"] == INPUT_PINS["cover"]
    four = set()
    for row in collar["four_target_tiles"]:
        tile = tuple(row["target"])
        assert broad[tile] == [[list(REFERENCE), row["parameter_box_e12"]]]
        assert row["all_strengths_residual"]["residual_e12"][0][1] < 0
        box = joint["square"](*tile)
        four |= {box, joint["reflect"](box)}
    assert len(four) == 8
    depth = joint["refined_magnetic"](args.depth3)
    depth_rows = [row["box"] for row in records(raw["depth3"])[1:-1]]
    restored = Counter()
    for i, j, width, index, gap, method in depth_rows:
        if index == 2:
            assert gap > 0 and method == "projection"
            for x, y in product(range(i, i+width), range(j, j+width)):
                assert (x//8 % 512, y//8 % 512) in old, (i, j, width)
                assert covered_by_coarse(x//8, y//8)
            restored[width] += 1
    assert restored == {1: 573, 2: 415, 4: 390, 8: 42}
    occupied = old_boxes | other[0] | other[2] | six | four | depth
    targets = {(i//8, j//8) for i, j, _ in broad}
    masks = joint["masks_for_targets"](targets, occupied)
    *trace, parent = records(raw["parent"])
    parent, parent_stats = audit_parent(parent, trace, broad, masks, joint)
    *trace, child = records(raw["refined"])
    survivors = audit_refined(child, trace, parent)

    routes, needed = broad_routes(broad, old, depth, parent, survivors, joint)
    for tile in COARSE_SOURCE:
        assert not doubled_atoms([tile], old)[1]
    used, outside = doubled_atoms(survivors, old)
    assert len(used) == 1088 and not outside
    assert all(covered_by_coarse(x, y) for x, y in used)
    report = {"broad_exclusions": statistics, "parent_trace": parent_stats,
              "parent_remaining": len(parent), "refined_remaining": len(survivors),
              "refined_rectangles": child["representative_closed_rectangles"],
              "refined_reference_strength_branches": child["representative_reference_strength_branches"],
              "restored_depth3_leaves_by_width": dict(restored),
              "restored_full_target_area": str(Fraction(2*sum(w*w*n for w,n in restored.items()),8192**2)),
              "broad_routes": routes, "broad_tiles_requiring_joint_checks": needed,
              "coarse_source_tiles_1024": COARSE_SOURCE, "full_wilson_gap_lower": str(wilson_gap),
              "old_net_zero_target_atoms_1024": len(used), "exceptional_atoms_1024": len(outside)}
    print(json.dumps(report, sort_keys=True, ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
