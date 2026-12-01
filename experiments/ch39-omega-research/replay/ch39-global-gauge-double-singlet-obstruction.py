"""Replay the closed thirteen-tower double-singlet exclusion with exact geometry."""

from argparse import ArgumentParser, Namespace
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
FINE = 32768
ATLAS = 196608
ROOT_REFERENCE = [0, 0, 1024]
PINS = {
    "cover": "b1c27ece9fad151e1bdfe71785e17838d16aa15542c6b7d114ca99fddd7a1bf9",
    "parent": "f61059d98ea252fae5b8d04ff542773676ffc2401a4e8ba281d4f98401e3e061",
    "refined": "f04acc22de5f6f92119bb6813fc51c5c50c880918d5765f41eb6b1f83117390b",
    "atlas": "7a953b807276314cc44ceb29de343f5a5c6c0227e3fca120ae3fc5287cc63a10",
    "depth3": "e378ecff967ba74329ca95277b8393a012e8627a25a1c99444332f6d9a2c62b4",
    "magnetic": "538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be",
    "six": "4f50d5bca214bbf34fc1b24855a227a95fee36e9d249d486dd3d3b8784717f78",
    "collar": "a65b36c9eeee1a5070bdf9516ed32f87978f4e9d0f3655748f1c717fbf55a01f",
}
SOURCES = {
    "global-all-strength-joint-torus": "d4dc1a09c5a32522e231c45900cc629be3d89cb303c369140afeb352700da3eb",
    "all-strength-refined-joint-cells": "a3423d97cb5370c54429b642e59e28f76dbd9a319b74b3f3e49c18db97b2c1ab",
    "simultaneous-double-index-torus": "42a04acb5be558591a8eecf2f9c039c9290a8c9fd3290248fda834827a761be1",
    "unit-gauge-root-index-range-zero": "2cb9c0ec272e47ebe0fee5b7b099b0596892a38285f35aa919eb34130035edbd",
    "joint-gauge-chiral-index-area": "adc0a5af41837c3324734395e1f8616031bc50073bcdfc1cfa8a06bea339a237",
}


def read(path, expected):
    raw = path.read_bytes()
    actual = sha256(raw).hexdigest()
    if actual != expected:
        raise ValueError(f"{path}: expected {expected}, found {actual}")
    return raw


def records(raw):
    return [json.loads(line) for line in raw.splitlines() if line.startswith(b"{")]


def area(box):
    a, b, c, d = box
    return (b-a)*(d-c)


def reflect(box, denominator):
    a, b, c, d = box
    return denominator-b, denominator-a, denominator-d, denominator-c


def intersections(box, candidates):
    a, b, c, d = box
    for (e, f, g, h), label in candidates:
        clip = max(a, e), min(b, f), max(c, g), min(d, h)
        if clip[0] < clip[1] and clip[2] < clip[3]:
            yield clip, label


def cover_inside(box, candidates):
    """Assign every open arrangement rectangle to a containing closed witness."""
    assert area(box) > 0
    clips = list(intersections(box, candidates))
    xs = sorted({*box[:2], *(x for clip, _ in clips for x in clip[:2])})
    ys = sorted({*box[2:], *(y for clip, _ in clips for y in clip[2:])})
    counts = Counter()
    for a, b in pairwise(xs):
        for c, d in pairwise(ys):
            owners = [key for (e, f, g, h), key in clips if e <= a < b <= f and g <= c < d <= h]
            if not owners:
                return None
            counts[min(owners)] += 1
    return counts


def twice(box):
    """Closed image pieces of the doubling map, including every cut endpoint."""
    axes = []
    for lo, hi in (box[:2], box[2:]):
        lo, hi = 2*lo, 2*hi
        wrapped = []
        for q in range(lo//FINE, (hi-1)//FINE+1):
            offset = q*FINE
            wrapped.append((max(0, lo-offset), min(FINE, hi-offset)))
        assert sum(b-a for a, b in wrapped) == hi-lo
        axes.append(wrapped)
    return [x+y for x, y in product(*axes)]


def exclusion_gap(row):
    if "residual_e12" in row:
        gap = max(max(lo, -hi) for lo, hi in row["residual_e12"])
    else:
        gap = max(max(a, c)-min(b, d)
                  for (a, b), (c, d) in zip(row["input_e12"], row["image_e12"], strict=True))
    assert gap == row["gap_e12"] > 0
    return gap


def intersect_image(row, box):
    assert row["input_e12"] == box
    if "gap_e12" in row:
        exclusion_gap(row)
        return None
    result = [[max(a, c), min(b, d)]
              for (a, b), (c, d) in zip(box, row["image_e12"], strict=True)]
    assert all(a <= b for a, b in result)
    return result


def quadrants(tile):
    i, j, width = tile
    half = width//2
    assert 2*half == width
    return [(i+u, j+v, half) for u, v in product((0, half), repeat=2)]


def replay_reference(trace, branch_list):
    """Check closed reference partition and propagate each recorded parameter image."""
    cursor = 0
    remaining = []

    def apply(reference, box, method):
        nonlocal cursor
        row = trace[cursor]
        cursor += 1
        assert row["reference"] == list(reference) and row.get("method") == method
        return intersect_image(row, box)

    def visit(reference, box, initial):
        box = apply(reference, box, "direct" if initial else None)
        if box is None:
            return
        if (cursor < len(trace) and trace[cursor]["reference"] == list(reference)
                and trace[cursor].get("method") == "companion"):
            box = apply(reference, box, "companion")
            if box is None:
                return
        if reference[2] == 64:
            remaining.append([list(reference), box])
        else:
            assert reference[2] > 64
            for child in quadrants(reference):
                visit(child, box, False)

    for reference, box in branch_list:
        visit(reference, box, True)
    assert cursor == len(trace)
    return remaining


def parent_geometry(upstream, args, parent_rows, remaining, depth3):
    """Rebuild the parent's masked partition down to closed 4/1024 squares."""
    joint = upstream["source"]("light-feedback-joint-cover")
    slab, branches, masks, _ = upstream["load_inputs"](
        Namespace(cover=args.cover, magnetic=args.magnetic, six=args.six,
                  refined=args.depth3, collar=args.collar, strength=[0, 1]), joint)
    assert sorted(branches) == sorted(map(tuple, slab["target_partition"]["remaining"]))
    squares = joint["square"]
    removed_masks = joint["masks_for_targets"](masks, depth3)
    affected = sum(sum((masked & restored).bit_count()
                       for masked, restored in zip(masks[key], removed_masks[key], strict=True))
                   for key in masks)
    assert affected == sum(map(area, depth3)) == 178576
    partition = upstream["Partition"].closed_remainder
    mask_data = Namespace(masks=masks, joint=joint)
    live, small_masked, coarse_masked, coarse_gauge = {}, [], [], []
    traces, deep_traces = defaultdict(list), defaultdict(list)
    for row in parent_rows:
        method = row.get("method")
        if method in (None, "direct", "companion"):
            assert "strip_gap_e12" not in row
            traces[tuple(row["target"])].append(row)
        elif method in ("deep-companion", "deep-inherited"):
            deep_traces[tuple(row["target"])].append(row)
        else:
            assert method == "closed-Wilson"
    for i, j, side in sorted(branches):
        tile = (i, j, side)
        if not partition(mask_data, tile):
            coarse_masked.append(tile)
            continue
        assert side == 8 and tile in traces
        references = replay_reference(traces.pop(tile), branches[tile])
        if not references:
            coarse_gauge.append(tile)
            continue
        hull = [[min(box[k][0] for _, box in references), max(box[k][1] for _, box in references)]
                for k in range(2)]
        children = quadrants(tile)
        assert sum(area(squares(*child)) for child in children) == area(squares(*tile))
        for child in children:
            pieces = partition(mask_data, child)
            if pieces:
                whole, *individual = deep_traces.pop(child)
                assert whole["method"] == "deep-companion" and whole["reference"] == ROOT_REFERENCE
                if intersect_image(whole, hull) is None:
                    assert not individual
                else:
                    reduced = []
                    for (reference, box), row in zip(references, individual, strict=True):
                        assert row["method"] == "deep-inherited" and row["reference"] == reference
                        result = intersect_image(row, box)
                        if result is not None:
                            reduced.append([reference, result])
                    assert reduced == remaining[child]["reference_parameter_branches"]
                live[child] = pieces
            else:
                small_masked.append(child)
    assert not traces and not deep_traces
    deep = {}
    wilson = [row for row in parent_rows if row.get("method") == "closed-Wilson"]
    assert len(wilson) == 120 and all(row["excluded"] is False for row in wilson)
    for row in parent_rows:
        if row.get("method") == "deep-companion" and "gap_e12" in row:
            assert row["reference"] == ROOT_REFERENCE
            assert tuple(row["target"]) not in deep
            deep[tuple(row["target"])] = exclusion_gap(row)
    assert set(deep).isdisjoint(remaining) and set(live) == set(deep) | set(remaining), (
        len(coarse_masked), len(small_masked), len(live), sorted(set(live) - set(deep) - set(remaining)),
        sorted((set(deep) | set(remaining)) - set(live)), sorted(set(deep) & set(remaining)))
    for tile, row in remaining.items():
        assert live[tile] == row["target_closed_rectangles"]
    counts = (len(coarse_masked), len(coarse_gauge), len(small_masked), len(deep), len(remaining))
    assert counts == (353, 31, 4, 64, 120), counts
    return {
        "pure_gauge_coarse_tiles": len(branches),
        "coarse_tiles_masked": coarse_masked,
        "coarse_tiles_gauge_excluded": coarse_gauge,
        "fine_tiles_masked": small_masked,
        "parent_gauge_excluded": [[tile, deep[tile]] for tile in sorted(deep)],
        "fresh_parent_magnetic_exclusions": 0,
    }, sorted(squares(*tile) for tile in branches)


def refinement_geometry(refiner, rows, result, parent):
    by_tile = defaultdict(dict)
    for row in rows:
        tile = tuple(row["target"])
        assert row["reference"] == ROOT_REFERENCE
        interval = tuple(row["strength"])
        assert interval not in by_tile[tile]
        by_tile[tile][interval] = row
    remain = {tuple(row["target"]): row for row in result["remaining"]}
    assert set(by_tile) == set(parent)
    excluded = {}
    full_count = 0
    for tile, checks in by_tile.items():
        refs = parent[tile]["reference_parameter_branches"]
        whole = checks[("0", "1")]
        assert whole["input_e12"] == refiner["parameter_hull"](refs)
        assert intersect_image(whole, whole["input_e12"]) == whole["output_e12"]
        if whole["output_e12"] is None:
            assert len(checks) == 1
            excluded[tile] = [exclusion_gap(whole)]
            full_count += 1
            continue
        assert set(checks) == {("0", "1"), ("0", "1/2"), ("1/2", "1")}
        pending, gaps = [], []
        for interval in (("0", "1/2"), ("1/2", "1")):
            check = checks[interval]
            assert check["input_e12"] == whole["output_e12"]
            box = check["output_e12"]
            assert intersect_image(check, whole["output_e12"]) == box
            if box is None:
                gaps.append(exclusion_gap(check))
                continue
            assert refiner["in_box"](box, whole["output_e12"])
            for ref, inherited in refs:
                common = [[max(a, c), min(b, d)]
                          for (a, b), (c, d) in zip(box, inherited, strict=True)]
                if all(a <= b for a, b in common):
                    pending.append([ref, common, list(interval)])
        if pending:
            assert remain[tile]["target_closed_rectangles"] == parent[tile]["target_closed_rectangles"]
            assert remain[tile]["reference_parameter_branches"] == pending
        else:
            assert len(gaps) == 2
            excluded[tile] = gaps
    assert (full_count, len(excluded)-full_count, len(remain)) == (48, 4, 68)
    assert set(excluded).isdisjoint(remain) and set(excluded) | set(remain) == set(parent)
    assert {tuple(tile) for tile, _ in result["excluded_targets"]} == set(excluded)
    return remain, [[tile, excluded[tile]] for tile in sorted(excluded)]


def atlas_geometry(atlas, double_source, remainder):
    strips = atlas[2]["partition"]
    assert atlas[2]["coordinate_denominator"] == ATLAS
    assert double_source["import_module"]("ch39-magnetic-area-union").digest(strips) == atlas[3]["partition_sha256"]
    assert len(strips) == 1036
    masks = []
    x = 0
    for a, b, row in strips:
        assert a == x < b
        x = b
        y = 0
        for c, d, mask in row:
            assert c == y < d and 0 <= mask < 16
            y = d
            masks.append(((a, b, c, d), mask))
        assert y == ATLAS
    assert x == ATLAS and len(masks) == atlas[3]["rectangle_count"]
    scale = ATLAS//FINE
    totals = []
    counts_by_rectangle = []
    for boxes in (remainder, [reflect(box, FINE) for box in remainder]):
        counts = Counter()
        for box in boxes:
            local = Counter()
            for piece, mask in intersections(tuple(v*scale for v in box), masks):
                local[mask] += area(piece)
            assert sum(local.values()) == scale**2*area(box)
            assert all(mask & 2 for mask in local)
            counts.update(local)
            counts_by_rectangle.append(local)
        assert counts == {2: 29233152, 10: 6805440}
        totals.append(counts)
    return {"atlas_rectangles": len(masks), "positive_area_ticks_by_mask": totals,
            "per_rectangle_area_ticks_by_mask": counts_by_rectangle}


def receiver_geometry(proof, full_tiles, remainder, depth3, pure_gauge):
    old = proof["covering"]()
    bounds = [(i, j, w) for i, j, w in old] + [(-6, -6, 12)]
    # Preserve a pre-reflection box identifier for the source of each proof.
    receivers = []
    for i, j, w in bounds:
        original = tuple(v*(FINE//256) for v in (i, i+w, j, j+w))
        for orientation, box in enumerate((original, reflect(original, FINE))):
            for dx, dy in product((-FINE, 0, FINE), repeat=2):
                a, b, c, d = box
                shifted = max(0, a+dx), min(FINE, b+dx), max(0, c+dy), min(FINE, d+dy)
                if shifted[0] < shifted[1] and shifted[2] < shifted[3]:
                    receivers.append((shifted, (i, j, w, orientation)))
    checked = {}
    used = set()
    for label, boxes in (("refined_tiles", full_tiles), ("remainder", remainder), ("restored_depth3", depth3)):
        rows = []
        for box in boxes:
            images = twice(box)
            covered = []
            for image in images:
                witnesses = cover_inside(image, receivers)
                assert witnesses, (label, box, image)
                used.update(key[:3] for key in witnesses)
                covered.append([image, sorted(witnesses.items())])
            rows.append([box, covered])
        checked[label] = rows
    missing = [box for box in pure_gauge
               if any(cover_inside(image, receivers) is None for image in twice(box))]
    assert len(missing) == 233
    assert len(used) == 28 and all(width == 2 for _, _, width in used)
    # All restored leaves outside the 68 full squares are counted separately.
    tile_cover = [(box, i) for i, box in enumerate(full_tiles)]
    outside = [box for box in depth3 if cover_inside(box, tile_cover) is None]
    assert len(outside) == 199
    assert all(not list(intersections(box, tile_cover)) for box in outside)
    assert sum(map(area, outside)) == 65536
    return checked, sorted(used), missing


def recheck_receivers(proof, used):
    """Recompute selected published Loewner certificates using Arb and exact integers."""
    model = proof["area"]
    data = model["certificate_data"]()
    margins = []
    for box in used:
        sides = [model["positive_directions"](*model["lower_matrix"](data, *box, sign), rank=518)
                 for sign in (-1, 1)]
        assert min(sides) > 0
        margins.append((box, list(map(str, sides))))
    return margins


def main():
    parser = ArgumentParser(description=__doc__)
    for name in PINS:
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--recheck-receivers", action="store_true",
                        help="rerun the selected Arb phase and exact integer inertia checks")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run without -O to retain all certificate checks")

    raw = {name: read(getattr(args, name), pin) for name, pin in PINS.items()}
    for name, pin in SOURCES.items():
        read(ROOT / f"ch39-{name}.py", pin)
    upstream, refiner, double_source, proof = [
        run_path(str(ROOT / f"ch39-{name}.py")) for name in SOURCES if name != "joint-gauge-chiral-index-area"]
    parent_report, parent_sorted = refiner["read_cover"](args.parent)
    assert parent_report["magnetic_excluded"] == 0
    parent = {tuple(row["target"]): row for row in parent_sorted}
    *parent_rows, report = records(raw["parent"])
    assert report == parent_report
    *refined_rows, refined = records(raw["refined"])
    assert refined["strength"] == ["0", "1"] and refined["strength_parts"] == 2
    assert refiner["digest"](refined["remaining"]) == refined["remaining_sha256"]
    remain, refinement = refinement_geometry(refiner, refined_rows, refined, parent)
    joint = upstream["source"]("light-feedback-joint-cover")
    depth3 = sorted(box for box in joint["refined_magnetic"](args.depth3) if box[1] <= FINE//2)
    assert len(depth3) == 1420
    tree, pure_gauge = parent_geometry(upstream, args, parent_rows, parent, depth3)
    tiles = [joint["square"](*tile) for tile in sorted(remain)]
    remainder = [tuple(box) for tile in sorted(remain) for box in remain[tile]["target_closed_rectangles"]]
    assert len(remainder) == 195 and sum(map(area, remainder)) == 1001072
    atlas = atlas_geometry(records(raw["atlas"]), double_source, remainder)
    receivers, used, pure_gauge_missing = receiver_geometry(proof, tiles, remainder, depth3, pure_gauge)
    results = {
        "schema": "ch39-global-gauge-double-singlet-obstruction-v1",
        "input_sha256": PINS, "source_sha256": SOURCES,
        "representative_parent_partition": tree,
        "representative_refinement_exclusions": refinement,
        "atlas": atlas, "coordinate_denominator": FINE,
        "net_zero_image_coverage": receivers,
        "receiver_closed_boxes_in_256_units": used,
        "pure_gauge_tiles_not_covered_by_these_image_certificates": pure_gauge_missing,
        "receiver_integer_congruence_recheck": recheck_receivers(proof, used) if args.recheck_receivers else None,
        "restored_leaf_fine_area_ticks": sum(map(area, depth3)),
        "no_binary64_dot_product_bound_needed": True,
        "predicate": "gauge_root(x,y,w,L,t) and F(x)=3 imply F(2*x)=0",
    }
    print(json.dumps(results, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
