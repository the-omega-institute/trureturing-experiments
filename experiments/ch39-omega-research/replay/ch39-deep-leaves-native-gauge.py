"""Certify add-backs to the thirteen-tower crossing cover on closed target boxes."""

from argparse import ArgumentParser
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parent
CACHE = Path(".cache")
INPUTS = {
    "parent": ("ch39-sshx30-1796064143087/all-t-joint-local-feedback-1201-two.out",
               "f04acc22de5f6f92119bb6813fc51c5c50c880918d5765f41eb6b1f83117390b"),
    "strip": ("ch39-crossing-strip-6b0e-cover.jsonl",
              "a5cceeb7cf3d8d0db4e6cb6e18739be9997e873056f83eae11cf2e95d5deb9e0"),
    "leaves": ("ch39-sshx30-1796064143087/real-overlap-magnetic-1201-arb.out",
               "9469d7c7a428ba11540ada132d733ee6a9c7f923eaf8aa0bf6287035316c32fe"),
    "uncut": ("ch39-all-strength-6b0e7055/cover.jsonl",
              "b1c27ece9fad151e1bdfe71785e17838d16aa15542c6b7d114ca99fddd7a1bf9"),
    "global_feedback": ("ch39-sshx30-1796064143087/dec1-public-all-strength.jsonl",
                        "f61059d98ea252fae5b8d04ff542773676ffc2401a4e8ba281d4f98401e3e061"),
}
STRIP_SOURCE_SHA = "d78d4f2e20c3616803c615b1c55e90e652eed7152a9ab826435b81b5d110bac1"
MASK_SOURCE_SHA = "d6e71a701bb45b7cfb0dd7174c92de9216a48c3a6a25911d7534e3aacd717a9b"
FINE, SCALE, GRID = 32768, 32, 1024
FULL = Fraction(0), Fraction(1)
REFERENCE = (0, 0, GRID)


def emit(**row):
    print(json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)


def pinned(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch for {path}")
    return raw


def number_area(units):
    return Fraction(2*units, FINE**2)


def area(box):
    a, b, c, d = box
    return (b-a)*(d-c)


def containing_tile(box, side):
    a, b, c, d = box
    step = side*SCALE
    x, y = a//step*step, c//step*step
    assert x <= a < b <= x+step and y <= c < d <= y+step
    return x//SCALE, y//SCALE, side


def hull(boxes):
    return [[min(box[k][0] for box in boxes), max(box[k][1] for box in boxes)]
            for k in range(2)]


def box_key(box):
    return tuple(map(tuple, box))


def intersect_parameters(a, b):
    return [[max(x, u), min(y, v)] for (x, y), (u, v) in zip(a, b, strict=True)]


def records(geometry, strip_rows, strip):
    leaves = geometry["remaining_binary64_leaves"]
    assert len(leaves) == 1387
    groups = defaultdict(list)
    for row in leaves:
        i, j, width = row["leaf"]
        assert width in (1, 2, 4, 8)
        box = (4*i, 4*(i+width), 4*j, 4*(j+width))
        pieces = [tuple(rect) for rect in row["rectangles"]]
        assert all(strip["intersection"](r, box) == r for r in pieces)
        assert sum(map(area, pieces)) == area(box)
        assert all(not strip["overlap"](a, b) for a, b in combinations(pieces, 2))
        groups[containing_tile(box, 2)].append((box, tuple(row["leaf"])))
    assert number_area(sum(area(r) for rows in groups.values() for r, _ in rows)) == Fraction(9097, 33554432)
    assert len([row for row in strip_rows if row["remaining"]]) == 7
    residue = [tuple(rect) for row in strip_rows for item in row["remaining"]
               for rect in item["rectangles"]]
    assert len(residue) == 197 and number_area(sum(map(area, residue))) == Fraction(2809, 33554432)
    for box in residue:
        groups[containing_tile(box, 2)].append((box, None))
    for tile, rows in groups.items():
        assert all(not strip["overlap"](a, b) for (a, _), (b, _) in combinations(rows, 2))
        assert all(0 < a < b < FINE//2 and FINE//2 < c < d < FINE for (a, b, c, d), _ in rows)
        assert all(strip["intersection"](box, strip["rectangle"](tile)) == box for box, _ in rows)
    return groups


def crossing_traces(rows, late, strip):
    # Each crossing call evaluates its entire tile. A child cover is complete
    # precisely when its input boxes equal the pending closed parent boxes.
    checks, certificates = [], {}
    for row in rows:
        if row["kind"] == "parameter":
            checks.append(row)
        if row["kind"] != "target":
            continue
        tile = tuple(row["target"])
        root, *children = checks
        checks = []
        parent_hull = hull([box for _, box, _ in late[tile]["reference_parameter_branches"]])
        assert tuple(root["tile"]) == tile and root["trace"][0]["input_e12"] == parent_hull
        if not root["pending"]:
            for child in strip["child_tiles"](tile):
                certificates[child] = [], tile
            continue
        candidates = defaultdict(list)
        for child in children:
            key = tuple(child["tile"])
            assert key in strip["child_tiles"](tile)
            candidates[key].append(child)
        for key, tests in candidates.items():
            assert sorted(box_key(test["trace"][0]["input_e12"]) for test in tests) == sorted(
                map(box_key, root["pending"]))
            certificates[key] = [box for test in tests for box in test["pending"]], key
        for child in strip["child_tiles"](tile):
            certificates.setdefault(child, (root["pending"], tile))
    assert not checks
    return certificates


def native_gauge(gauge, param_cover, tile, boxes, depth):
    proof = []
    live = [candidate for box in boxes for candidate in
            param_cover(gauge, tile, REFERENCE, box, FULL, depth, proof)]
    return live, proof


def magnetic_exclusions(upstream, mask, remaining, anchors):
    from flint import ctx

    candidates = {ident: box for rows in remaining.values() for box, ident in rows if ident is not None}
    used = set()
    with ctx.workprec(128), redirect_stdout(sys.stderr):
        implementation = upstream["source"]("newton-remainder-magnetic")
        kernel = implementation["Kernel"](implementation["prepare"]())
    for _ in range(anchors):
        eligible = set(candidates)-used
        if not eligible:
            break

        def neighbors(leaf):
            i, j, width = leaf
            # A common positive space is attempted on a fixed local cluster.
            return sorted(other for other in candidates
                          if max(abs(2*other[0]+other[2]-2*i-width)+other[2],
                                 abs(2*other[1]+other[2]-2*j-width)+other[2]) <= 3*width)

        anchor = min(eligible, key=lambda leaf: (-sum(other[2]**2 for other in neighbors(leaf)),
                                                 -leaf[2], leaf))
        i, j, width = anchor
        center = (Fraction(2*i+width, 16), Fraction(2*j+width, 16))
        certified = []
        with ctx.workprec(128):
            trial = mask["PositiveSpace"](implementation, kernel, center, Fraction(width, 16))
            if trial.high > 0:
                for leaf in neighbors(anchor):
                    box = candidates[leaf]
                    if margin := trial.certify(box):
                        certified.append(dict(leaf=leaf, rectangle=box, schur_margin_e12=margin))
        used.add(anchor)
        for proof in certified:
            del candidates[tuple(proof["leaf"])]
        emit(kind="magnetic", anchor=anchor, center_in_1024_units=[str(x) for x in center],
             positive_dimension=516, certified=certified)
    return candidates


def replay(args):
    raw = {key: pinned(getattr(args, key), digest) for key, (_, digest) in INPUTS.items()}
    pinned(ROOT/"ch39-all-strength-crossing-strip.py", STRIP_SOURCE_SHA)
    strip = runpy.run_path(str(ROOT/"ch39-all-strength-crossing-strip.py"))
    mask = strip["load"]("ch39-all-strength-precision-independent-mask.py", MASK_SOURCE_SHA)
    diagonal = strip["load"]("ch39-all-strength-diagonal-sixteen.py", strip["DIAGONAL_SHA"])
    refiner = strip["load"]("ch39-all-strength-refined-joint-cells.py", diagonal["REFINER_SHA"])
    upstream = strip["load"](refiner["SOURCE"], refiner["SOURCE_SHA"])
    whole = json.loads(raw["global_feedback"].splitlines()[-1])
    assert whole["remaining_sha256"] == refiner["GEOMETRY_SHA"] == refiner["digest"](whole["remaining"])
    parent = json.loads(raw["parent"].splitlines()[-1])
    assert parent["input_sha256"] == INPUTS["global_feedback"][1]
    assert parent["parent_geometry_sha256"] == whole["remaining_sha256"]
    assert parent["remaining_sha256"] == refiner["digest"](parent["remaining"])
    assert Fraction(parent["target_area_upper"]) == Fraction(62567, 33554432)
    late = {tuple(row["target"]): row for row in parent["remaining"]}
    strip_rows = list(map(json.loads, raw["strip"].splitlines()))
    summary = strip_rows[-1]
    assert summary["kind"] == "summary" and summary["input_sha256"] == INPUTS["parent"][1]
    assert Fraction(summary["global_target_area_upper"]) == Fraction(50361, 33554432)
    geometry = json.loads(raw["leaves"])
    assert geometry["remaining_binary64_area"] == "9097/33554432"
    assert refiner["digest"](geometry["remaining_binary64_leaves"]) == (
        "04b9af22bc44b1be6c81a264d4c8bab3801b0b86cc3552b11728f3b7b00becb4")
    target_rows = [r for r in strip_rows if r["kind"] == "target"]
    groups = records(geometry, target_rows, strip)

    # The first enclosure is from the all-gauge partition before any magnetic
    # clipping. This checks both target and reference coverage on the fixed input.
    outer = upstream["source"]("light-yukawa-global-cover")
    (slab, _, _), = upstream["audit_cover"](json.loads(raw["uncut"].splitlines()[-1]),
                                           outer["partition_units"])
    uncut = defaultdict(list)
    for branch in slab["pair_partition"]["remaining"]:
        uncut[tuple(branch["target"])].append(branch["parameters_e12"])
    whole_tiles = {tuple(row["target"]): row for row in whole["remaining"]}
    restored_tiles = {tuple(tile) for tile in geometry["replayed_gauge_tiles"]}
    inherited = crossing_traces(strip_rows, late, strip)
    with redirect_stdout(sys.stderr):
        gauge, _ = refiner["local_gauge"](upstream, parent["source_sha256"])
    remaining = {}
    removed = defaultdict(int)
    counts = defaultdict(int)
    for tile, rows in sorted(groups.items()):
        bounds = strip["rectangle"](tile)
        father = containing_tile(bounds, 4)
        grandparent = containing_tile(bounds, 8)
        assert uncut[grandparent]
        window = hull(uncut[grandparent])
        if any(leaf is not None for _, leaf in rows):
            assert father in restored_tiles
        provenance = []
        if father in late:
            # f610 and f04 evaluate the whole target tile when they emit a row.
            # The precision replay independently checked common rows with the mask removed.
            assert father in whole_tiles
            bounds4 = strip["rectangle"](father)
            early_boxes = [box for _, box in whole_tiles[father]["reference_parameter_branches"]]
            late_boxes = [box for _, box, _ in late[father]["reference_parameter_branches"]]
            assert all(any(refiner["in_box"](box, prior) for prior in early_boxes)
                       for box in late_boxes)
            assert strip["intersection"](bounds, bounds4) == bounds
            window = intersect_parameters(window, hull(late_boxes))
            provenance.append(["f04-full-tile", father])
        assert all(a <= b for a, b in window)
        boxes = [window]
        if tile in inherited:
            covered, source_tile = inherited[tile]
            intersections = [intersect_parameters(window, box) for box in covered]
            boxes = [piece for piece in intersections if all(a <= b for a, b in piece)]
            provenance.append(["strip-full-tile", source_tile])
        if boxes:
            # A convex hull preserves coverage and avoids multiplying previously
            # overlapping parameter slices. The new test runs on the closed child.
            live, new = native_gauge(gauge, diagonal["param_cover"], tile, [hull(boxes)], args.depth)
            method = "native-gauge"
        else:
            live, new = [], []
            method = "inherited-gauge"
        if live:
            remaining[tile] = rows
        else:
            for box, leaf in rows:
                key = method + ("-add-back" if leaf else "-strip")
                removed[key] += area(box)
                counts[key] += 1
        emit(kind="target", tile=tile, rectangle=bounds, uncut_parent=grandparent,
             inherited=provenance, original_parameter_hull_e12=hull(uncut[grandparent]),
             input_parameter_boxes_e12=boxes, native_tests=new, pending_e12=live,
             closed_rectangles=[dict(box=box, add_back_leaf=leaf) for box, leaf in rows],
             outcome="pending" if live else method)

    magnet_live = magnetic_exclusions(upstream, mask, remaining, args.anchors) if args.anchors else {
        leaf: box for rows in remaining.values() for box, leaf in rows if leaf is not None}
    closed_residue = []
    for tile, rows in sorted(remaining.items()):
        for box, leaf in rows:
            if leaf is not None and leaf not in magnet_live:
                removed["positive-space-add-back"] += area(box)
                counts["positive-space-add-back"] += 1
            else:
                closed_residue.append(dict(tile=tile, box=box, add_back_leaf=leaf))
    extra = sum(area(row["box"]) for row in closed_residue if row["add_back_leaf"] is not None)
    strip_units = sum(area(row["box"]) for row in closed_residue if row["add_back_leaf"] is None)
    assert number_area(extra+sum(v for k, v in removed.items() if k.endswith("-add-back"))) == Fraction(9097, 33554432)
    assert number_area(strip_units+sum(v for k, v in removed.items() if k.endswith("-strip"))) == Fraction(2809, 33554432)
    strip_removed = Fraction(2809, 33554432)-number_area(strip_units)
    total = Fraction(50361, 33554432)+number_area(extra)-strip_removed
    emit(kind="summary", input_sha256={key: digest for key, (_, digest) in INPUTS.items()},
         depth=args.depth, anchors=args.anchors, child_tiles=len(groups), counts=counts,
         excluded_areas={key: str(number_area(v)) for key, v in sorted(removed.items())},
         independent_add_back_area_upper=str(number_area(extra)),
         strip_residue_area_upper=str(number_area(strip_units)),
         independent_global_target_area_upper=str(total), closed_residue=closed_residue,
         remaining_add_back_leaves=len(magnet_live),
         remaining_strip_rectangles=sum(row["add_back_leaf"] is None for row in closed_residue))


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    for key, (name, _) in INPUTS.items():
        parser.add_argument("--"+key.replace("_", "-"), type=Path, default=CACHE/name)
    parser.add_argument("--depth", type=int, choices=range(5), default=2)
    parser.add_argument("--anchors", type=int, choices=range(33), default=8)
    replay(parser.parse_args())


if __name__ == "__main__":
    main()
