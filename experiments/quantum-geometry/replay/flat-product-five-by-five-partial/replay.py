"""Replay exact closed-box geometry from the registered source bytes."""
import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import file_digest, sha256
from math import prod
from pathlib import Path
import gzip
import json
import sys

from verify import refine

HERE = Path(__file__).resolve().parent

GRID = 838860800000
ROOT = (0, GRID // 4, 0, GRID // 2, 0, GRID)
COARSE_STEP = 409600000
ROW0 = (36454400000, 36864000000, 117555200000, 117964800000, 137625600000, 138035200000)
AXES = (0, 2, 4)
CLOSED = {"projected", "energy", "floor", "prior"}
KNOWN = CLOSED | {"guard", "probe", "depth"}
ETA = "3/1000"


def encoded(value):
    return (json.dumps(value, separators=(",", ":"), sort_keys=True) + "\n").encode()


def pinned_file(path, pin):
    path = Path(path)
    assert path.stat().st_size == pin["bytes"], path
    with path.open("rb") as stream:
        assert file_digest(stream, "sha256").hexdigest() == pin["sha256"], path
    return path


def load(path):
    return json.loads(path.read_bytes())


def lines(path):
    with gzip.open(path, "rt") as stream:
        yield from map(json.loads, stream)


def box(value):
    assert len(value) == 6 and all(type(endpoint) is int for endpoint in value)
    assert all(ROOT[i] <= value[i] < value[i + 1] <= ROOT[i + 1] for i in AXES)
    return tuple(value)


def residual(path, eta=ETA):
    value = load(path)
    assert value["grid"] == GRID and value["eta"] == eta
    boxes = tuple(map(box, value["cells"]))
    assert boxes == tuple(sorted(set(boxes)))
    return boxes


def volume(bounds):
    return prod(bounds[i + 1] - bounds[i] for i in AXES)


def split(bounds, axis):
    lo, hi = bounds[axis:axis + 2]
    assert (lo + hi) % 2 == 0 and hi - lo >= 2
    mid = (lo + hi) // 2
    return (bounds[:axis] + (lo, mid) + bounds[axis + 2:],
            bounds[:axis] + (mid, hi) + bounds[axis + 2:])


def weighted_children(bounds):
    axis = max(AXES, key=lambda i: ((bounds[i + 1] - bounds[i]) * (3 if i == 0 else 2), i))
    return split(bounds, axis)


def uniform_cube(bounds, width):
    return all(bounds[i + 1] - bounds[i] == width and bounds[i] % width == 0 for i in AXES)


def containing_child(bounds, children):
    for child in children:
        if all(child[i] <= bounds[i] < bounds[i + 1] <= child[i + 1] for i in AXES):
            return child
    raise AssertionError(("box crosses midpoint", bounds, children))


def partition_rows(parent, rows, limit):
    """A prefix-free, complete binary partition under cyclic r,s,t splitting."""
    addresses = [row[0] for row in rows]
    assert addresses and addresses == sorted(set(addresses))
    assert all(len(address) <= limit and set(address) <= {"0", "1"} for address in addresses)
    assert all(not b.startswith(a) for a, b in zip(addresses, addresses[1:]))
    assert sum(1 << (limit - len(address)) for address in addresses) == 1 << limit
    for address, label, proof in rows:
        child = parent
        for axis, bit in zip(((4, 0, 2) * limit), address):
            child = split(child, axis)[int(bit)]
        yield child, label, proof


def ancestor_terminal(bounds, terminals):
    current = ROOT
    while current not in terminals and current != bounds:
        current = containing_child(bounds, weighted_children(current))
    assert current in terminals
    return current


def isect_volume(a, b):
    return prod(max(0, min(a[i + 1], b[i + 1]) - max(a[i], b[i])) for i in AXES)


def stats(boxes):
    total = sum(map(volume, boxes))
    return {"boxes": len(boxes), "integer_volume": total,
            "coordinate_volume": str(Fraction(total, GRID ** 3)),
            "root_fraction": str(Fraction(total, volume(ROOT)))}


def replay(pins, certificate, expected_reports, workers, emit=False):
    p = {name: pinned_file(pin["path"], pin) for name, pin in pins.items()
         if name != "r116_geometry" or Path(pin["path"]).is_file()}

    # Recover the original root tree from individual R113 verified leaves.
    root_rows = {}
    for endpoints, reason, *_ in lines(p["r113_root_rows"]):
        bounds = box(endpoints)
        assert bounds not in root_rows and type(reason) is int and -1 <= reason <= 261
        root_rows[bounds] = reason
    visited = set()
    todo = [(ROOT, 0)]
    while todo:
        bounds, depth = todo.pop()
        if bounds in root_rows:
            assert bounds not in visited
            visited.add(bounds)
            if root_rows[bounds] == -1:
                assert depth == 30 and uniform_cube(bounds, COARSE_STEP)
        else:
            assert depth < 30
            todo.extend((child, depth + 1) for child in weighted_children(bounds))
    assert visited == set(root_rows)
    coarse = {}
    for endpoints, label, proof in lines(p["r113_coarse"]):
        bounds = box(endpoints)
        assert bounds not in coarse and label in KNOWN
        coarse[bounds] = (label, proof)
    assert set(coarse) == {b for b, reason in root_rows.items() if reason == -1}
    assert tuple(sorted(coarse)) == residual(p["r113_root_residual"])
    root_closed = {b for b, reason in root_rows.items() if reason != -1}
    coarse_closed = {b for b, (label, _) in coarse.items() if label in CLOSED}
    coarse_open = set(coarse) - coarse_closed

    # Splice verified historical fine cubes only in still-open coarse parents.
    history = set(residual(p["r110_historical_residual"], "13/4000"))
    late = {}
    for endpoints, label, _ in lines(p["r113_late"]):
        bounds = box(endpoints)
        assert bounds not in late and label in KNOWN and uniform_cube(bounds, COARSE_STEP // 32)
        late[bounds] = label
    assert set(late) == history
    fine_cuts = set()
    split_nodes = set()
    for fine, label in late.items():
        parent = ancestor_terminal(fine, root_rows)
        if parent not in coarse_open or label not in CLOSED:
            continue
        fine_cuts.add(fine)
        while parent != fine:
            split_nodes.add(parent)
            parent = containing_child(fine, weighted_children(parent))
    todo = list(coarse_open)
    r113_open = set()
    seen_cuts = set()
    while todo:
        bounds = todo.pop()
        if bounds in split_nodes:
            todo.extend(weighted_children(bounds))
        elif bounds in fine_cuts:
            seen_cuts.add(bounds)
        else:
            r113_open.add(bounds)
    assert seen_cuts == fine_cuts
    r113_closed = root_closed | coarse_closed | fine_cuts
    assert len(r113_closed) == len(root_closed) + len(coarse_closed) + len(fine_cuts)
    assert sum(map(volume, r113_closed)) + sum(map(volume, r113_open)) == volume(ROOT)
    assert tuple(sorted(r113_open)) == residual(p["r113_residual"])

    r114_source = load(p["r114_cert"])
    assert r114_source["eta"] == ETA and r114_source["grid"] == GRID
    depth_targets = {b for b, (label, _) in coarse.items() if label == "depth"}
    assert depth_targets <= r113_open
    assert tuple(map(lambda row: box(row[0]), r114_source["records"])) == tuple(sorted(depth_targets))
    r114_closed = set()
    for parent, rows in r114_source["records"]:
        for child, label, _ in partition_rows(box(parent), rows, 3):
            assert label in {"projected", "energy", "floor"} and child not in r114_closed
            r114_closed.add(child)
    r114_open = r113_open - depth_targets
    assert tuple(sorted(r114_open)) == residual(p["r114_residual"])

    r115_targets = {b: proof for b, (label, proof) in coarse.items() if b in r114_open and label == "probe"}
    r115_closed = set()
    r115_provenance = {}
    for (parent, original_probe, rows), expected in zip(lines(p["r115_cert"]), sorted(r115_targets), strict=True):
        assert box(parent) == expected and original_probe == r115_targets[expected]
        for child, label, proof in partition_rows(expected, rows, 5):
            if label == "open":
                assert proof == [] and child not in r115_provenance
                r115_provenance[child] = f"R115_open_original_probe_{original_probe}"
            else:
                assert label in {"projected", "energy", "floor"} and child not in r115_closed
                r115_closed.add(child)
    untouched = r114_open - r115_targets.keys()
    assert untouched.isdisjoint(r115_provenance)
    r115_provenance.update(dict.fromkeys(untouched, "R115_untouched"))
    r115_open = tuple(sorted(r115_provenance))
    assert r115_open == residual(p["r115_residual"])

    rows = lines(p["r116_cert"])
    assert next(rows) == {"grid": GRID, "eta": ETA, "depth": 6,
                          "source_sha256": pins["r115_residual"]["sha256"]}
    geometry = {"excluded": [], "remaining": []}
    for index, (parent, (serial, partition)) in enumerate(zip(r115_open, rows, strict=True)):
        assert type(serial) is int and serial == index
        for child, label, proof in partition_rows(parent, partition, 6):
            if label == "open":
                assert proof == []
                key = "remaining"
            else:
                assert label == "projector-support" and len(proof) == 2
                key = "excluded"
            geometry[key].append([list(child), index, r115_provenance[parent]])
    if "r116_geometry" in p:
        with gzip.open(p["r116_geometry"], "rt") as stream:
            saved = json.load(stream)
        assert saved["grid"] == GRID and saved["eta"] == ETA
        assert saved["provenance"] == ["endpoints", "r115_residual_index", "family"]
        assert all(sorted(geometry[key]) == saved[key] for key in geometry)

    closed = {
        "R113_root": root_closed, "R113_coarse": coarse_closed,
        "R113_fine_overlay": fine_cuts, "R114": r114_closed, "R115": r115_closed,
        "R116": {tuple(row[0]) for row in geometry["excluded"]},
    }
    remaining = defaultdict(set)
    for endpoints, _, family in geometry["remaining"]:
        remaining[family].add(tuple(endpoints))
    union = set().union(*closed.values())
    open_boxes = set().union(*remaining.values())
    assert len(open_boxes) == len(geometry["remaining"]) and len(closed["R116"]) == len(geometry["excluded"])
    assert len(union) == sum(map(len, closed.values())) and union.isdisjoint(open_boxes)
    assert volume(ROOT) == sum(map(volume, union)) + sum(map(volume, open_boxes))
    for parent, full_closed, still_open in ((r113_open, r114_closed, r114_open),
                                             (r114_open, r115_closed, r115_open),
                                             (r115_open, closed["R116"], open_boxes)):
        assert sum(map(volume, parent)) == sum(map(volume, full_closed)) + sum(map(volume, still_open))

    def records():
        for label, boxes in sorted(closed.items()):
            for bounds in sorted(boxes):
                yield ["excluded", label, bounds]
        for family, boxes in sorted(remaining.items()):
            for bounds in sorted(boxes):
                yield ["remaining", family, bounds]

    def digest_records(rows):
        digest = sha256()
        for row in rows:
            digest.update(encoded(row))
        return digest.hexdigest()

    report = {
        "grid": GRID,
        "root_endpoints": ROOT,
        "root": stats([ROOT]),
        "full_cost_exclusions_by_pass": {label: stats(boxes) for label, boxes in closed.items()},
        "residual_by_round": {label: stats(boxes) for label, boxes in
                              (("R113", r113_open), ("R114", r114_open),
                               ("R115", r115_open), ("R116", open_boxes))},
        "new_R114_R116_union": stats(r114_closed | r115_closed | closed["R116"]),
        "cumulative_full_cost_union": stats(union),
        "cumulative_partition_jsonl_sha256": digest_records(records()),
        "cumulative_excluded_sorted_endpoints_jsonl_sha256": digest_records(sorted(union)),
        "remaining_sorted_endpoints_jsonl_sha256": digest_records(sorted(open_boxes)),
        "remaining_by_R115_family": {family: stats(boxes) for family, boxes in sorted(remaining.items())},
        "remaining_family_hulls": {
            family: [endpoint for i in AXES for endpoint in
                     (min(b[i] for b in boxes), max(b[i + 1] for b in boxes))]
            for family, boxes in sorted(remaining.items())
        },
        "relative_R116_reduction": str(Fraction(sum(map(volume, closed["R116"])), sum(map(volume, r115_open)))),
        "R114_restricted_row": {
            "endpoints": ROW0,
            "is_R113_open": ROW0 in r113_open,
            "r115_original_probe": r115_targets.get(ROW0),
            "full_cost_covered_at_R116_integer_volume": sum(isect_volume(ROW0, b) for b in union),
            "closed_residual_intersections": sum(
                all(min(b[i + 1], ROW0[i + 1]) >= max(b[i], ROW0[i]) for i in AXES) for b in open_boxes
            ),
            "integer_volume": volume(ROW0),
        },
        "R115_guarded_parent_support": {
            "parent_boxes": stats(r115_targets),
            "overlap_with_R116_residual": stats({
                tuple(bounds) for bounds, _, family in geometry["remaining"]
                if family.startswith("R115_open_original_probe_")
            }),
            "sorted_parent_endpoints_jsonl_sha256": digest_records(sorted(r115_targets)),
        },
    }
    assert json.loads(encoded(report)) == expected_reports["r116_geometry"]
    new_excluded, new_remaining, exact_report, probe_margin = refine(
        sorted(geometry["remaining"]), certificate, pins["r116_geometry"],
        GRID, Fraction(ETA), split, volume, workers, expected_reports["r116_open_probe"],
    )
    assert exact_report == expected_reports["r117_exact"]

    closed["R117"] = new_excluded
    assert union.isdisjoint(new_excluded)
    union.update(new_excluded)
    remaining.clear()
    for bounds, family in new_remaining:
        remaining[family].add(bounds)
    open_boxes = set().union(*remaining.values())
    assert len(open_boxes) == len(new_remaining) and union.isdisjoint(open_boxes)
    assert volume(ROOT) == sum(map(volume, union)) + sum(map(volume, open_boxes))
    if emit:
        for row in records():
            sys.stdout.buffer.write(encoded(row))
    return {
        "r116_geometry": report,
        "r117_exact": exact_report,
        "r117_geometry": {
            "new_full_cost_exclusions": stats(new_excluded),
            "cumulative_full_cost_union": stats(union),
            "remaining": stats(open_boxes),
            "remaining_by_R115_family": {family: stats(boxes) for family, boxes in sorted(remaining.items())},
            "remaining_family_hulls": {
                family: [endpoint for i in AXES for endpoint in
                         (min(b[i] for b in boxes), max(b[i + 1] for b in boxes))]
                for family, boxes in sorted(remaining.items())
            },
            "cumulative_partition_jsonl_sha256": digest_records(records()),
            "cumulative_excluded_sorted_endpoints_jsonl_sha256": digest_records(sorted(union)),
            "remaining_sorted_endpoints_jsonl_sha256": digest_records(sorted(open_boxes)),
            "r117_excluded_sorted_endpoints_jsonl_sha256": digest_records(sorted(new_excluded)),
        },
        "open_probe": {
            **expected_reports["r116_open_probe"],
            "r117_enclosure_margin": probe_margin,
            "total_cost_floor_fraction": "3/4",
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--boxes", action="store_true", help="emit the verified partition as JSON Lines")
    parser.add_argument("--geometry-pins", type=Path, help="use relocated paths with the registered digests")
    args = parser.parse_args()
    if not __debug__:
        parser.error("the replay requires Python assertions")
    if args.workers < 1:
        parser.error("--workers must be positive")

    pins = load(HERE / "pins.json")
    if args.geometry_pins:
        paths = load(args.geometry_pins)
        for name, path in paths.items():
            pins["geometry"][name]["path"] = path
    certificate_path = pinned_file(HERE / "coverage.json.gz", pins["r117_certificate"])
    with gzip.open(certificate_path, "rt") as stream:
        certificate = json.load(stream)
    report = replay(pins["geometry"], certificate, load(HERE / "expected.json"), args.workers, args.boxes)
    if not args.boxes:
        sys.stdout.buffer.write(encoded(report))


if __name__ == "__main__":
    main()
