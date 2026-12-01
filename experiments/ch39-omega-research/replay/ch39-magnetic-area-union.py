"""Replay closed magnetic covers and actual zero membership with integer arithmetic."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
GRID = 32768
NEWTON_GRID = 8192
NEWTON_PARENT = 1024
COARSE_GRID = 512
HEIGHT_SCALE = 1 << 80
SLOPE_SCALE = 1 << 96
SLOPE_FLOORS = (5196497859748491246312295324, 5898555020299856066413017401)
INPUTS = {
    "newton": "e378ecff967ba74329ca95277b8393a012e8627a25a1c99444332f6d9a2c62b4",
    "free": "538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be",
    "heights": "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef",
    "extension": "845ab8056696d8f11d5fdd8d7128e34f872135925b8698263e564eb612ccf15b",
    "clock": "042d619bc24cc07727756518cf29100a706548261320c33f3bdaf49f6e0fc42e",
}


def digest(obj):
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("ascii")
    return sha256(raw).hexdigest()


def checked_bytes(path, kind):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != INPUTS[kind]:
        raise ValueError(f"SHA-256 mismatch for {kind}: {path}")
    return raw


def square(i, j, width, label, denominator):
    scale = GRID // denominator
    assert denominator * scale == GRID and width > 0
    return (scale*i, scale*(i+width), scale*j, scale*(j+width), label)


def reflect(rect):
    x0, x1, y0, y1, label = rect
    return (GRID-x1, GRID-x0, GRID-y1, GRID-y0, label)


def read_newton(path):
    witness, *records, summary = map(json.loads, checked_bytes(path, "newton").splitlines())
    boxes = [row["box"] for row in records]
    assert len(boxes) == summary["boxes"] == 3755
    assert summary["coordinate_denominator"] == NEWTON_GRID and witness["whole_cluster"] is None
    assert digest(boxes) == summary["closed_cover_digest"]
    cells = {}
    parents = defaultdict(set)
    counts = Counter()
    accepted, pending = [], []
    side = NEWTON_GRID // NEWTON_PARENT
    for i, j, width, label, gap, method in boxes:
        if label is None:
            assert width == 1 and gap == 0 and method == "unresolved"
        else:
            assert label in (2, 3) and gap > 0 and method in ("norm", "projection")
        assert width in (1, 2, 4, 8) and i % width == j % width == 0
        assert 0 <= i < i+width <= NEWTON_GRID//2 and 0 <= j < j+width <= NEWTON_GRID
        parent = (i//side, j//side)
        parents[parent].add(label)
        for u in range(i, i+width):
            for v in range(j, j+width):
                assert (u, v) not in cells
                cells[u, v] = label
        counts[str(label)] += 2*width**2
        rect = square(i, j, width, label, NEWTON_GRID)
        (pending if label is None else accepted).extend((rect, reflect(rect)))
    assert len(parents) == 359 and len(cells) == len(parents)*side**2
    full = set(parents) | {(NEWTON_PARENT-1-i, NEWTON_PARENT-1-j) for i, j in parents}
    assert len(full) == summary["input_cells"] == 718
    assert digest(sorted(full)) == summary["input_cells_sha256"]
    whole = Counter()
    for labels in parents.values():
        whole[str(next(iter(labels))) if len(labels) == 1 else "mixed"] += 2
    assert whole == summary["whole_cells"]
    assert areas(counts, NEWTON_GRID) == summary["area_by_index"]
    return accepted, pending, witness["witnesses"]


def read_free(path):
    *records, summary = map(json.loads, checked_bytes(path, "free").splitlines())
    assert len(records) == 21
    raw = []
    for record in records:
        label = record["I"]
        assert label in (0, 2, 3) and record["inertia"] == [518+label, 518-label]
        i, j = record["center"]
        radius = record["radius"]
        variation = Fraction(2*355*radius*18, 113*GRID)
        schur_gap = Fraction(record["center_gap"]) - variation - Fraction(1, 10**9)
        assert variation == Fraction(record["variation_upper"])
        assert schur_gap > 0 and schur_gap == Fraction(record["schur_gap_lower"])
        assert Fraction(record["wilson_gap_lower"]) == 1/(10+100*(20+400/schur_gap))
        rect = square(i-radius, j-radius, 2*radius, label, GRID)
        raw.extend((rect, reflect(rect)))
    cover = summary["cover"]
    assert digest(cover) == summary["union_sha256"]
    assert cover["size"] == COARSE_GRID and cover["fine_size"] == GRID
    whole_counts = Counter(str(label) for _, _, label in cover["whole"])
    fine_counts = Counter()
    clipped = [square(i, j, 1, label, COARSE_GRID) for i, j, label in cover["whole"]]
    for u, v, w, label in cover["fine_rows"]:
        assert 0 <= v < w <= GRID
        clipped.append((u, u+1, v, w, label))
        fine_counts[str(label)] += w-v
    assert whole_counts == summary["whole_counts"] and fine_counts == summary["fine_counts"]
    expected = {int(label): fine_counts[label]+(GRID//COARSE_GRID)**2*whole_counts[label]
                for label in fine_counts.keys() | whole_counts.keys()}
    assert Fraction(expected[3], GRID**2) == Fraction(summary["index_3_area_lower"])
    assert Fraction(expected[0]+expected[2], GRID**2) == Fraction(summary["excluded_area"])
    return raw, clipped, expected


def merge_row(spans):
    merged = []
    for low, high, label in sorted(spans):
        if merged and low <= merged[-1][1] and label == merged[-1][2]:
            start, end, _ = merged[-1]
            merged[-1] = (start, max(high, end), label)
        else:
            merged.append((low, high, label))
    return tuple(merged)


def grid_rows(rectangles):
    strips = defaultdict(list)
    for x0, x1, y0, y1, label in rectangles:
        assert 0 <= x0 < x1 <= GRID and 0 <= y0 < y1 <= GRID
        for x in range(x0, x1):
            strips[x].append((y0, y1, label))
    return {x: merge_row(spans) for x, spans in strips.items()}


def sweep_finer(rectangles):
    """Independently sweep two coordinates at twice the grid resolution."""
    changes = defaultdict(list)
    for x0, x1, y0, y1, label in rectangles:
        changes[2*x0].append((2*y0, 2*y1, label, 1))
        changes[2*x1].append((2*y0, 2*y1, label, -1))
    events = Counter()
    rows = {}
    x_values = sorted(changes)
    for left, right in zip(x_values, x_values[1:]):
        for low, high, label, step in changes[left]:
            events[low, label] += step
            events[high, label] -= step
        events = Counter({key: delta for key, delta in events.items() if delta})
        running = Counter()
        spans = []
        previous = 0
        for (y, label), delta in sorted(events.items()):
            if y > previous:
                active = [key for key, n in running.items() if n]
                assert len(active) <= 1
                if active:
                    spans.append((previous, y, active[0]))
            running[label] += delta
            assert running[label] >= 0
            previous = y
        assert not any(running.values())
        if spans:
            row = merge_row(spans)
            for x in range(left, right):
                rows[x] = row
    return rows


def closed_strips_compatible(rows, grid):
    """Check contacts within a strip and across its two periodic boundaries."""
    for x, row in rows.items():
        adjacent = row + rows.get((x+1) % grid, ())
        with_seam = adjacent + tuple((0, 0, label) for _, high, label in adjacent if high == grid)
        last_end, last_label = -1, None
        for low, high, label in sorted(with_seam):
            if low <= last_end:
                assert label == last_label, (grid, x, low, label, last_label)
            if high > last_end:
                last_end, last_label = high, label


def area_counts(rows):
    counts = Counter()
    for row in rows.values():
        for low, high, label in row:
            counts[label] += high-low
    return counts


def areas(counts, denominator):
    return {str(label): str(Fraction(n, denominator**2)) for label, n in counts.items()}


def contained(container, subset):
    for x, row in subset.items():
        outer = container.get(x, ())
        for low, high, label in row:
            assert any(a <= low and high <= b and k == label for a, b, k in outer)


def check_witnesses(witnesses, rows):
    covered = 0
    for i, j, (label, gap, method) in witnesses:
        scale = GRID // NEWTON_PARENT
        assert gap > 0 and method == "norm"
        for x, y in ((i*scale, j*scale), (-i*scale, -j*scale)):
            x, y = x % GRID, y % GRID
            touching = {k for u in (x, (x-1) % GRID) for lo, hi, k in rows.get(u, ())
                        if lo <= y <= hi or y == 0 and hi == GRID}
            assert touching <= {label}
            covered += bool(touching)
    return covered


def slope_floors():
    clock_path = ROOT / "ch39-integer-only-joint-box-clock.py"
    checked_bytes(clock_path, "clock")
    ring = run_path(str(clock_path))
    primitive = ring["ZERO"], ring["ONE"]
    for _ in range(94):
        primitive = ring["positive_half_angle"](primitive)
    inverse_origin = ring["conjugate"](ring["source_phase"](244))
    for chord, floor in zip((724, 804), SLOPE_FLOORS, strict=True):
        clock = ring["mul"](ring["source_phase"](chord), inverse_origin)
        assert clock[0].lo > 0 and clock[1].lo > 0 and 0 < floor < floor+1 < SLOPE_SCALE//4
        lower = ring["conjugate"](ring["power"](primitive, floor))
        upper = ring["conjugate"](ring["power"](primitive, floor+1))
        assert ring["mul"](clock, lower)[1].lo > 0
        assert ring["mul"](clock, upper)[1].hi < 0
    return SLOPE_FLOORS


def height_codes(path, kind, count):
    raw = checked_bytes(path, kind)
    assert len(raw) == 12*count
    return [int.from_bytes(raw[i:i+12], "big") for i in range(0, len(raw), 12)]


def coordinate_cells(code, slope, grid):
    denom = 2*HEIGHT_SCALE*SLOPE_SCALE
    lower = (2*code-1)*slope*grid
    upper = (2*code+1)*(slope+1)*grid
    # The enclosure has positive width. At an exact upper boundary its
    # last open cell suffices, since the certificate covers its closure.
    first = lower // denom
    last = (upper-1) // denom
    boundary = lower <= (first+1)*denom <= upper or lower % denom == 0
    return range(first, last+1), boundary


def label_at(rows, a_cells, b_cells, grid):
    labels = set()
    for x in a_cells:
        spans = rows.get(x % grid, ())
        for y in b_cells:
            y %= grid
            labels.add(next((k for low, high, k in spans if low <= y < high), None))
    if len(labels) == 1:
        return labels.pop()
    return None


def census(codes, rows, fine_rows, clipped_rows, pending, include_indices):
    floors = slope_floors()
    fine_grid = 2*GRID
    labels = (0, 2, 3, None)
    indices = [{label: [] for label in labels} for _ in range(2)]
    clipped_counts = [Counter(dict.fromkeys(labels, 0)) for _ in range(2)]
    boundaries = [Counter(), Counter()]
    in_pending = [[], []]
    coarse_codes = [sha256(), sha256()]
    for i, code in enumerate(codes, 1):
        batch = int(i > 72152)
        a, b = [coordinate_cells(code, f, GRID)[0] for f in floors]
        labelled = label_at(rows, a, b, GRID)
        (af, ax), (bf, bx) = [coordinate_cells(code, f, fine_grid) for f in floors]
        assert labelled == label_at(fine_rows, af, bf, fine_grid)
        clipped_label = label_at(clipped_rows, a, b, GRID)
        assert clipped_label is None or clipped_label == labelled
        clipped_counts[batch][clipped_label] += 1
        boundaries[batch]["724"] += ax
        boundaries[batch]["804"] += bx
        boundaries[batch]["either"] += ax or bx
        if label_at(pending, a, b, GRID) == -1:
            assert labelled is None
            in_pending[batch].append(i)
        indices[batch][labelled].append(i)
        # Cross-check the established 512-grid catalogue for both batches.
        (ac, a_cut), (bc, b_cut) = [coordinate_cells(code, f, COARSE_GRID) for f in floors]
        assert not a_cut and not b_cut
        packed = (ac.start % COARSE_GRID)*COARSE_GRID + (bc.start % COARSE_GRID)
        coarse_codes[batch].update(packed.to_bytes(3, "big"))
    assert [h.hexdigest() for h in coarse_codes] == [
        "b6b457db4bcd9ee39d1f5ea8e38bad1979e6ce670f8c528c69e183049f493986",
        "e68b58b607270812e15ffd36b062078d1168b012eed4fbc33157971ad756787e",
    ]
    return [
        {
            "first": first, "last": last,
            "counts": {str(k): len(ns) for k, ns in found.items()},
            "index_list_sha256": {str(k): digest(ns) for k, ns in found.items()},
            "indices": {str(k): ns for k, ns in found.items() if include_indices or k == 3},
            "fine_coordinate_boundary_contacts": dict(cuts),
            "inside_newton_pending_indices": unresolved,
            "counts_with_free_clipped": {str(k): n for k, n in clipped.items()},
        }
        for (first, last), found, cuts, unresolved, clipped in zip(
            ((1, 72152), (72153, 77152)), indices, boundaries, in_pending, clipped_counts,
            strict=True)
    ]


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("newton", type=Path, help="Pinned depth-3 Newton output")
    parser.add_argument("free", type=Path, help="Pinned free-torus magnetic output")
    parser.add_argument("extension", type=Path, help="Pinned 5000-height extension in u96be")
    parser.add_argument("--indices", action="store_true", help="Include every index list")
    args = parser.parse_args()
    newton, unresolved, witnesses = read_newton(args.newton)
    raw, clipped, expected = read_free(args.free)
    newton_rows = grid_rows(newton)
    raw_rows = grid_rows(raw)
    clipped_rows = grid_rows(clipped)
    assert area_counts(clipped_rows) == expected
    contained(raw_rows, clipped_rows)

    combined = newton + raw
    union = grid_rows(combined)
    clipped_union = grid_rows(newton + clipped)
    fine = sweep_finer(combined)
    closed_strips_compatible(union, GRID)
    closed_strips_compatible(fine, 2*GRID)
    assert len(fine) == 2*len(union)
    for x, spans in union.items():
        scale_spans = tuple((2*lo, 2*hi, k) for lo, hi, k in spans)
        assert fine[2*x] == fine[2*x+1] == scale_spans
    witnesses_covered = check_witnesses(witnesses, union)
    counts = area_counts(union)
    assert {k: 4*n for k, n in counts.items()} == area_counts(fine)
    overlaps = area_counts(newton_rows) + area_counts(raw_rows) - counts
    pending = grid_rows([(*rect[:4], -1) for rect in unresolved])
    pending_disjoint_cell_count = sum(area_counts(pending).values())
    # The fixture's pending rectangles may share edges with classified rectangles.
    for x, spans in pending.items():
        for low, high, _ in spans:
            assert not any(max(low, lo) < min(high, hi) for lo, hi, _ in union.get(x, ()))

    codes = (height_codes(ROOT / "ch39-prime-two-zero-heights.u96be", "heights", 72152)
             + height_codes(args.extension, "extension", 5000))
    assert 0 < codes[0] and all(a < b for a, b in zip(codes, codes[1:]))
    total = GRID**2
    print(json.dumps({
        "input_sha256": INPUTS,
        "grid": GRID,
        "finer_grid": 2*GRID,
        "closed_union_rows_sha256": digest(sorted(union.items())),
        "finer_closed_union_rows_sha256": digest(sorted(fine.items())),
        "labelled_cell_counts": dict(counts),
        "finer_labelled_cell_counts": dict(area_counts(fine)),
        "unlabelled_cells": total-sum(counts.values()),
        "finer_unlabelled_cells": 4*(total-sum(counts.values())),
        "newton_pending_cells": pending_disjoint_cell_count,
        "newton_finer_pending_cells": 4*pending_disjoint_cell_count,
        "newton_witnesses_in_union": witnesses_covered,
        "newton_area": areas(area_counts(newton_rows), GRID),
        "free_raw_area": areas(area_counts(raw_rows), GRID),
        "free_clipped_area": areas(area_counts(clipped_rows), GRID),
        "newton_and_free_raw_overlap_area": areas(overlaps, GRID),
        "newton_with_free_clipped_area": areas(area_counts(clipped_union), GRID),
        "union_area": areas(counts, GRID),
        "density_3_lower": str(Fraction(counts[3], total)),
        "density_3_upper": str(1-Fraction(counts[0]+counts[2], total)),
        "density_non_3_upper": str(1-Fraction(counts[3], total)),
        "actual_zeros": census(codes, union, fine, clipped_union, pending, args.indices),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
