"""Intersect the nine-Yukawa closed cover with independent Wilson certificates."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise, product
import json
import os
from pathlib import Path
import runpy
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
GRID = 1024
FINE = 32768
SCALE = FINE // GRID
TILE = 8 * SCALE
TICKS = 10**12
EXTENSION_SHA = "845ab8056696d8f11d5fdd8d7128e34f872135925b8698263e564eb612ccf15b"
POINT_ROWS_SHA = "29820957f532164268054879f7362576e961c6b32ec641006aa935b1205d82b5"
SOURCE_PINS = {
    "light-yukawa-global-cover": "8606b26d3bc5465336ea984d8e4f79fcdafee8a5bc1a1ba74284809f365adb0c",
    "free-torus-newton-cover": "7d1a30149430c13b64bba66fe4fcdf523547c082178bd5b2f96467b22e4b53c4",
    "free-reference-real-zero-candidates": "4ec4bc044d4617e66412498c8dea3b44b04304764ae1656ef3b3114891319d34",
    "integer-only-joint-box-clock": "042d619bc24cc07727756518cf29100a706548261320c33f3bdaf49f6e0fc42e",
    "free-torus-magnetic-cover": "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "full-candidate-magnetic-audit": "ac5c7d02b6a77d29112e1d639ba59b254e01af5fb0734e65e05294716d1851a4",
}


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value):
    return sha256(encode(value).encode("ascii")).hexdigest()


def pinned(path, expected, *, last_line=False):
    raw = path.read_bytes()
    if last_line:
        raw = raw.splitlines()[-1]
    actual = sha256(raw).hexdigest()
    if actual != expected:
        raise ValueError(f"{path}: SHA-256 {actual}, expected {expected}")
    return raw


def checked_source(name):
    path = ROOT / f"ch39-{name}.py"
    pinned(path, SOURCE_PINS[name])
    return runpy.run_path(str(path))


def reflect(box):
    a, b, c, d = box
    return FINE-b, FINE-a, FINE-d, FINE-c


def square(i, j, width, denominator=GRID):
    scale = FINE // denominator
    assert scale * denominator == FINE
    return i*scale, (i+width)*scale, j*scale, (j+width)*scale


def periodic(box):
    a, b, c, d = box
    for i, j in product(range(-1, 2), repeat=2):
        x, y = i*FINE, j*FINE
        clipped = max(0, a+x), min(FINE, b+x), max(0, c+y), min(FINE, d+y)
        if clipped[0] < clipped[1] and clipped[2] < clipped[3]:
            yield clipped


def old_and_magnetic(path):
    mag = checked_source("free-torus-magnetic-cover")
    old = mag["old_zero_cover"]()
    assert len(old) == 14400
    assert digest(sorted(old)) == "fb91c03c0c4cfe195827c48ad10ebd570212972da556ab0413c482c2b09557e3"
    old_boxes = {square(i, j, 1, 512) for i, j in old}

    raw = pinned(path, "538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be")
    *records, summary = map(json.loads, raw.splitlines())
    assert len(records) == 21 and summary["union_sha256"] == digest(summary["cover"])
    boxes = defaultdict(set)
    for record, expected in zip(records, mag["BOXES"], strict=True):
        i, j, radius, index, gap = expected
        assert (record["center"], record["radius"], record["I"]) == ([i, j], radius, index)
        assert record["inertia"] == [518+index, 518-index]
        variation = Fraction(36*355*radius, 113*FINE)
        schur = Fraction(gap, 10**6)-variation-Fraction(1, 10**9)
        assert schur == Fraction(record["schur_gap_lower"]) > 0
        assert Fraction(record["wilson_gap_lower"]) == 1/(10+100*(20+400/schur))
        box = square(i-radius, j-radius, 2*radius, FINE)
        boxes[index].update(periodic(box))
        boxes[index].update(periodic(reflect(box)))
    # The input's cover object was clipped for an earlier application. The
    # per-box inertia and perturbation proof is on the entire closed square.
    return old_boxes, boxes


def six_rectangles(path, magnet_three):
    raw = pinned(path, "6af782f6ee9cc592fe8d2df66e7d0ed7068b7e04d4dca8e7c9a76e06636ddb90",
                 last_line=True)
    data = json.loads(raw)
    assert data["angle_denominator"] == FINE and data["feedback_strength"] == [0, 1]
    assert data["reference_turns"] == "all" and data["parameter_window"] == [
        "[-9/20,-2/5]", "[12*log(10),13*log(10)]"]
    assert data["covered_closed_unit_cells"] == 272 and data["undecided_cells"] == 0
    boxes = set()
    for record in data["rectangles"]:
        (a, b), (c, d) = record["rectangle"]
        assert (b-a)*(d-c) == record["cells"] and record["gap_lower_e12"] > 0
        boxes.add((a, b, c, d))
    assert len(boxes) == 6 and boxes == magnet_three
    return boxes


def refined_magnetic(path):
    raw = pinned(path, "e378ecff967ba74329ca95277b8393a012e8627a25a1c99444332f6d9a2c62b4")
    _, *records, summary = map(json.loads, raw.splitlines())
    rows = [row["box"] for row in records]
    denominator = summary["coordinate_denominator"]
    assert denominator == 8192 and len(rows) == summary["boxes"] == 3755
    assert digest(rows) == summary["closed_cover_digest"]
    occupied = set()
    counts = Counter()
    excluded = set()
    for i, j, width, index, gap, method in rows:
        assert index in (None, 2, 3) and 0 <= i < i+width <= denominator//2
        assert 0 <= j < j+width <= denominator
        assert (index is None and gap == 0 and method == "unresolved" or
                index is not None and gap > 0 and method in ("norm", "projection"))
        cells = set(product(range(i, i+width), range(j, j+width)))
        assert cells.isdisjoint(occupied)
        occupied.update(cells)
        counts[str(index)] += 2*len(cells)
        if index == 2:
            box = square(i, j, width, denominator)
            excluded.update((box, reflect(box)))
    assert sum(counts.values()) == 718*64
    assert {k: str(Fraction(n, denominator**2)) for k, n in counts.items()} == summary["area_by_index"]
    return excluded


def read_global(path):
    raw = pinned(path, "3b30cb56812c957ed40173f777731d50330a6ed2dfec5602a0894d6878a73f5a",
                 last_line=True)
    data = json.loads(raw)
    target = data["target_partition"]
    pairs = data["pair_partition"]
    assert data["budget"]["target_budget"] == 1664 and data["budget"]["reference_budget"] == 192
    assert data["grid"] == GRID
    needed = defaultdict(list)
    for row in pairs["remaining"]:
        needed[tuple(row["target"])].append(row)
    cells = set(map(tuple, target["remaining"]))
    assert set(needed) == cells and len(cells) == 426 and len(pairs["remaining"]) == 567

    # Independent atomic cover check on the coarsest common subgrid.
    tiles = [*(row["target"] for row in target["strip_excluded"]),
             *target["newton_excluded"], *target["reference_exhausted"], *target["remaining"]]
    used = set()
    for i, j, width in tiles:
        assert i % 8 == j % 8 == width % 8 == 0
        assert 0 <= i < i+width <= GRID//2 and 0 <= j < j+width <= GRID
        region = set(product(range(i//8, (i+width)//8), range(j//8, (j+width)//8)))
        assert used.isdisjoint(region)
        used.update(region)
    assert len(used) == (GRID//8)**2//2 and all(w == 8 for _, _, w in cells)
    assert data["target_area_upper"] == data["pair_area_upper"] == "213/4096"

    reference = defaultdict(list)
    for target_tile, ref in pairs["reference_excluded"]:
        reference[tuple(target_tile)].append(ref)
    for tile, rows in needed.items():
        reference[tile].extend(row["reference"] for row in rows)
    for tiles in reference.values():
        used = set()
        for i, j, width in tiles:
            assert width in (512, 1024) and i % width == j % width == 0
            assert 0 <= i < i+width <= GRID and 0 <= j < j+width <= GRID
            region = set(product(range(i//512, (i+width)//512), range(j//512, (j+width)//512)))
            assert used.isdisjoint(region)
            used.update(region)
        assert len(used) == 4
    return data, needed


def local_projection(cover, pairs, min_width):
    """Use fresh closed spectra and only the feedback proof's parameter boxes."""
    global_source = checked_source("light-yukawa-global-cover")
    spectral = checked_source("free-torus-newton-cover")
    loaded = {}
    with patch.object(runpy, "run_path", spectral["source_loader"](loaded)):
        free, refined, light = [runpy.run_path(str(ROOT / f"ch39-{name}.py"))
                                for name in ("free-reference-chiral-gauge", "refined-340-gauge",
                                             "light-yukawa-magnetic-targets")]
        flow = global_source["Cover"](free, refined, spectral, light)
        model = free["same"]["load_model"]()
        bands = free["tower"]["rank_bounds"](model)
        spectral_tools = spectral["spectral_tools"]
        with patch.dict(spectral_tools.__globals__, {"SIZE": FINE}):
            fine_bands, fine_projection = spectral_tools(free,model,bands,flow.flow.weights)
    assert all(cover["source_sha256"][name] == value for name, value in loaded.items())
    ticks = light["outward_bounds"]
    assert ticks(flow.common_projection) == cover["common_projected_feedback_e12"]
    assert [ticks(row) for row in flow.strips] == cover["two_projection_strips_e12"]
    parameter = [ticks(box) for box in flow.parameter_grid(global_source["PARTS"])]
    normalization = flow.normalization
    split = global_source["split"]
    gap_ticks = global_source["gap_ticks"]
    excluded = []
    trace = []
    partial_reference_exclusions = []
    area_target_reference = []
    for tile, branches in sorted(pairs.items()):
        todo = [tile]
        branch_parts = [
            [k for k, cell in enumerate(parameter)
             if all(a <= d and c <= b for (a,b), (c,d) in
                    zip(cell, row["parameters_e12"], strict=True))]
            for row in branches
        ]
        assert all(branch_parts)
        while todo:
            child = todo.pop()
            scores = [s+n for s,n in zip(flow.projection.cell(*child), normalization, strict=True)]
            distances = [max(gap_ticks(a,b) for a,b in zip(scores, window, strict=True))
                         for window in flow.strips]
            separated = [min(distances[k] for k in ks) for ks in branch_parts]
            if all(g > 0 for g in separated):
                box = square(*child)
                excluded.extend((box, reflect(box)))
                trace.append([child, separated])
            elif child[2] > min_width:
                todo.extend(reversed(split(child)))
            else:
                surviving = [row for row, g in zip(branches, separated, strict=True) if g == 0]
                area_target_reference.append((child, surviving))
                for row, g in zip(branches, separated, strict=True):
                    if g > 0:
                        partial_reference_exclusions.append([child, row["reference"], g])
    def point_logs(tile):
        with patch.dict(spectral_tools.__globals__, {"SIZE": FINE}):
            return spectral["mass_bands"](fine_bands(tile))

    return (flow, point_logs, fine_projection, loaded, excluded, trace,
            partial_reference_exclusions, area_target_reference)


def parameter_box(flow, ticks):
    return tuple((arb(a)/TICKS).union(arb(b)/TICKS).intersection(window)
                 for (a,b),window in zip(ticks,flow.flow.window,strict=True))


def strengthen_feedback(flow, pairs, pair_regions, exclusions):
    target_tiles = {(i//8,j//8) for i,j,_ in pairs}
    covered = masks_for_targets(target_tiles, exclusions)
    trace = []
    excluded_targets = []
    tightened = {}
    dropped = set()
    full = (1 << TILE)-1

    def intersects_remainder(tile):
        a,b,c,d = square(*tile)
        i,j = a//TILE,c//TILE
        bits = ((1 << (d-c))-1) << (c%TILE)
        return any((full ^ covered[i,j][k]) & bits for k in range(a%TILE,a%TILE+b-a))

    def evaluate(tile, reference, box):
        narrowed, history = flow.contract(tile,reference,box,local_feedback=True,passes=2)
        trace.append(dict(target=tile, reference=reference, images=history))
        return narrowed

    for parent,branches in sorted(pairs.items()):
        if not intersects_remainder(parent):
            continue
        i,j,width = parent
        for row in branches:
            reference = tuple(row["reference"])
            initial = parameter_box(flow,row["parameters_e12"])
            narrower = evaluate(parent, reference, initial)
            if narrower is None:
                dropped.add((parent,reference))
                continue
            half = width//2
            for dx,dy in product((0,half),repeat=2):
                child = i+dx,j+dy,half
                if not intersects_remainder(child):
                    continue
                narrower_child = evaluate(child, reference, narrower)
                if narrower_child is None:
                    dropped.add((child,reference))
                else:
                    tightened[child,reference] = flow.light["outward_bounds"](narrower_child)

    filtered = []
    for tile,branches in pair_regions:
        i,j,width = tile
        # This strip replay stops at width two or records an entire deletion.
        assert width == 2
        parent = (i//8)*8,(j//8)*8,8
        child = (i//4)*4,(j//4)*4,4
        eligible = []
        for row in branches:
            ref = tuple(row["reference"])
            if (parent,ref) in dropped or (child,ref) in dropped:
                continue
            eligible.append(dict(row, parameters_e12=tightened.get((child,ref),row["parameters_e12"])))
        if eligible:
            filtered.append((tile,eligible))
        else:
            box = square(*tile)
            excluded_targets.extend((box,reflect(box)))
    return excluded_targets, trace, filtered


def masks_for_targets(targets, exclusions):
    """Exact solid interior ownership, with closed rectangles emitted below."""
    fields = {key: [0]*TILE for key in targets}
    for a, b, c, d in exclusions:
        for i,j in product(range(a//TILE, (b-1)//TILE+1),
                           range(c//TILE, (d-1)//TILE+1)):
            rows = fields.get((i,j))
            if rows is None:
                continue
            y0, y1 = max(0, c-j*TILE), min(TILE, d-j*TILE)
            bits = ((1 << (y1-y0))-1) << y0
            for x in range(max(0, a-i*TILE), min(TILE, b-i*TILE)):
                rows[x] |= bits
    return fields


def intervals_from_mask(mask):
    intervals = []
    while mask:
        lo = (mask & -mask).bit_length()-1
        tail = mask >> lo
        width = (tail ^ (tail+1)).bit_length()-1
        intervals.append((lo, lo+width))
        mask ^= ((1 << width)-1) << lo
    return intervals


def remaining_rectangles(key, rows):
    i,j = (v*TILE for v in key)
    full = (1 << TILE)-1
    cuts = [0, *(k for k in range(1, TILE) if rows[k] != rows[k-1]), TILE]
    return [[i+a, i+b, j+c, j+d] for a,b in pairwise(cuts)
            for c,d in intervals_from_mask(full ^ rows[a])]


def sweep_area(target, exclusions):
    """Independent area and disjoint-interior check, using endpoint events."""
    a,b,c,d = target
    events = defaultdict(list)
    events[a], events[b] = [], []
    for x0,x1,y0,y1 in exclusions:
        x0,x1,y0,y1 = max(a,x0),min(b,x1),max(c,y0),min(d,y1)
        if x0 < x1 and y0 < y1:
            events[x0].append((y0,y1,1))
            events[x1].append((y0,y1,-1))
    active = Counter()
    area = 0
    for left,right in pairwise(sorted(events)):
        for lo,hi,sign in events[left]:
            active[lo,hi] += sign
            assert active[lo,hi] >= 0
            if not active[lo,hi]:
                del active[lo,hi]
        extent = c
        for lo,hi in sorted(active):
            area += (right-left)*max(0, hi-max(lo,extent))
            extent = max(extent,hi)
    return area


def geometry(tiles, groups, pair_regions=None):
    all_tiles = {square(*tile) for tile in tiles}
    all_tiles |= {reflect(box) for box in all_tiles}
    targets = {(a//TILE,c//TILE): (a,b,c,d) for a,b,c,d in all_tiles}
    fields = {key: [0]*TILE for key in targets}
    area = {}
    earlier = defaultdict(set)
    for label, exclusions in groups:
        for key, rows in masks_for_targets(targets, exclusions).items():
            fields[key] = [x | y for x,y in zip(fields[key], rows, strict=True)]
        for box in exclusions:
            for i in range(box[0]//TILE, (box[1]-1)//TILE+1):
                earlier[i].add(box)
        units = 0
        for key, rows in fields.items():
            occupied = sum(row.bit_count() for row in rows)
            assert occupied == sweep_area(targets[key], earlier[key[0]])
            units += TILE*TILE-occupied
        area[label] = str(Fraction(units, FINE**2))

    reps = {}
    for key, rows in sorted(fields.items()):
        reflected = FINE//TILE-1-key[0], FINE//TILE-1-key[1]
        other = fields[reflected]
        assert all(a == int(f"{b:0{TILE}b}"[::-1],2)
                   for a,b in zip(rows, reversed(other), strict=True))
        if key[0] < FINE//TILE//2:
            reps[key] = remaining_rectangles(key, rows)
            assert sum((b-a)*(d-c) for a,b,c,d in reps[key]) == TILE*TILE-sum(
                row.bit_count() for row in rows)
    remaining = [[list(key), rows] for key, rows in reps.items() if rows]
    pair_area = None
    if pair_regions is not None:
        pair_units = 0
        for tile, branches in pair_regions:
            box = square(*tile)
            key = box[0]//TILE, box[2]//TILE
            size = (box[1]-box[0])*(box[3]-box[2])
            local = 0
            for x0,x1,y0,y1 in reps[key]:
                local += max(0,min(box[1],x1)-max(box[0],x0))*max(0,min(box[3],y1)-max(box[2],y0))
            assert 0 <= local <= size
            pair_units += 2*local*sum(row["reference"][2]**2 for row in branches)
        pair_area = str(Fraction(pair_units,FINE**2*GRID**2))
    return fields, area, remaining, pair_area


def read_heights(path):
    zeros = checked_source("free-reference-real-zero-candidates")
    pinned(ROOT / "ch39-integer-only-joint-box-clock.py", SOURCE_PINS["integer-only-joint-box-clock"])
    codes = zeros["frozen_codes"]()
    if path is None:
        extension, counts = zeros["extension_codes"]()
        raw = b"".join(v.to_bytes(12,"big") for v in extension)
        assert sha256(raw).hexdigest() == EXTENSION_SHA and counts == [72152,77152]
    else:
        raw = pinned(path, EXTENSION_SHA)
        extension = [int.from_bytes(raw[k:k+12],"big") for k in range(0,len(raw),12)]
    assert len(extension) == 5000 and all(a < b for a,b in pairwise([codes[-1],*extension]))
    return zeros, codes + extension


def point_indices(manifest, prefix, directory=None, *, full_rows=False):
    audit = checked_source("full-candidate-magnetic-audit")
    shards = [prefix]
    if directory is not None:
        shards.extend(sorted(directory.glob("[0-9][0-9][0-9][0-9]-[0-9][0-9][0-9][0-9].jsonl")))
    report = audit["audit"](manifest, shards)
    assert report["rows_sha256"] == POINT_ROWS_SHA
    assert report["statuses"] == {"invertible": 3625}
    rows = {}
    for path in shards:
        for line in path.read_bytes().splitlines()[1:-1]:
            data = json.loads(line)
            rows[data["zero"]] = data if full_rows else data["I"]
    return rows, report, {path.name: sha256(path.read_bytes()).hexdigest() for path in shards}


def catalogue(zeros, codes, layers, indices, point_data):
    slopes = zeros["arb_slopes"]()
    floors = zeros["integer_slope_floors"]()
    assert floors == [5196497859748491246312295324,5898555020299856066413017401]
    assert all(arb(k)/2**96 < slope < arb(k+1)/2**96 for k,slope in zip(floors,slopes))
    denominator = 2**177
    margin = denominator
    rows = []
    counts = Counter()
    residual = []
    for number, code in enumerate(codes, 1):
        height = zeros["height_ball"](code)
        cell = []
        for chord, slope, floor in zip((724,804), slopes, floors, strict=True):
            lo = (2*code-1)*floor*FINE
            hi = (2*code+1)*(floor+1)*FINE
            k,r = divmod(lo,denominator)
            gap = min(r,(k+1)*denominator-hi)
            if gap <= 0:
                cell = None
                break
            assert k == zeros["arb_cell"](slope*height*FINE, number, chord)
            margin = min(gap,margin)
            cell.append(k%FINE)
        if cell is None:
            rows.append([number, None, "unresolved_grid_boundary", indices.get(number)])
            residual.append([number, None])
            counts["unresolved_grid_boundary"] += 1
            continue
        i,j = cell
        key = i//TILE,j//TILE
        bit = 1 << (j%TILE)
        if key not in layers[0][1]:
            label = "global_feedback"
        else:
            label = next((name for name, field in layers if field[key][i%TILE] & bit), None)
        index = indices.get(number)
        if (number in point_data or label in ("six_feedback", "local_feedback", "global_feedback")):
            point_status = "point_feedback" if number in point_data else label
            label = point_status
        elif label is None and index is not None and index != 3:
            label = "point_magnetic"
        if label is None:
            label = "unresolved_index_three" if index == 3 else "unresolved"
            residual.append([number, cell])
        elif index == 3:
            assert label in ("global_feedback", "six_feedback", "local_feedback", "point_feedback")
        counts[label] += 1
        rows.append([number, cell, label, index])
    assert len(rows) == sum(counts.values()) == 77152
    return dict(counts=counts, rows=rows, rows_sha256=digest(rows), remainder=residual,
                remainder_sha256=digest(residual), min_grid_distance_lower_e12=margin*TICKS//denominator,
                slope_floors=floors)



def refine_catalogue(flow, point_logs, projection, pair_regions, catalogue_data):
    """Test certified occupied fine target cells with local spectra and reference splits."""
    pending = {tile: branches for tile,branches in pair_regions}
    logs_at = flow.logs
    projection_at = flow.projection.cell
    ticks = flow.light["outward_bounds"]
    traces = []
    updated = Counter()
    remainder = []
    rows = catalogue_data["rows"]
    for number, cell in catalogue_data["remainder"]:
        i,j = cell
        if i >= FINE//2:
            i,j = FINE-1-i,FINE-1-j
        fine = i,j,1
        tile = 2*(i//(2*SCALE)),2*(j//(2*SCALE)),2
        marker = -1,-1,0
        logs, score = point_logs(fine), projection.cell(*fine)
        history = []
        left = []
        with (patch.object(flow, "logs", lambda tile: logs if tile == marker else logs_at(tile)),
              patch.object(flow.projection, "cell",
                           lambda *tile: score if tile == marker else projection_at(*tile))):
            for branch in pending[tile]:
                reference = tuple(branch["reference"])
                narrowed, trace = flow.contract(
                    marker,reference,parameter_box(flow,branch["parameters_e12"]),
                    local_feedback=True,passes=2,
                )
                history.append([reference,trace])
                if narrowed is None:
                    continue
                i0,j0,width = reference
                half = width//2
                for di,dj in product((0,half),repeat=2):
                    child = i0+di,j0+dj,half
                    result, trace = flow.contract(marker,child,narrowed,local_feedback=True,passes=2)
                    history.append([child,trace])
                    if result is not None:
                        left.append([child,ticks(result)])
        traces.append(dict(number=number, representative_fine_cell=fine,
                           images=history, remaining_reference=left))
        if left:
            remainder.append([number,cell])
        else:
            label = rows[number-1][2]
            updated[label] -= 1
            updated["catalogue_local_feedback"] += 1
            rows[number-1][2] = "catalogue_local_feedback"
    counts = dict(catalogue_data["counts"] + updated)
    # Counter addition discards zeros, but retains all positive final counts.
    assert sum(counts.values()) == 77152
    catalogue_data.update(counts=counts, rows_sha256=digest(rows), remainder=remainder,
                          remainder_sha256=digest(remainder))
    return traces


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("global_feedback",type=Path)
    parser.add_argument("magnetic",type=Path)
    parser.add_argument("six_feedback",type=Path)
    parser.add_argument("magnetic_refined",type=Path)
    parser.add_argument("point_feedback",type=Path)
    parser.add_argument("point_manifest",type=Path)
    parser.add_argument("point_prefix",type=Path)
    parser.add_argument("point_shards",type=Path,nargs="?",help="directory of continuation shards after point_prefix")
    parser.add_argument("--extension",type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions must be enabled")
    ctx.prec = 160
    ctx.threads = 1

    global_data,pairs = read_global(args.global_feedback)
    old, magnetic = old_and_magnetic(args.magnetic)
    six = six_rectangles(args.six_feedback,magnetic[3])
    numeric = refined_magnetic(args.magnetic_refined)
    raw = pinned(args.point_feedback,
                 "fba118b8a197cbde2c7a72aaef7c3c02740d03e534ba39b464aa18a5d7e98490",
                 last_line=True)
    point_data = json.loads(raw)
    checked_points = {row["target"] for row in point_data["targets"]
                      if row["all_references"]["status"] == "excluded"
                      and row["all_references"]["gap_lower_e12"] > 0
                      and row["target"] <= 77152}
    assert checked_points == {34}
    zeros,codes = read_heights(args.extension)
    indices, point_report, shard_hashes = point_indices(args.point_manifest,args.point_prefix,args.point_shards)
    (flow, point_logs, fine_projection, loaded, local, trace, pair_trace,
     pair_regions) = local_projection(global_data,pairs,2)
    closed_exclusions = old | magnetic[0] | magnetic[2] | six | set(local)
    extra, newton_trace, pair_regions = strengthen_feedback(flow,pairs,pair_regions,closed_exclusions)
    groups = [("old_zero",old),("magnetic_zero",magnetic[0]),("magnetic_two",magnetic[2]),
              ("six_feedback",six),("local_feedback",set(local) | set(extra)),
              ("binary64_magnetic_two",numeric)]
    fields,areas,remaining,pair_area = geometry(pairs,groups,pair_regions)
    targets = set(fields)
    layers = [(label,masks_for_targets(targets,boxes)) for label,boxes in groups]
    # The fixed point statement covers just #34 in this prefix.
    results = catalogue(zeros,codes,layers,indices,checked_points)
    assert results["counts"]["unresolved_grid_boundary"] == 0
    assert all(index == 2 for _, _, label, index in results["rows"] if label == "binary64_magnetic_two")
    finite_trace = refine_catalogue(flow,point_logs,fine_projection,pair_regions,results)
    assert Fraction(areas["binary64_magnetic_two"]) < Fraction(213,4096)
    assert Fraction(pair_area) <= Fraction(areas["binary64_magnetic_two"])
    assert Fraction(areas["local_feedback"]) <= Fraction(areas["six_feedback"])
    print(encode({
        "denominator": FINE, "initial_area_upper": "213/4096", "target_area_upper_by_stage": areas,
        "pair_area_upper": pair_area, "representative_closed_remainder": remaining,
        "remainder_rectangles_sha256": digest(remaining), "local_projection_excluded": trace,
        "local_reference_excluded": pair_trace, "catalogue": results,
        "local_feedback_newton": newton_trace, "point_feedback_excluded": sorted(checked_points),
        "catalogue_local_feedback": finite_trace,
        "local_projection_source_sha256": loaded, 
        "point_magnetic_audit": {k:v for k,v in point_report.items() if not isinstance(v,list)},
        "point_magnetic_shard_sha256": shard_hashes, "direct_source_sha256": SOURCE_PINS,
        "input_raw_sha256": {key:sha256(path.read_bytes()).hexdigest()
                             for key,path in vars(args).items() if path is not None and path.is_file()},
        "height_codes_sha256": sha256(b"".join(v.to_bytes(12,"big") for v in codes)).hexdigest(),
    }))


if __name__ == "__main__":
    main()
