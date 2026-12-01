"""Cover the full light-Yukawa homotopy and test the first 77,152 actual zeros."""

from argparse import ArgumentParser, Namespace
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
import runpy
import sys
from unittest.mock import patch

for variable in (
    "BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
):
    os.environ[variable] = "1"

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
GRID, FINE, COUNT, TICKS = 1024, 32768, 77152, 10**12
REF = (0, 0, GRID)
COARSE_SHA = "4dbdd444f9d9bd9e70f1ad99a63b422658836169e4e8ba0f575e5a7d948ac571"
PINS = {
    "light-yukawa-global-cover": "8606b26d3bc5465336ea984d8e4f79fcdafee8a5bc1a1ba74284809f365adb0c",
    "light-yukawa-full-magnetic-rectangles": "bc4cf51fffac80a062daf363561473ba775498501b47d489771d5343cc81a250",
    "light-yukawa-magnetic-targets": "eb962ae1bfddc446e89c88b872428d2b1bc3801f79dfd2e2baf3fcb92bc4bbfc",
    "free-torus-newton-cover": "7d1a30149430c13b64bba66fe4fcdf523547c082178bd5b2f96467b22e4b53c4",
    "real-zero-all-strengths": "66876b045f98a13365f41dcd4b180ce5456710e4d6f56b717248779a7c1428d3",
    "real-zero-full-feedback": "7a142d2b858543a0e1a562b981a2bb7067c3fa22fe97ffd85cf4e72dc5bcb731",
    "newton-remainder-reference": "6c5ff2ba6124dfd04ae863147f1e6d6b0705fafaf2d11a3b53bd0b6688072fec",
    "free-reference-candidate-magnetic-index": "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328",
    "light-feedback-joint-cover": "6c6e8f77580e9377140e115cbf2bfdf507ff0ad04d01580e227f18c07df8129a",
}


def load(name, hashes):
    path = ROOT / f"ch39-{name}.py"
    fingerprint = sha256(path.read_bytes()).hexdigest()
    assert fingerprint == PINS.get(name, fingerprint), (name, fingerprint)
    assert hashes.setdefault(path.name, fingerprint) == fingerprint
    return runpy.run_path(str(path))


def closed(endpoints, denominator=TICKS):
    a, b = endpoints
    return (arb(a)/denominator).union(arb(b)/denominator)


def strength_ball(interval):
    a, b = (arb(v) for v in interval)
    return a.union(b)


def make_cover(outer, spectral, free, refined, light, homotopy, ckm, interval):
    class StrengthCover(outer["Cover"]):
        def __init__(self):
            self.strength = strength_ball(interval)
            self.minimum_inverse = None
            self.tube_evidence = []
            super().__init__(free, refined, spectral, light)

        def feedback(self, target, reference, box, rows):
            self.stats["feedback_tubes"] += 1
            normalized, signed, lower = homotopy["normalized_feedback"](
                self.flow, light, target, reference, box, rows, self.strength,
            )
            self.minimum_inverse = (lower if self.minimum_inverse is None
                                    else min(lower, self.minimum_inverse))
            correction = [self.strength*v for v in normalized]
            projection = [self.strength*v for v in signed]
            self.tube_evidence.append({"box_e12": homotopy["bounds"](box),
                                       "normalized_e12": homotopy["bounds"](signed),
                                       "scaled_e12": homotopy["bounds"](projection),
                                       "minimum_inverse_alpha_lower_e12": lower})
            return correction, projection

    cover = StrengthCover()
    homotopy["check_inputs"](cover.flow, light, ckm)
    return cover


def global_cover(args, hashes):
    outer = load("light-yukawa-global-cover", hashes)
    spectral = load("free-torus-newton-cover", hashes)
    with patch.object(runpy, "run_path", spectral["source_loader"](hashes)):
        free, refined, light, homotopy, flavour = [
            load(name, hashes) for name in (
                "free-reference-chiral-gauge", "refined-340-gauge",
                "light-yukawa-magnetic-targets", "light-yukawa-full-magnetic-rectangles",
                "flavour-symmetry-gap",
            )
        ]
        assert outer["FEEDBACK_STEPS"] == homotopy["STEPS"] == 512
        results = []
        endpoints = [str(Fraction(i,args.strength_parts)) for i in range(args.strength_parts+1)]
        assert endpoints[0] == "0" and endpoints[-1] == "1"
        for interval in zip(endpoints, endpoints[1:]):
            cover = make_cover(outer, spectral, free, refined, light, homotopy, flavour["ckm"],
                               interval)
            result = outer["report"](cover, Namespace(
                strip_width=16, target_width=8, target_budget=args.target_budget,
                reference_width=256, reference_budget=args.reference_budget,
            ))
            result.update(strength=list(interval), feedback_tubes=cover.tube_evidence,
                          minimum_inverse_alpha_lower_e12=cover.minimum_inverse)
            results.append(result)
            print(f"strength {interval}: {len(result['target_partition']['remaining'])} target "
                  f"boxes, area {result['target_area_upper']}", flush=True)
    # Use integer interiors for area and fine-grid lookup. The source
    # partitions are closed, so every boundary has an adjacent retained or
    # independently excluded closed box.
    cells = set()
    strength_pair_area = Fraction(0)
    for result in results:
        a, b = map(Fraction, result["strength"])
        strength_pair_area += (b-a)*Fraction(result["pair_area_upper"])
        for i,j,w in result["target_partition"]["remaining"]:
            cells.update((u,v) for u in range(i,i+w,8) for v in range(j,j+w,8))
    return {"schema": "ch39-all-strength-feedback-cover-v1",
            "target_area_upper_all_strengths": str(Fraction(2*64*len(cells),GRID**2)),
            "angle_pair_strength_measure_upper": str(strength_pair_area),
            "angle_pair_area_upper_uniform_in_strength":
                str(max(Fraction(row["pair_area_upper"]) for row in results)),
            "slabs": results}


def audit_slabs(data, partition):
    """Check the exact strength and angular partitions before the census."""
    assert data["schema"] == "ch39-all-strength-feedback-cover-v1"
    periods = Fraction(0)
    slab_tables = []
    for slab in data["slabs"]:
        a,b = map(Fraction, slab["strength"])
        assert a == periods and a < b <= 1
        periods = b
        assert slab["grid"] == GRID and slab["minimum_inverse_alpha_lower_e12"] > 3*TICKS
        targets, pairs = slab["target_partition"], slab["pair_partition"]
        excluded = [*(row["target"] for row in targets["strip_excluded"]),
                    *targets["newton_excluded"]]
        retained = defaultdict(list)
        reference_excluded = defaultdict(list)
        for tile, ref in pairs["reference_excluded"]:
            reference_excluded[tuple(tile)].append(tuple(ref))
        for row in pairs["remaining"]:
            retained[tuple(row["target"])].append(row)
        assert set(retained) == set(map(tuple,targets["remaining"]))
        exhausted = set(map(tuple,targets["reference_exhausted"]))
        assert not exhausted.intersection(retained)
        assert set(reference_excluded) <= set(retained)|exhausted
        angular = [*excluded, *retained, *exhausted]
        for root in ((0,0,512),(0,512,512)):
            partition([t for t in angular if root[1] <= t[1] < root[1]+root[2]], root)
        lookup = {}
        for tile in set(retained)|exhausted:
            partition([*reference_excluded[tile],
                       *(row["reference"] for row in retained.get(tile, []))], REF)
            if tile not in retained:
                continue
            i,j,w = tile
            for u in range(i,i+w,8):
                for v in range(j,j+w,8):
                    key = (u//8,v//8)
                    assert key not in lookup
                    lookup[key] = (tile, retained[tile])
        slab_tables.append((slab, lookup, reference_excluded))
    assert periods == 1
    return slab_tables


def phase_cells(zeros, codes):
    floors = zeros["integer_slope_floors"]()
    slopes = zeros["arb_slopes"]()
    assert floors == [5196497859748491246312295324,5898555020299856066413017401]
    assert all(arb(f)/2**96 < s < arb(f+1)/2**96 for f,s in zip(floors,slopes,strict=True))
    denominator = 2**177
    margin = denominator
    positions = []
    for code in codes:
        point = []
        for floor in floors:
            lo = (2*code-1)*floor*FINE
            hi = (2*code+1)*(floor+1)*FINE
            cell, offset = divmod(lo, denominator)
            gap = min(offset, (cell+1)*denominator-hi)
            assert gap > 0, (code, cell, gap)
            point.append(cell % FINE)
            margin = min(margin,gap)
        positions.append(point)
    return positions, slopes, margin*TICKS//denominator


def contains_cell(i, j, boxes):
    return any(a <= i < b and c <= j < d for a,b,c,d in boxes)


def gauge_candidates(i, j, slabs):
    return [k for k, (_,lookup,_) in enumerate(slabs) if (i//256,j//256) in lookup]


class PointSetup:
    """Original point spectra and companion sensitivity, with normalized feedback."""

    def __init__(self, outer, hashes):
        self.global_source = outer
        self.replay = load("real-zero-full-feedback", hashes)
        self.spectral = load("free-torus-newton-cover", hashes)
        load("newton-remainder-reference", hashes)
        with patch.object(runpy, "run_path", self.spectral["source_loader"](hashes)):
            self.free, self.refined, self.light, self.homotopy = [
                load(name, hashes) for name in (
                    "free-reference-chiral-gauge", "refined-340-gauge",
                    "light-yukawa-magnetic-targets", "light-yukawa-full-magnetic-rectangles",
                )
            ]
            self.flow = self.spectral["flow_with_sensitivities"](self.refined, self.free)
            self.model = self.free["same"]["load_model"]()
            self.tower = self.free["tower"]
            self.bounds = self.tower["rank_bounds"](self.model)
        ctx.prec = 160
        self.all_logs = self.light["bands_as_logs"](self.bounds, self.free["CHARGES"])
        self.target_bands, self.projection = self.spectral["spectral_tools"](
            self.free, self.model, self.bounds, self.flow.weights,
        )
        self.normalization = [9*arb(32).log()*sum(row) for row in self.flow.weights]
        self.blocks = []
        for q in self.bounds:
            fixed, moving = self.tower["fixed_and_moving"](self.model, q)
            for i, j, _, _ in moving:
                fixed[i,i] += 1
                fixed[j,j] += 1
            self.blocks.append((q, fixed, moving))

    def target(self, turns, *, eigenvalues, weights=None):
        return self.replay["Direct"].target(self,turns,eigenvalues=eigenvalues,weights=weights)

def point_angles(zeros, slopes, codes, number, i, j, flip):
    height = zeros["height_ball"](codes[number-1])
    absolute = [s*height for s in slopes]
    turns = [t-t.floor().unique_fmpz() for t in absolute]
    for t, cell in zip(turns,(i,j),strict=True):
        assert arb(cell)/FINE < t < arb(cell+1)/FINE
    return [-t for t in turns] if flip else turns


def separation(box,image):
    return [max(a-d,c-b) for (a,b),(c,d) in zip(box,image,strict=True)]


def archived_point_exclusions(path, joint):
    raw = joint["pinned"](path, COARSE_SHA)
    *records, summary = map(json.loads,raw.splitlines())
    excluded, remaining = map(set,(summary["excluded"],summary["remaining"]))
    numbers = {row["n"] for row in records}
    assert len(records) == len(numbers) == summary["covered"] == 287
    assert numbers == excluded|remaining and not excluded&remaining and len(excluded) == 278
    window = [[-450000000128,-399999999871],[27631021107161,29933606217690]]
    terminal_gaps = {}
    for row in records:
        chain = row["steps"]
        assert 0 < len(chain) <= 4 and chain[0]["parameter_box_e12"] == window
        for j, proof in enumerate(chain):
            assert proof["minimum_inverse_alpha_lower_e12"] > 3*TICKS
            actual = proof["all_strengths_image_e12"]
            box = proof["parameter_box_e12"]
            gaps = separation(box,actual)
            if j+1 < len(chain):
                assert max(gaps) <= 0
                next_box = chain[j+1]["parameter_box_e12"]
                # Arb intersections are outward balls. Independently rounded
                # summaries of the parent and child may differ by a few ticks.
                assert all(a-10000 <= max(x,u) <= min(y,v) <= b+10000
                           for (a,b),(x,y),(u,v) in zip(next_box,box,actual,strict=True))
            elif row["n"] in excluded:
                gap = gaps[row["axis"]]
                assert gap > 0 and row["gap"] >= gap
                terminal_gaps[row["n"]] = gap
            else:
                assert max(gaps) <= 0 and "undecided" in row
    return terminal_gaps


def run_points(args,hashes,outer,rows,pending,slabs,zeros,codes,slopes,joint):
    reuse = archived_point_exclusions(args.point_archive,joint) if args.point_archive else {}
    if not pending:
        return [], {}
    setup = PointSetup(outer,hashes)
    deep = load("real-zero-all-strengths",hashes)
    setup.feedback = tuple(setup.refined["hull"](
        closed(slab["common_projected_feedback_e12"][axis]) for slab,_,_ in slabs
    ) for axis in range(2))
    setup.support = setup.flow.reference_support(setup.model,setup.bounds)
    search = deep["Search"](setup,setup.replay,setup.homotopy)
    scanner = scanner_data = None
    remainder = []
    reused = {}
    whole = strength_ball(["0","1"])
    for number,_,_,flip,_ in pending:
        row = rows[number-1]
        if number in reuse:
            row[3] = "fixed_point_gauge_archive"
            reused[number] = reuse[number]
            continue
        turns = point_angles(zeros,slopes,codes,number,row[1],row[2],flip)
        magnetic = None
        if row[4] is None and args.fresh_magnetic:
            if scanner is None:
                sys.path.insert(0,str(ROOT))
                scanner = load("free-reference-candidate-magnetic-index",hashes)
                ctx.prec = 128
                scanner_data = scanner["prepare"]()
                ctx.prec = 160
            magnetic = scanner["certify"](scanner_data,[2*arb.pi()*t for t in turns])
            if magnetic["status"] == "invertible":
                row[4] = magnetic["I"]
                if row[4] != 3:
                    row[3] = "fresh_point_magnetic"
                    print(joint["encode"]({"number":number,"status":row[3],"magnetic":magnetic}),
                          flush=True)
                    continue
                row[3] = "candidate_index_three"
        target, score = setup.target(turns,eigenvalues=True,weights=search.pure.flow.weights)
        box = search.coarse_flow.window
        coarse = []
        for _ in range(6):
            _, proof = setup.homotopy["parameter_image"](
                search.coarse_flow,setup.refined,setup.light,target,setup.all_logs,
                setup.support,box,whole,
            )
            coarse.append(proof)
            current = proof["parameter_box_e12"]
            image = proof["all_strengths_image_e12"]
            gaps = separation(current,image)
            if max(gaps) > 0:
                row[3] = "fresh_point_gauge_coarse"
                break
            box = tuple(closed([max(a,c),min(b,d)]) for (a,b),(c,d) in
                        zip(current,image,strict=True))
        record = {"number":number,"magnetic":magnetic,"coarse":coarse}
        if row[3] != "fresh_point_gauge_coarse":
            tree = search.run(target,score,args.point_min_width,args.strength_min_width)
            audit = deep["audit"](tree,search.window,search.pure.split)
            record.update(tree=tree,audit=audit)
            if audit["unresolved"]:
                left = [[tree[k]["reference"],tree[k]["strength"],tree[k]["remaining_e12"]]
                        for k in audit["unresolved"]]
                remainder.append([number,row[4],left])
            else:
                row[3] = "fresh_point_gauge_closed_tree"
        record["status"] = row[3]
        print(joint["encode"](record),flush=True)
    return remainder, reused


def census(args, hashes):
    outer = load("light-yukawa-global-cover", hashes)
    joint = load("light-feedback-joint-cover", hashes)
    raw = args.cover.read_bytes()
    assert sha256(raw).hexdigest() == args.cover_sha256
    data = json.loads(raw.splitlines()[-1])
    slabs = audit_slabs(data, outer["partition_units"])
    zeros, codes = joint["read_heights"](args.extension)
    assert len(codes) == COUNT
    positions, slopes, margin = phase_cells(zeros, codes)
    old, magnetic = joint["old_and_magnetic"](args.magnetic)
    six = sorted(joint["six_rectangles"](args.six_feedback,magnetic[3]))
    refined = joint["refined_magnetic"](args.magnetic_refined)
    point = args.magnetic_points
    deep = load("real-zero-all-strengths", hashes)
    table, directory = deep["magnetic_inputs"](point, args.magnetic_table)
    indices, report, shards = joint["point_indices"](point/"candidates.json", table, directory)
    symmetric_six = set(six)
    assert {joint["reflect"](box) for box in six} == symmetric_six
    keys = {key for _,lookup,_ in slabs for key in lookup}
    keys |= {(127-i,127-j) for i,j in keys}
    groups = [("magnetic_zero", old | magnetic[0]),
              ("magnetic_two", magnetic[2] | refined), ("six_feedback", six)]
    masks = [(name,joint["masks_for_targets"](keys, boxes)) for name,boxes in groups]
    remaining_fine_cells = sum(
        256 - (zero | two | six_box).bit_count()
        for key in keys
        for zero, two, six_box in zip(*(field[key] for _, field in masks), strict=True)
    )
    rows, pending = [], []
    for number, (i,j) in enumerate(positions,1):
        flip = i >= FINE//2
        u,v = (FINE-1-i,FINE-1-j) if flip else (i,j)
        active = gauge_candidates(u,v,slabs)
        index = indices.get(number)
        if contains_cell(i,j,six):
            assert index in (None,3)
            index = 3
        if not active:
            label = "global_gauge"
        else:
            key, offset, bit = (i//256,j//256), i%256, 1<<(j%256)
            label = next((name for name,field in masks if field[key][offset]&bit), None)
            if label == "magnetic_two":
                # An independent full-kernel Arb certificate covers this actual height.
                assert indices.get(number) == 2, number
            if label is None and index is not None and index != 3:
                label = "point_magnetic"
            if label is None:
                label = "candidate_index_three" if index == 3 else "candidate_index_unknown"
                pending.append((number,u,v,flip,active))
        rows.append([number,i,j,label,index,active])
    assert len(rows) == COUNT
    counts = Counter(row[3] for row in rows)
    result = {
        "schema": "ch39-all-strength-feedback-census-v1",
        "cover_raw_sha256": args.cover_sha256, "strength_slabs": [s["strength"] for s,_,_ in slabs],
        "joint_target_fine_cells": remaining_fine_cells,
        "joint_target_area_upper": str(Fraction(remaining_fine_cells, FINE**2)),
        "closed_fine_grid": FINE, "min_grid_distance_lower_e12": margin,
        "height_codes_sha256": sha256(b"".join(v.to_bytes(12,"big") for v in codes)).hexdigest(),
        "input_raw_sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in (
            args.extension, args.magnetic, args.six_feedback, args.magnetic_refined,
            point/"candidates.json", table)},
        "point_magnetic_rows_sha256": report["rows_sha256"], "point_shards_sha256": shards,
        "initial_counts": dict(counts), "rows": rows, "rows_sha256": joint["digest"](rows),
        "pending": pending, "pending_sha256": joint["digest"](pending),
        "known_index_three_global_candidates": sum(
            row[4] == 3 and bool(row[5]) for row in rows),
    }
    print("census", json.dumps(dict(counts),sort_keys=True), flush=True)
    if args.points:
        result["initial_rows_sha256"] = result["rows_sha256"]
        remainder, reused = run_points(args,hashes,outer,rows,pending,slabs,zeros,codes,slopes,joint)
        by_class = defaultdict(list)
        for number, _, _, label, _, _ in rows:
            by_class[label].append(number)
        result.update(class_numbers_sha256={k: joint["digest"](ids) for k, ids in by_class.items()},
                      rows_sha256=joint["digest"](rows),
                      final_counts=dict(Counter(row[3] for row in rows)),
                      remaining=remainder, remaining_sha256=joint["digest"](remainder),
                      archived_point_exclusions={str(n):gap for n,gap in reused.items()},
                      point_archive_sha256=COARSE_SHA if args.point_archive else None,
                      scope="closed strengths, both angle coordinates, original closed parameter window",
                      point_budgets={"min_reference_width":args.point_min_width,
                                     "min_strength_width_per_64":args.strength_min_width})
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="mode", required=True)
    global_parser = subs.add_parser("cover")
    global_parser.add_argument("--target-budget", type=int, default=1664)
    global_parser.add_argument("--reference-budget", type=int, default=192)
    global_parser.add_argument("--strength-parts", type=int, default=1)
    census_parser = subs.add_parser("census")
    census_parser.add_argument("cover", type=Path)
    census_parser.add_argument("cover_sha256")
    census_parser.add_argument("--extension", type=Path, required=True)
    census_parser.add_argument("--magnetic", type=Path, required=True)
    census_parser.add_argument("--six-feedback", type=Path, required=True)
    census_parser.add_argument("--magnetic-refined", type=Path, required=True)
    census_parser.add_argument("--magnetic-points", type=Path, required=True)
    census_parser.add_argument("--magnetic-table", type=Path)
    census_parser.add_argument("--points", action="store_true")
    census_parser.add_argument("--point-min-width", type=int, choices=(1,2,4,8,16,32,64), default=8)
    census_parser.add_argument("--strength-min-width", type=int, choices=(1,2,4,8,16,32,64), default=4)
    census_parser.add_argument("--point-archive", type=Path)
    census_parser.add_argument("--fresh-magnetic", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("assertions must be enabled")
    if args.mode == "cover" and (
        args.strength_parts < 1 or min(args.target_budget,args.reference_budget) < 0
    ):
        parser.error("require positive strength parts and nonnegative budgets")
    ctx.prec, ctx.threads = 160, 1
    hashes = {}
    result = (global_cover if args.mode == "cover" else census)(args, hashes)
    result["source_sha256"] = dict(sorted(hashes.items()))
    print(json.dumps(result,sort_keys=True,separators=(",",":"),allow_nan=False),flush=True)


if __name__ == "__main__":
    main()
