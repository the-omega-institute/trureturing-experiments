"""Join the endpoint and full-strength certificates for 77,152 actual zeros."""

from argparse import ArgumentParser, Namespace
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys


ROOT = Path(__file__).resolve().parent
ENDPOINT = (
    ("direct-depth1.jsonl", "e9b2ffc1a7d72a9571a1b5dcc9d695348c72f9c1af3a950fa6d7a5a19aa1bce0"),
    ("refine-width8.jsonl", "7a7d57a5cc3c85fce509dea25d47a94eceb34d9bff6b70bedda7b136021a9610"),
    ("refine-width1.jsonl", "3d403049c68f4db5cadc3f85fa2ce29f84c2f106890671af00e5d53ea6703931"),
)
COVER_SHA = "b1c27ece9fad151e1bdfe71785e17838d16aa15542c6b7d114ca99fddd7a1bf9"
NINE_SHA = "d7bebff693031dd0191546af5953d239a0b7a0bfa58d10314450b49604bafb93"
CENSUS_SHA = "b67b95f9ede01e8c9a0f2efdcbef01507319452346391bc415990bf187738bc2"
SOURCE_SHA = "1df43f3fca678b9ffd8c759ab4f243682af682008c62b1f3089f251c3016f18a"
REF, COUNT = (0, 0, 1024), 77152


def records(path, expected):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == expected, path
    # The three endpoint runs include text diagnostics from the spectral loader.
    return [json.loads(line) for line in raw.splitlines() if line.startswith(b"{")]


def tile_contains(outer, inner):
    x, y, width = outer
    i, j, size = inner
    return x <= i and i + size <= x + width and y <= j and j + size <= y + width


def endpoint_audit(directory, partition, separation, digest):
    stages = [records(directory / filename, checksum) for filename, checksum in ENDPOINT]
    complete = [stage[-1] for stage in stages]
    points = {row["number"]: row for row in stages[0] if "number" in row}
    initial = next(row["pending"] for row in stages[0] if row.get("stage") == "point_strips_complete")
    for stage in stages:
        assert stage[0]["strength"] == 1 and stage[0]["samples"] == COUNT
    for terminal, remaining in zip(complete, (41, 1, 0), strict=True):
        assert terminal["stage"] == "complete" and len(terminal["remaining"]) == remaining
        assert [row[0] for row in terminal["rows"]] == list(range(1, COUNT+1))
        for key in ("rows", "remaining"):
            assert digest(terminal[key]) == terminal[f"{key}_sha256"]
    assert complete[-1]["rows_sha256"] == "61c6a52b1e56a043e0358f25c18a0ffb5395b9b7574d82e7c7a91a557f3467ec"
    assert len(initial) == len(set(initial)) == 289
    direct_gaps = []
    for number in initial:
        point = points[number]
        if point["status"] == "fresh_point_magnetic":
            continue
        excluded = list(point["prior_feedback_excluded"])
        for tile, steps in point["trace"]:
            if steps and "separation" in steps[-1]:
                proof = steps[-1]
                gap = separation(proof["input_e12"], proof["image_e12"])
                assert gap and gap[0] == proof["separation"][0]
                excluded.append(tile)
                direct_gaps.append(gap[1])
        partition([*excluded, *(tile for tile, _ in point["remaining"])], REF)
    refined_gaps = []
    for stage_index in (1, 2):
        stage = stages[stage_index]
        summaries = {row["number"]: row for row in stage if "number" in row}
        incoming = dict(complete[stage_index-1]["remaining"])
        assert set(summaries) == set(incoming)
        entry = next(row for row in stage if row.get("stage") == "refinement")
        assert entry["prior_sha256"] == ENDPOINT[stage_index-1][1]
        gaps = []
        for number, row in summaries.items():
            assert row["initial"] == incoming[number]
            region = [tile for tile, _ in row["remaining"]]
            for tile, proof in row["trace"]:
                axis = proof["axis"]
                if "residual_e12" in proof:
                    lower, upper = proof["residual_e12"]
                    gap = max(lower, -upper)
                else:
                    lower, upper = proof["box_e12"][axis]
                    image_lower, image_upper = proof["image_e12"][axis]
                    gap = max(lower-image_upper, image_lower-upper)
                assert gap > 0
                gaps.append(gap)
                region.append(tile)
            for tile, _ in row["initial"]:
                partition([leaf for leaf in region if tile_contains(tile, leaf)], tile)
        refined_gaps.append(gaps)
    # Count direct proof leaves separately from the 246 targets decided here.
    endpoint_rows = complete[-1]["rows"]
    return endpoint_rows, points, {
        "remaining": [287, 41, 1, 0],
        "strict_leaf_counts": [len(direct_gaps), *(len(g) for g in refined_gaps)],
        "min_strict_separation_e12": [min(direct_gaps), *(min(g) for g in refined_gaps)],
        "rows_sha256": complete[-1]["rows_sha256"],
    }


def nine_audit(path, deep, split):
    header, *claims, terminal = records(path, NINE_SHA)
    assert header["stage"] == "input" and terminal["stage"] == "complete"
    assert header["strength_denominator"] == 64 and header["reference_denominator"] == REF[2]
    assert header["coarse_sha256"] == deep["COARSE_SHA"]
    assert not terminal["unresolved"]
    numbers = set()
    minimum = []
    for claim, summary in zip(claims, terminal["targets"], strict=True):
        assert claim["stage"] == "target" and claim["magnetic"]["I"] == 3
        assert claim["summary"] == summary
        certificate = deep["audit"](claim["tree"], header["parameter_window_e12"], split)
        assert not certificate["unresolved"]
        for endpoint in ("t0_excluded", "t1_excluded"):
            assert certificate["boundary_face_area_units"][endpoint] == REF[2]**2
        assert all(summary[key] == value for key, value in certificate.items())
        numbers.add(summary["number"])
        minimum.append(certificate["minimum_terminal_gap_e12"])
    assert len(claims) == len(numbers) == 9 and numbers == set(deep["NUMBERS"])
    return numbers, min(minimum)


def cover_four_tiles(groups, slab, endpoint_cover, search):
    traces = []
    for tile, numbers in sorted(groups.items()):
        assert list(tile) in endpoint_cover["target_partition"]["newton_excluded"]
        old, = [row for row in endpoint_cover["target_trace"] if tuple(row["target"]) == tile]
        old_axis, old_gap = old["trace"][-1]["separation"]
        assert old_gap > 0
        row, = [row for row in slab["pair_partition"]["remaining"]
                if tuple(row["target"]) == tile]
        assert tuple(row["reference"]) == REF
        window = row["parameters_e12"]
        bands = search.pure.masses(tile)
        score = search.pure.projection.cell(*tile)
        reference = search.direct.all_logs
        context = search.context(bands, reference, search.balls(window), (0, 64),
                                 previous_feedback=search.pure.feedback)
        surviving, proof = search.check(REF, window, score, reference, context)
        assert surviving is None and proof["residual_gap"][1] > 0
        traces.append(dict(target=tile, numbers=numbers, old_image_gap_e12=[old_axis, old_gap],
                           parameter_box_e12=window, all_strengths_residual=proof))
    return traces


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--endpoint", type=Path, default=Path("."))
    parser.add_argument("--inputs", type=Path, default=Path("feedback-inputs"))
    parser.add_argument("--cover", type=Path, default=Path("cover.jsonl"))
    parser.add_argument("--nine", type=Path, default=Path("nine.jsonl"))
    parser.add_argument("--extension", type=Path)
    parser.add_argument("--magnetic-points", type=Path)
    parser.add_argument("--magnetic-table", type=Path)
    args = parser.parse_args()

    source = ROOT/"ch39-all-strength-feedback-cover.py"
    assert sha256(source.read_bytes()).hexdigest() == SOURCE_SHA
    strength = runpy.run_path(str(source))
    sources = {source.name: SOURCE_SHA}
    load = strength["load"]
    outer = load("light-yukawa-global-cover", sources)
    joint = load("light-feedback-joint-cover", sources)
    old = load("real-zero-full-feedback", sources)
    deep = load("real-zero-all-strengths", sources)
    homotopy = load("light-yukawa-full-magnetic-rectangles", sources)
    old["ctx"].prec, old["ctx"].threads = 160, 1
    endpoint_rows, points, endpoint_summary = endpoint_audit(
        args.endpoint, outer["partition_units"], deep["separation"], joint["digest"])
    fixed_287 = {n for n, _, _, label in endpoint_rows
                 if label in {"point_feedback_newton", "point_feedback_refined"}}
    assert len(fixed_287) == 287

    coarse_path = args.inputs/"finite-287-all-strengths.jsonl"
    coarse = strength["archived_point_exclusions"](coarse_path, joint)
    nine, nine_gap = nine_audit(args.nine, deep, outer["split"])
    assert not (set(coarse) & nine)
    assert (set(coarse) | nine) == fixed_287

    cover, = records(args.cover, COVER_SHA)
    slab, = cover["slabs"]
    assert slab["strength"] == ["0", "1"]
    with redirect_stdout(sys.stderr):
        census = strength["census"](Namespace(
            cover=args.cover, cover_sha256=COVER_SHA, extension=args.extension or args.inputs/"extension.u96be",
            magnetic=args.inputs/"magnetic-refined-torus-cover.out",
            six_feedback=args.inputs/"light-feedback-area-six.out",
            magnetic_refined=args.inputs/"magnetic-independent-depth3.out",
            magnetic_points=args.magnetic_points or args.inputs, magnetic_table=args.magnetic_table,
            points=False), sources)
    assert census["rows_sha256"] == CENSUS_SHA
    assert all(a[:3] == b[:3] for a, b in zip(census["rows"], endpoint_rows, strict=True))
    pending = {row[0] for row in census["pending"]}
    assert len(pending) == 321 and fixed_287 <= pending

    magnetic_gaps, groups = {}, defaultdict(list)
    for n, i, j, flipped, slabs in census["pending"]:
        assert slabs == [0]
        if n in fixed_287:
            continue
        label = endpoint_rows[n-1][-1]
        if label == "fresh_point_magnetic":
            point = points[n]
            proof = point["magnetic"]
            assert point["fragment"] == [i, j] and proof["status"] == "invertible"
            assert proof["I"] == 0 and proof["negative"] == proof["positive"] == 518
            assert proof["wilson_ticks"] > 0 and proof["schur_ticks"] > 0
            magnetic_gaps[n] = proof["wilson_ticks"]
        else:
            assert label == "archived_full_feedback_cover" and census["rows"][n-1][4] == 3
            assert flipped == (endpoint_rows[n-1][1] >= 16384)
            tile = (i//256*8, j//256*8, 8)
            groups[tile].append(n)
    assert set(magnetic_gaps) == {15367, 59480}
    assert len(groups) == 4 and sum(map(len, groups.values())) == 32

    archive_path = args.inputs/"feedback-deep-1664.out"
    old["read_pinned"](archive_path, old["INPUTS"][archive_path.name])
    endpoint_cover, _ = joint["read_global"](archive_path)
    assert slab["projection_rows"] == endpoint_cover["projection_rows"]
    with redirect_stdout(sys.stderr):
        direct = old["Direct"](joint, endpoint_cover)
        direct.feedback = tuple(old["closed"](*v) for v in slab["common_projected_feedback_e12"])
        search = deep["Search"](direct, old, homotopy)
        four = cover_four_tiles(groups, slab, endpoint_cover, search)
    classes = {}
    for label, subset in (
        ("all_strength_initial_screen", set(range(1, COUNT+1))-pending),
        ("archived_all_strength_coarse", set(coarse)), ("archived_all_strength_nine", nine),
        ("strength_independent_wilson", set(magnetic_gaps)),
        ("four_all_strength_target_tiles", {n for group in groups.values() for n in group}),
    ):
        assert not classes.keys() & subset
        classes.update(dict.fromkeys(subset, label))
    assert set(classes) == set(range(1, COUNT+1))
    sources.update(endpoint_cover["source_sha256"])
    sources[Path(__file__).name] = sha256(Path(__file__).read_bytes()).hexdigest()
    result = {
        "strength": ["0", "1"],
        "parameter_window": ["[-9/20,-2/5]", "[12*log(10),13*log(10)]"],
        "reference": "entire two-angle torus",
        "scope": "first 77152 actual positive zeros counted by the archived index",
        "counts": dict(Counter(classes.values())),
        "unresolved": [],
        "endpoint_4275af49": endpoint_summary,
        "census_rows_sha256": census["rows_sha256"],
        "final_labels_sha256": joint["digest"](sorted(classes.items())),
        "input_sha256": {**dict(ENDPOINT), args.cover.name: COVER_SHA, args.nine.name: NINE_SHA,
                         archive_path.name: old["INPUTS"][archive_path.name],
                         coarse_path.name: deep["COARSE_SHA"], **census["input_raw_sha256"]},
        "point_magnetic_rows_sha256": census["point_magnetic_rows_sha256"],
        "min_archived_coarse_image_gap_e12": min(coarse.values()),
        "min_archived_nine_leaf_gap_e12": nine_gap,
        "wilson_gap_lower_e12": magnetic_gaps,
        "common_scaled_yukawa_projection_e12": slab["common_projected_feedback_e12"],
        "inverse_coupling_floor_e12": slab["minimum_inverse_alpha_lower_e12"],
        "four_target_tiles": four,
        "source_sha256": sources,
    }
    print(joint["encode"](result))


if __name__ == "__main__":
    main()
