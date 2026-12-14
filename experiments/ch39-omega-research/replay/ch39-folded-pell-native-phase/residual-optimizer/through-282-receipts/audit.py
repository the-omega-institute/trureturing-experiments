"""Independently enclose the rooted 281 and 282 cylinders and audit the original."""

from collections import Counter, defaultdict, deque
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
import json
from math import ceil, comb, floor
from pathlib import Path
from runpy import run_path
import sys

TARGET = Path(__file__).resolve().parent
BASE = TARGET.parents[1]
R583_BATCH = BASE / "sshx-r583-capped-exclusion-and-rooted-frontier.UFSEfunV"
R583 = R583_BATCH / "rooted-281-282-analysis"
R582 = BASE / "sshx-r582-sextic-and-degree-drops.2k1l6016/rooted-279-280-analysis"
ORIGINAL = R583 / "rooted-281-282.json"
PREVIOUS = R582 / "rooted-279-280.json"
PRIOR_CODE = R583_BATCH / "rooted-279-280-independent/audit.py"
ATTEMPT = R583_BATCH / "native-run-root/6b201f39c3bb3aeeaddfb85c/attempt-1"
DEPTHS = (281, 282)
LIMIT = Q(196, 25)
REPORT = 10**18
MIRROR = str.maketrans("12", "21")
LETTERS = "123"

PINS = {
    TARGET.parent / "goal.json": "946851607e00e593386c4c53c282baf95eadea2ef0123ff64ce6e09f8b8e5086",
    TARGET / "brief.md": "8ef659151e580c6d96f6c0104eb4f4ab71dc0070f9a16f9f0111ddc7b641bec9",
    ORIGINAL: "3afe5e8158503328b800e4360c3b7313bc1b8681e59971eeb3c2c0620e8560c2",
    R583 / "replay_rooted_281_282.py": "9f25d50588974e99127ed93fe51c82335a4708923f2387530e00324b0c2f029d",
    R583 / "ROOTED-BOUNDARY.md": "9708133a5915e139a122ad85148d1ec3db6c0038ebd791e48b2d892078bf9dd4",
    R583 / "verification.json": "2c146a84ffc50ef41793cf09534231335510663dbaf0d8ddd2cf1a90c4f1a40d",
    R583 / "gate-binding.stdout": "6f8636da86f00837efe1cfb889f5a82000249f3de0acaa7e979ef031f2d22863",
    PREVIOUS: "508587234b72c55aff237b5cace2866a5499fa6b108be7a62b4c9327cd9013fa",
    R582 / "replay_rooted_279_280.py": "38967d1364ba02f3c4e8105d3cc2591bf0a93fa105f85db5df7ec0122c3d445f",
    R582 / "verify_gate_binding.py": "956c22fe7ea28c16b66c1b5b636485986178bc68d69e11cda75f94fa1a66dbba",
    PRIOR_CODE: "e763a3eb5b474bf7bc407cb1e4c2c7991279b1458b8ed659ec7ef32008bb1b54",
    R583_BATCH / "batch-report.json": "835d6a36cc5227f3aa5d4110b4f481f4dc7ffda4347cbb7b988cf4e910bb8714",
    ATTEMPT / "result.json": "0d40f7e2fd108ae15548e9e67bf3c49661fe634394b0a8051a9e0e3418422cdd",
    ATTEMPT / "status.json": "b3e99c0820a71a71a23a4095925d5c0de8ddc62081ce71993e170a877da79d7b",
    ATTEMPT / "carrier.exit": "9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa",
    ATTEMPT / "completion.sentinel": "37a40f08d8548dba289b9b0bb35bcf63b359f6d37ee86044ebc6b6da080b9ec1",
}


def read_json(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_provenance(original):
    pins = {Path(path): sha for path, sha in original["original_pins"].items()}
    for path, sha in (PINS | pins).items():
        assert digest(path) == sha, path
        assert path not in PINS or PINS[path] == sha
    status = read_json(ATTEMPT / "status.json")
    conclusion = read_json(ATTEMPT / "result.json")["conclusion"]
    batch = read_json(R583_BATCH / "batch-report.json")
    assert (status["status"], status["stage"], status["carrier_exit"]) == ("COMPLETE", "thinking", 0)
    assert status["verdict"] == conclusion["verdict"] == "propose"
    assert (ATTEMPT / "carrier.exit").read_bytes() == b"0\n"
    assert (ATTEMPT / "completion.sentinel").read_bytes() == b"complete\n"
    worker, = (w for w in batch["workers"] if w["status_ref"] == str(ATTEMPT / "status.json"))
    assert batch["all_workers_waited"] and not batch["interrupted"]
    assert worker["runner_exit_code"] == 0 and worker["receipt_error"] is None
    assert conclusion["depth_totals"] == original["depth_totals"]
    assert conclusion["unresolved_classes"] == original["unresolved_classes"] == []
    for artifact in conclusion["verification"]["artifacts"].values():
        path = Path(artifact["path"])
        assert PINS[path] == artifact["sha256"] and path.stat().st_size == artifact["bytes"]

    replays = {}
    for name, flags, code, archive, stdout_suffix in (
        ("r583-replay", "-IBS", R583 / "replay_rooted_281_282.py", ORIGINAL, ".stdout.json"),
        ("r582-replay", "-IBS", R582 / "replay_rooted_279_280.py", PREVIOUS, ".stdout.json"),
        ("gate-binding", "-BS", R582 / "verify_gate_binding.py", R583 / "gate-binding.stdout", ".stdout"),
    ):
        stdout, stderr, exit_code = (TARGET / (name + suffix) for suffix in (stdout_suffix, ".stderr", ".exit"))
        assert stdout.read_bytes() == archive.read_bytes()
        assert exit_code.read_bytes() == b"0\n" and not stderr.read_bytes()
        replays[name] = {
            "argv": ["python3", flags, str(code)], "cwd": str(TARGET), "exit": 0,
            "byte_identical_to": str(archive),
            "artifacts_sha256": {str(path): digest(path) for path in (stdout, stderr, exit_code)},
        }
    return PINS | pins, replays


def score_upper(box):
    ratio, purity, minor, _ = box
    nearest = min(max(Q(1), ratio[0]), ratio[1])
    return max(Q(4), 4*purity[1]*(1+nearest)**2/((1+nearest**2)*(1+minor[0])**2))


def window_gaps(ratio, windows, k):
    gaps = [ratio[0]-hi if k <= 8 else lo-ratio[1] for lo, hi in windows]
    assert all(gap > 0 for gap in gaps), (k, ratio)
    return gaps


def exact_strings(box):
    return [[str(lo), str(hi)] for lo, hi in box]


def check_archived_bounds(original, groups, windows):
    grid = int(original["arithmetic_grid"])
    assert original["report_grid"] == REPORT
    refinements = []
    for depth, group in groups.items():
        totals = original["depth_totals"][str(depth)]
        method_rows = [[], []]
        for k, record in enumerate(group["classes"]):
            primary_box = [tuple(Q(int(v), grid) for v in pair)
                           for pair in record["terminal_box_exact_grid_numerators"]]
            alternate = record["rational_endpoint_cross_check"]
            alternate_box = [tuple(map(Q, pair)) for pair in alternate["terminal_box_exact"]]
            for index, (row, box) in enumerate(((record, primary_box), (alternate, alternate_box))):
                ratio, deficit, minor, skew = box
                assert row["ratio_bounds"] == [str(floor(ratio[0]*REPORT)), str(ceil(ratio[1]*REPORT))]
                gaps = window_gaps(ratio, windows, k)
                assert [row["J_plus_gap_lower"], row["R571_window_gap_lower"]] == [
                    str(floor(gap*REPORT)) for gap in gaps
                ]
                coarse = score_upper((ratio, (1-deficit[1], 1-deficit[0]), minor, skew))
                assert row["coarse_H_upper"] == str(ceil(coarse*REPORT))
                refinement = row["terminal_ratio_refinement"]
                assert (refinement is not None) == (depth == 281 and k == 8) == (coarse >= LIMIT)
                upper = coarse
                if refinement:
                    edges = list(map(Q, refinement["exact_closed_bin_edges"]))
                    bounds = list(map(Q, refinement["exact_bin_H_upper"]))
                    assert edges == [ratio[0]+(ratio[1]-ratio[0])*Q(j, 4) for j in range(5)]
                    assert len(bounds) == 4
                    assert refinement["bin_H_upper"] == [str(ceil(bound*REPORT)) for bound in bounds]
                    assert all(bound < LIMIT for bound in bounds)
                    upper = min(coarse, max(bounds))
                    refinements.append({"depth": depth, "row_3_count": k, "method": index,
                                        "coarse_H_upper": row["coarse_H_upper"],
                                        "refinement": refinement})
                upper_grid = ceil(upper*REPORT)
                assert Q(upper_grid, REPORT) < LIMIT
                assert row["H_upper"] == str(upper_grid)
                if index == 0:
                    assert row["H_gap_lower"] == str(floor((LIMIT-Q(upper_grid, REPORT))*REPORT))
                    assert row["ratio_side"] == ("above" if k <= 8 else "below")
                method_rows[index].append(upper_grid)
        assert str(max(method_rows[0])) == totals["H_upper"]
        assert str(max(method_rows[1])) == totals["rational_endpoint_cross_check_H_upper"]
        for name in ("H_gap_lower", "J_plus_gap_lower", "R571_window_gap_lower"):
            assert str(min(int(row[name]) for row in group["classes"])) == totals[name]
    return refinements


def native_cover(native_path, endings, parity_tags, groups):
    api = run_path(str(native_path))
    with redirect_stdout(StringIO()) as source_checks:
        folded, pinch, gates, rows, reader, basis = api["native_experiment"]()
        api["check_recurrence"](pinch, basis)
        edges, pos, neg, forms = api["check_frames"](
            folded, pinch, tuple(gates.values()), rows, reader, basis)
        root = frozenset({folded["IDENTITY"]})
        api["check_quotient"](edges, root, pos, neg, forms)
    tags, successors, pending = {root: 0}, {}, deque([root])
    while pending:
        start = pending.popleft()
        targets = tuple(api["subset_successor"](edges, start, i) for i in range(3))
        successors[start] = targets
        for end, tag in zip(targets, api["TRANSITIONS"][tags[start]], strict=True):
            if end not in tags:
                tags[end] = tag
                pending.append(end)
            assert tags[end] == tag
    assert len(tags) == 24

    def follow(word, start):
        for row in word:
            start = successors[start][int(row)-1]
        return start

    layer = Counter({(0, "", root): 1})
    counts, records = {}, {}
    for n in range(1, 26):
        children = Counter()
        for (k, _, start), count in layer.items():
            for row, end in zip(LETTERS, successors[start], strict=True):
                children[k+(row == "3"), row, end] += count
        layer = children
        depth = n+257
        if depth not in DEPTHS:
            continue
        odd = depth % 2
        parity = "odd" if odd else "even"
        tag, opposite = (10, 9) if odd else (4, 14)
        assert tag in api["ACCEPTING"] and opposite not in api["ACCEPTING"]
        starts = {start for _, _, start in layer}
        prefix_tags = sorted({tags[start] for start in starts})
        assert prefix_tags == parity_tags[parity] == groups[depth]["reachable_prefix_tags"]
        per_class, by_tag = Counter(), defaultdict(Counter)
        for (k, row, start), count in layer.items():
            per_class[k, row] += count
            by_tag[k][str(tags[start])] += count
        for k, record in enumerate(groups[depth]["classes"]):
            expected = comb(n, k)*2**(n-k)
            assert k == record["row_3_count"]
            assert record["prefix_tag_counts_per_ending"] == by_tag[k]
            assert record["routes_per_ending"] == expected == sum(by_tag[k].values())
            assert record["routes"] == 2*expected
        assert sum(per_class.values()) == 3**n
        assert per_class[n, "3"] == 1
        assert per_class[0, "1"] == per_class[0, "2"] == 2**(n-1)
        ending_records = []
        for word, archived in zip(endings[depth], groups[depth]["native_frame_checks_per_ending"], strict=True):
            terminal, = {follow(word, start) for start in starts}
            wrong, = {follow(word.translate(MIRROR), start) for start in starts}
            assert tags[terminal] == tag and tags[wrong] == opposite
            assert (len(terminal), len(terminal & pos), len(terminal & neg)) == (96, 4, 4)
            signed = {tuple(map(int, forms[frame])) for frame in terminal}
            assert {(2, 1, 1, 0), (-2, -1, -1, 0), (1, 0, 0, 1), (-1, 0, 0, -1)} <= signed
            assert all((abs(x), abs(z), a, b) == (1, 1, 0, 0) if z else
                       abs(x) <= 2 and abs(a) <= 1 and abs(b) <= 1 for x, a, b, z in signed)
            assert sorted(signed) == list(map(tuple, archived["signed_linear_forms"]))
            assert (archived["correct_tag"], archived["opposite_tag"]) == (tag, opposite)
            ending_records.append({"head": word[:3], "correct_tag": tag, "opposite_tag": opposite,
                                   "frames": 96, "full_retention_matching_counts": [4, 4],
                                   "signed_linear_forms": sorted(signed)})
        counts[depth] = per_class
        records[depth] = {"prefix_tags": prefix_tags, "endings": ending_records}

    w = (2, 1, 1, -2)
    seed = tuple(tuple(i*j for j in w) for i in w)
    trace, multiply = pinch["trace"], pinch["multiply"]
    assert trace(seed) == 10 and trace(multiply(seed, reader)) == 28
    assert reader == read_reader_matrix()
    coeffs = tuple(Q(trace(multiply(seed, axis)), trace(seed)) for axis in basis)
    assert coeffs == (1, Q(4, 5), Q(4, 5), Q(3, 5), Q(3, 5), 1)
    assert pinch["score"](seed, reader) == Q(14, 5)
    for scale in (1, 3, 10):
        scaled = api["scale"](scale, seed)
        assert pinch["score"](scaled, reader)**2 == LIMIT
        assert 25*trace(multiply(scaled, reader))**2 - 196*trace(scaled)**2 == 0
    return counts, records, source_checks.getvalue().splitlines()


def read_reader_matrix():
    return tuple(map(tuple, read_json(TARGET / "gate-binding.stdout")["reader_matrix"]))


def apply(composition, box, word):
    for row in word:
        box = composition.step(box, row)
    return box


def close_band(projective, eta, windows, endings, counts):
    composition = projective["Composition"](eta)
    layer = {(0, ""): projective["ROOT"]}
    results, totals, refined = {}, {}, []
    for n in range(1, 26):
        layer = projective["prefix_layer"](composition, layer)
        depth = n+257
        if depth not in DEPTHS:
            continue
        assert set(layer) == set(counts[depth])
        rows, sides = [], Counter()
        for (k, last_row), start in sorted(layer.items()):
            for ending in endings[depth]:
                cut = apply(composition, start, ending[:-12])
                terminal = apply(composition, cut, ending[-12:])
                coarse = score_upper(terminal)
                upper = coarse
                if coarse >= LIMIT:
                    # Cover the known ratio at the cut by a union of closed cells.
                    lo, hi = cut[0]
                    edges = [lo+(hi-lo)*Q(j, 8) for j in range(9)]
                    cells = [apply(composition, ((a, b), *cut[1:]), ending[-12:])
                             for a, b in zip(edges[:-1], edges[1:], strict=True)]
                    bounds = list(map(score_upper, cells))
                    upper = min(coarse, max(bounds))
                    refined.append({"depth": depth, "row_3_count": k, "prefix_last_row": last_row,
                                    "ending_head": ending[:3], "chronological_tail": ending[-12:],
                                    "cut_box": exact_strings(cut), "edges": list(map(str, edges)),
                                    "cell_H_upper": list(map(str, bounds)), "H_upper": str(upper)})
                assert Q(ceil(upper*REPORT), REPORT) < LIMIT, (depth, k, last_row, ending[:3], float(upper))
                gaps = window_gaps(terminal[0], windows, k)
                routes = counts[depth][k, last_row]
                sides["above" if k <= 8 else "below"] += routes
                rows.append({"row_3_count": k, "prefix_last_row": last_row, "ending_head": ending[:3],
                             "routes": routes, "terminal_R_P_t_h": exact_strings(terminal),
                             "coarse_H_upper": str(coarse), "H_upper": str(upper),
                             "J_plus_gap_lower": str(gaps[0]), "R571_window_gap_lower": str(gaps[1])})
        top = max(rows, key=lambda row: Q(row["H_upper"]))
        score = Q(top["H_upper"])
        totals[depth] = {
            "classes": n+1, "ending_and_last_row_subclasses": len(rows),
            "routes": sum(sides.values()), "ratio_side_counts": dict(sides), "weak_hits": 0,
            "unclassified_routes": 0, "score_squared_upper_grid_1e18": ceil(score*REPORT),
            "score_squared_gap_lower_grid_1e18": floor((LIMIT-Q(ceil(score*REPORT), REPORT))*REPORT),
            "closest_score_class_row_3_count": top["row_3_count"],
            "ratio_gap_lower_grid_1e18": {
                key: floor(min(Q(row[key]) for row in rows)*REPORT)
                for key in ("J_plus_gap_lower", "R571_window_gap_lower")
            },
        }
        results[depth] = rows
    return totals, results, refined


def main():
    if sys.flags.optimize:
        raise RuntimeError("Run with assertions enabled")
    original = read_json(ORIGINAL)
    pins, replays = check_provenance(original)
    previous = read_json(PREVIOUS)
    native_path, = (p for p in pins if p.name == "ch39-folded-pell-native-language.py")
    cover_path, = (p for p in pins if p.name == "independent-boundary.json")
    gluing_path, = (p for p in pins if p.name == "gluing-receipt.json")
    cover, gluing = map(read_json, (cover_path, gluing_path))
    model_keys = ("seed", "root_tag", "root_chart", "normalized_endings", "suffix_length",
                  "eta_closed", "retention_c_closed", "squared_threshold", "J_plus_closed",
                  "R571_narrow_ratio_closed")
    for key in model_keys:
        assert original[key] == previous[key], key
    assert original["seed"] == [2, 1, 1, -2] and original["root_tag"] == 0
    assert original["root_chart"] == ["3/4", "0", "0", "0"] and original["suffix_length"] == 257
    assert Q(original["squared_threshold"]) == LIMIT
    assert original["eta_closed"] == cover["strength_eta_closed"] == gluing["eta"]
    assert original["J_plus_closed"] == cover["terminal_ratio_J_plus_closed"] == gluing["terminal_ratio"]
    assert original["R571_narrow_ratio_closed"] == gluing["curvature_anchor"]["terminal_ratio_window"]
    eta = tuple(map(Q, original["eta_closed"]))
    assert 0 < eta[0] < eta[1] < 1
    assert tuple(map(Q, original["retention_c_closed"])) == (1-eta[1], 1-eta[0])
    windows = [tuple(map(Q, original[key])) for key in ("J_plus_closed", "R571_narrow_ratio_closed")]
    assert windows[0][0] < windows[1][0] < windows[1][1] < windows[0][1]
    even = original["normalized_endings"]
    odd = [word.translate(MIRROR) for word in even]
    assert even == cover["necessary_even_suffixes"] and odd == cover["necessary_odd_suffixes"]
    assert len(set(even)) == len(set(odd)) == 2
    assert all(len(word) == 257 and word.count("3") == 88 for word in even+odd)
    endings = {281: odd, 282: even}
    groups = {group["depth"]: group for group in original["groups"]}
    assert original["scope_depths"] == list(DEPTHS) == list(groups)
    for depth, group in groups.items():
        assert group["physical_endings"] == endings[depth] and group["prefix_length"] == depth-257
    assert previous["conditional_next_possible_nonempty_depth"] == 281
    assert original["conditional_next_possible_nonempty_depth"] == 283
    archived_refinements = check_archived_bounds(original, groups, windows)
    counts, parity, checks = native_cover(native_path, endings,
                                         cover["compatible_older_prefix_tags_by_total_depth_parity"], groups)
    projective = run_path(str(PRIOR_CODE))
    invariant_guard = projective["Composition"](eta).guard()
    full_retention = projective["Composition"]((Q(0), Q(0)))
    assert all(full_retention.step(projective["ROOT"], row) == projective["ROOT"] for row in LETTERS)
    totals, rows, refined = close_band(projective, eta, windows, endings, counts)
    for depth, result in totals.items():
        archived = original["depth_totals"][str(depth)]
        for key in ("classes", "routes", "ratio_side_counts", "weak_hits", "unclassified_routes"):
            assert result[key] == archived[key], (depth, key)
        assert archived["J_plus_intersections"] == archived["R571_window_intersections"] == 0
    print(json.dumps({
        "issue": 8453, "scope_depths": DEPTHS, "model": {key: original[key] for key in model_keys}
        | original["model"] | {"pinned_native_gate_commit": original["pinned_native_gate_commit"]},
        "physical_endings": endings, "coordinate_grid": str(projective["GRID"]),
        "score_normalization": {"root_trace": 10, "root_signed_numerator": 28,
                                "root_absolute_score": "14/5", "root_squared_score": str(LIMIT),
                                "comparison": "25*N^2-196*T^2 for N=Tr(BQ), T=Tr(Q)>0"},
        "shape_invariant_R_P_t_h_tail": exact_strings(projective["SHAPE"]),
        "shape_guard": invariant_guard, "depth_totals": totals, "subclasses": rows,
        "forward_cut_refinements": refined, "archive_refinements": archived_refinements,
        "native_parity": parity, "native_source_checks": checks, "unresolved_classes": [],
        "replays": replays, "original_sha256": {str(p): sha for p, sha in sorted(pins.items())},
        "python": sys.version,
    }, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
