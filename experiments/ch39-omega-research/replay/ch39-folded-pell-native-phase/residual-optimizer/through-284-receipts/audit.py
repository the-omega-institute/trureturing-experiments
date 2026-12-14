"""Verify the two rooted Pell cylinders and compute independent forward bounds."""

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
R584 = BASE / "sshx-r584-residue-candidates-and-depth.2C8H2Rbr"
R583 = BASE / "sshx-r583-capped-exclusion-and-rooted-frontier.UFSEfunV"
ROOT_CAPS = BASE / "8453-larger-arithmetic-caps-root.7JOY44pM"
SUBJECT = R584 / "rooted-283-284-analysis"
PREVIOUS = R583 / "rooted-281-282-analysis"
PRIOR_INTERVALS = R583 / "rooted-279-280-independent/audit.py"
ORIGINAL = SUBJECT / "rooted-283-284.json"
PREDECESSOR = PREVIOUS / "rooted-281-282.json"
ATTEMPT = R584 / "native-run-root/6b202263a239f2c0ad9e8e0c/attempt-1"
DEPTHS = (283, 284)
WINDOW_KEYS = ("J_plus_closed", "R571_narrow_ratio_closed")
MODEL_KEYS = ("seed", "root_tag", "root_chart", "normalized_endings", "suffix_length",
              "eta_closed", "retention_c_closed", "squared_threshold", *WINDOW_KEYS)
ROWS = "123"
MIRROR = str.maketrans("12", "21")
LIMIT = Q(196, 25)
GRID = 10**18
PINS = {
    TARGET.parent / "goal.json": "ac5d1c2280ac6e56fd4818d6c790d4da96061e181c97e658ec8ebff848aa8e64",
    TARGET / "brief.md": "9f62cabe4652926fc4693825fa313f08fad34f89e916e1374f2c80f791ca39c7",
    ORIGINAL: "a98d1f81d95c79481448bc3239840111a8da45d7b855957d38726b9d30562680",
    SUBJECT / "ROOTED-BOUNDARY.md": "583f033939212fe30ca6a2684b3b05c671bab2438569dd2373064cae9379f5ea",
    SUBJECT / "replay_rooted_283_284.py": "2ba8ca7d54168ef590d05998c753e5202322cff7533eda680ef4899fa2f2ab8f",
    PREDECESSOR: "3afe5e8158503328b800e4360c3b7313bc1b8681e59971eeb3c2c0620e8560c2",
    PRIOR_INTERVALS: "e763a3eb5b474bf7bc407cb1e4c2c7991279b1458b8ed659ec7ef32008bb1b54",
    ATTEMPT / "result.json": "06dcf8173ea310745d5697f5eb2a1b7a79456b87b1c54f124327791fa5e95646",
    ATTEMPT / "status.json": "b0f5a56247af8b085074009dcd173f57d3c25a89ffb680a4c61813e24945347d",
    ATTEMPT / "completion.sentinel": "37a40f08d8548dba289b9b0bb35bcf63b359f6d37ee86044ebc6b6da080b9ec1",
    ATTEMPT / "carrier.exit": "9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa",
}
CAP_PINS = {
    "scan.py": "fd60be3fb7800048196a37d15a8517760216d4133af539f79604b5ba827fbc97",
    "larger-cap-rational-residual.root.stdout": "d11c6e0e3722e84f85ae6ce1c83f681ddd94ef219b804c3ab62bd5fc693588fe",
    "larger-cap-quadratic-residual-one.root.stdout": "543ff51d48184647e067e54e3217f98004cd5ce64fe93c82955cf19d4d57b9c2",
    "larger-cap-quadratic-residual-two.root.stdout": "08145227e499a78f6ab23118d33ee08c764265a0ae0b218c02a84d9638aa9bf2",
}


def load(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def by_basename(pins, name):
    path, = (p for p in pins if p.name == name)
    return path


def provenance(original):
    pins = {Path(path): value for path, value in original["original_pins"].items()}
    assert all(pins[path] == value for path, value in PINS.items() if path in pins)
    pins.update(PINS)
    for path, value in pins.items():
        assert digest(path) == value, path
    for name, value in CAP_PINS.items():
        assert digest(ROOT_CAPS / name) == value, name
    status = load(ATTEMPT / "status.json")
    proposal = load(ATTEMPT / "result.json")["conclusion"]
    assert (status["status"], status["stage"], status["carrier_exit"]) == ("COMPLETE", "thinking", 0)
    assert status["verdict"] == proposal["verdict"] == "propose"
    assert status["work_target"] == str(SUBJECT) and status["result_ref"] == str(ATTEMPT / "result.json")
    assert (ATTEMPT / "carrier.exit").read_bytes() == b"0\n"
    assert (ATTEMPT / "completion.sentinel").read_bytes() == b"complete\n"
    for name in (*MODEL_KEYS, "scope_depths"):
        assert original[name] == proposal["scope"][name], name
    for name in ("depth_totals", "unresolved_classes"):
        assert original[name] == proposal[name], name
    assert proposal["total_classes"] == 55 and proposal["total_routes"] == 20334926626632
    assert proposal["conditional_consequence"]["minimum_nonempty_finite_weak_hit_depth"] == 285
    return pins, proposal


def score_upper(ratio, purity, minor, skew):
    near = min(max(Q(1), ratio[0]), ratio[1])
    return max(Q(4), 4*(1+near)**2*purity[1]/((1+near**2)*(1+minor[0])**2))


def compare(ratio, window):
    if ratio[0] > window[1]:
        return "above", ratio[0]-window[1]
    if ratio[1] < window[0]:
        return "below", window[0]-ratio[1]
    return "undecided", Q(0)


def review_archived(original, windows):
    assert compare((Q(1), Q(2)), (Q(2), Q(3)))[0] == "undecided"
    assert compare((Q(2), Q(3)), (Q(1), Q(2)))[0] == "undecided"
    report = {}
    arithmetic_grid = int(original["arithmetic_grid"])
    assert original["report_grid"] == GRID
    for group in original["groups"]:
        depth = group["depth"]
        records = []
        for k, row in enumerate(group["classes"]):
            assert row["row_3_count"] == k
            alternate = row["rational_endpoint_cross_check"]
            primary_box = [tuple(Q(int(v), arithmetic_grid) for v in cell)
                           for cell in row["terminal_box_exact_grid_numerators"]]
            alternate_box = [tuple(map(Q, cell)) for cell in alternate["terminal_box_exact"]]
            upper_bounds, method_gaps = [], []
            for method, box in zip((row["integer_interval"], alternate),
                                   (primary_box, alternate_box), strict=True):
                ratio, deficit, minor, skew = box
                method_gaps.append([compare(ratio, w) for w in windows])
                coarse = score_upper(ratio, (1-deficit[1], 1-deficit[0]), minor, skew)
                assert coarse == Q(method["coarse_exact_H_upper"])
                refinement = method["terminal_ratio_refinement"]
                assert bool(refinement) == (ceil(coarse*GRID) >= LIMIT*GRID) == (depth == 283 and k == 9)
                upper = coarse
                if refinement:
                    lo, hi = ratio
                    edges = list(map(Q, refinement["exact_closed_bin_edges"]))
                    assert edges == [lo+(hi-lo)*Q(j, 16) for j in range(17)]
                    bounds = list(map(Q, refinement["exact_bin_H_upper"]))
                    assert len(bounds) == 16 and all(bound < LIMIT for bound in bounds)
                    assert refinement["bin_H_upper"] == [str(ceil(bound*GRID)) for bound in bounds]
                    assert refinement["last_rows"] == group["physical_endings"][0][-12:]
                    upper = min(coarse, max(bounds))
                assert upper == Q(method["exact_H_upper"]) < LIMIT
                rounded = ceil(upper*GRID)
                assert rounded < LIMIT*GRID and int(method["H_upper"]) == rounded
                upper_bounds.append(rounded)
            for index, key in enumerate(WINDOW_KEYS):
                (side, gap), (other_side, other_gap) = [gaps[index] for gaps in method_gaps]
                window_record = row["windows"][key]
                expected = "above" if k <= (8 if depth == 283 else 9) else "below"
                assert expected == side == other_side == window_record["side"]
                assert gap == Q(window_record["exact_gap_lower"]) > 0
                assert other_gap == Q(window_record["rational_endpoint_exact_gap_lower"]) > 0
                assert int(window_record["gap_lower"]) == floor(min(gap, other_gap)*GRID)
            assert int(row["H_upper"]) == max(upper_bounds)
            assert row["score_status"] == "strictly_below"
            assert int(row["H_gap_lower"]) == LIMIT*GRID-max(upper_bounds)
            records.append(upper_bounds)
        totals = original["depth_totals"][str(depth)]
        maxima = list(map(max, zip(*records, strict=True)))
        assert int(totals["H_upper"]) == max(maxima)
        assert [int(totals[key]) for key in ("integer_interval_H_upper", "rational_endpoint_cross_check_H_upper")] == maxima
        report[depth] = maxima
    return report


def native_cover(native_path, cover, groups):
    api = run_path(str(native_path))
    with redirect_stdout(StringIO()) as checks:
        folded, pinch, gates, rows, reader, basis = api["native_experiment"]()
        api["check_recurrence"](pinch, basis)
        edges, positive, negative, forms = api["check_frames"](
            folded, pinch, tuple(gates.values()), rows, reader, basis)
        root = frozenset({folded["IDENTITY"]})
        api["check_quotient"](edges, root, positive, negative, forms)
    assert len(gates) == 64 and len(edges) == 576
    trace = pinch["trace"]
    seed = api["SEED_PAYLOAD"]
    assert api["SEED"] == (2, 1, 1, -2)
    assert trace(seed) == 10 and trace(pinch["multiply"](seed, reader)) == 28
    assert pinch["score"](seed, reader) == Q(14, 5)
    assert api["ACCEPTING"] == {0, 2, 4, 10}
    successors, tags = {}, {root: 0}
    pending = deque([root])
    while pending:
        before = pending.popleft()
        successors[before] = tuple(frozenset().union(*(edges[frame][j] for frame in before))
                                   for j in range(3))
        for after, tag in zip(successors[before], api["TRANSITIONS"][tags[before]], strict=True):
            if after not in tags:
                tags[after] = tag
                pending.append(after)
            assert tags[after] == tag
    assert len(tags) == 24

    def follow(start, word):
        for row in word:
            start = successors[start][int(row)-1]
        return start

    counts, parity = {}, {}
    layer = Counter({(0, "", root): 1})
    for n in range(1, 28):
        children = Counter()
        for (k, _, state), value in layer.items():
            for row, after in zip(ROWS, successors[state], strict=True):
                children[k+(row == "3"), row, after] += value
        layer = children
        depth = n+257
        if depth not in DEPTHS:
            continue
        group = groups[depth]
        starts = {state for _, _, state in layer}
        prefix_tags = sorted({tags[state] for state in starts})
        phase = "odd" if depth % 2 else "even"
        assert prefix_tags == group["reachable_prefix_tags"]
        assert prefix_tags == cover["compatible_older_prefix_tags_by_total_depth_parity"][phase]
        per_last_row, per_tag = Counter(), defaultdict(Counter)
        for (k, row, state), value in layer.items():
            per_last_row[k, row] += value
            per_tag[k][str(tags[state])] += value
        assert len(group["classes"]) == n+1
        for k, record in enumerate(group["classes"]):
            side = comb(n-1, k)*2**(n-1-k) if k < n else 0
            axial = comb(n-1, k-1)*2**(n-k) if k else 0
            assert [per_last_row[k, row] for row in ROWS] == [side, side, axial]
            total = sum(per_tag[k].values())
            assert total == 2*side+axial == comb(n, k)*2**(n-k)
            assert record["prefix_tag_counts_per_ending"] == per_tag[k]
            assert record["routes_per_ending"] == total and record["routes"] == 2*total
        assert sum(per_last_row.values()) == 3**n

        tag, opposite = (10, 9) if phase == "odd" else (4, 14)
        finals, ending_records = set(), []
        for ending, archived in zip(group["physical_endings"], group["native_frame_checks_per_ending"], strict=True):
            terminal, = {follow(start, ending) for start in starts}
            wrong, = {follow(start, ending.translate(MIRROR)) for start in starts}
            finals.add(terminal)
            assert tags[terminal] == tag and tags[wrong] == opposite
            assert tag in api["ACCEPTING"] and opposite not in api["ACCEPTING"]
            signed = {tuple(map(int, forms[frame])) for frame in terminal}
            assert {(2, 1, 1, 0), (-2, -1, -1, 0), (1, 0, 0, 1), (-1, 0, 0, -1)} <= signed
            assert all((abs(x), abs(z), a, b) == (1, 1, 0, 0) if z
                       else abs(x) <= 2 and abs(a) <= 1 and abs(b) <= 1 for x, a, b, z in signed)
            assert sorted(signed) == list(map(tuple, archived["signed_linear_forms"]))
            assert (len(terminal), len(terminal & positive), len(terminal & negative)) == (96, 4, 4)
            assert (archived["correct_tag"], archived["opposite_tag"]) == (tag, opposite)
            ending_records.append({"ending_head": ending[:3], "correct_tag": tag, "opposite_tag": opposite,
                                   "terminal_frames": len(terminal), "full_retention_matches_by_sign": [4, 4],
                                   "signed_forms": sorted(signed)})
        assert len(finals) == 1
        parity[depth] = {"reachable_prefix_tags": prefix_tags, "ending_checks": ending_records}
        counts[depth] = per_last_row
    return counts, parity, checks.getvalue().splitlines()


def forward(enclosure, box, word):
    for row in word:
        box = enclosure.step(box, row)
    return box


def split_at_cut(enclosure, cut, tail, cells):
    lo, hi = cut[0]
    edges = [lo+(hi-lo)*Q(j, cells) for j in range(cells+1)]
    bounds = [score_upper(*forward(enclosure, ((a, b), *cut[1:]), tail))
              for a, b in zip(edges[:-1], edges[1:], strict=True)]
    return max(bounds), {"cut_box_R_P_t_h": [list(map(str, pair)) for pair in cut],
                         "edges": list(map(str, edges)), "tail": tail,
                         "cell_squared_score_upper": list(map(str, bounds))}


def independent_bounds(projective, eta, windows, groups, counts, original):
    enclosure = projective["Composition"](eta)
    guards = enclosure.guard()
    full_retention = projective["Composition"]((Q(0), Q(0)))
    root = projective["ROOT"]
    assert all(full_retention.step(root, row) == root for row in ROWS)
    layer = {(0, ""): root}
    totals, records = {}, {}
    for n in range(1, 28):
        layer = projective["prefix_layer"](enclosure, layer)
        depth = n+257
        if depth not in DEPTHS:
            continue
        assert set(layer) == set(counts[depth])
        endings = groups[depth]["physical_endings"]
        subclasses, side_counts = [], Counter()
        for (k, last), box in sorted(layer.items()):
            for ending in endings:
                cut = forward(enclosure, box, ending[:-12])
                terminal = forward(enclosure, cut, ending[-12:])
                coarse = upper = score_upper(*terminal)
                refinement = None
                if ceil(coarse*GRID) >= LIMIT*GRID:
                    refined, refinement = split_at_cut(enclosure, cut, ending[-12:], 16)
                    upper = min(coarse, refined)
                assert ceil(upper*GRID) < LIMIT*GRID, (depth, k, last, ending[:3], float(upper))
                comparisons = [compare(terminal[0], window) for window in windows]
                side = "above" if k <= (8 if depth == 283 else 9) else "below"
                assert all(other == side and gap > 0 for other, gap in comparisons)
                routes = counts[depth][k, last]
                side_counts[side] += routes
                subclasses.append({"row_3_count": k, "prefix_last_row": last, "ending_head": ending[:3],
                                   "words": routes, "terminal_R_P_t_h": [list(map(str, p)) for p in terminal],
                                   "coarse_squared_score_upper": str(coarse), "squared_score_upper": str(upper),
                                   "windows": {key: {"side": side, "exact_gap": str(gap)}
                                               for key, (_, gap) in zip(WINDOW_KEYS, comparisons, strict=True)},
                                   "refinement": refinement})
        assert len(subclasses) == 6*n and sum(side_counts.values()) == 2*3**n
        archived = original["depth_totals"][str(depth)]
        assert archived["routes"] == 2*3**n and archived["weak_hits"] == 0
        for key in WINDOW_KEYS:
            assert side_counts == archived["windows"][key]["route_counts"]
        worst = max(subclasses, key=lambda row: Q(row["squared_score_upper"]))
        rounded = ceil(Q(worst["squared_score_upper"])*GRID)
        totals[depth] = {
            "classes": n+1, "subclasses": len(subclasses), "words": 2*3**n, "window_side_counts": dict(side_counts),
            "weak_hits": 0, "worst_score_row_3_count": worst["row_3_count"],
            "refined_subclasses": sum(row["refinement"] is not None for row in subclasses),
            "squared_score_upper_grid_1e18": rounded,
            "squared_score_gap_lower_grid_1e18": int(LIMIT*GRID)-rounded,
            "window_gap_lower_grid_1e18": {
                key: floor(min(Q(row["windows"][key]["exact_gap"]) for row in subclasses)*GRID)
                for key in WINDOW_KEYS
            },
        }
        records[depth] = subclasses
    return totals, records, guards


def main():
    if sys.flags.optimize:
        raise RuntimeError("Run with assertions enabled")
    original, previous = load(ORIGINAL), load(PREDECESSOR)
    pins, proposal = provenance(original)
    cover = load(by_basename(pins, "independent-boundary.json"))
    gluing = load(by_basename(pins, "gluing-receipt.json"))
    assert all(original[key] == previous[key] for key in MODEL_KEYS)
    assert original["model"] == previous["model"]
    assert original["pinned_native_gate_commit"] == previous["pinned_native_gate_commit"] == "33b070763fe518b562f133e8d4abe9b2ea54f734"
    assert original["eta_closed"] == cover["strength_eta_closed"] == gluing["eta"]
    assert original["J_plus_closed"] == cover["terminal_ratio_J_plus_closed"] == gluing["terminal_ratio"]
    assert original["R571_narrow_ratio_closed"] == gluing["curvature_anchor"]["terminal_ratio_window"]
    eta = tuple(map(Q, original["eta_closed"]))
    assert 0 < eta[0] < eta[1] < 1
    assert tuple(map(Q, original["retention_c_closed"])) == (1-eta[1], 1-eta[0])
    assert original["seed"] == [2, 1, 1, -2] and original["root_tag"] == 0
    assert original["root_chart"] == ["3/4", "0", "0", "0"]
    assert Q(original["squared_threshold"]) == LIMIT
    windows = [tuple(map(Q, original[key])) for key in WINDOW_KEYS]
    assert windows[0][0] < windows[1][0] < windows[1][1] < windows[0][1]
    even = original["normalized_endings"]
    odd = [word.translate(MIRROR) for word in even]
    assert even == cover["necessary_even_suffixes"] and odd == cover["necessary_odd_suffixes"]
    assert len(set(even)) == len(set(odd)) == 2
    assert all(len(word) == original["suffix_length"] == 257 and word.count("3") == 88 for word in even+odd)
    groups = {group["depth"]: group for group in original["groups"]}
    assert list(groups) == original["scope_depths"] == list(DEPTHS)
    for depth, endings in zip(DEPTHS, (odd, even), strict=True):
        assert groups[depth]["physical_endings"] == endings == proposal["scope"]["physical_endings"][str(depth)]
        assert groups[depth]["prefix_length"] == depth-257
    assert original["conditional_next_possible_nonempty_depth"] == 285
    assert previous["conditional_next_possible_nonempty_depth"] == 283
    archive_scores = review_archived(original, windows)
    counts, parity, native_checks = native_cover(by_basename(pins, "ch39-folded-pell-native-language.py"), cover, groups)
    projective = run_path(str(PRIOR_INTERVALS))
    totals, records, guards = independent_bounds(projective, eta, windows, groups, counts, original)
    assert sum(row["classes"] for row in totals.values()) == proposal["total_classes"]
    assert sum(row["words"] for row in totals.values()) == proposal["total_routes"]
    print(json.dumps({
        "issue": 8453,
        "original_artifacts": {str(path): value for path, value in sorted(pins.items())},
        "larger_cap_context_artifacts": {str(ROOT_CAPS / name): value for name, value in CAP_PINS.items()},
        "prior_model_proposal": {key: proposal[key] for key in (
            "scope", "summary", "depth_totals", "conditional_consequence", "boundary_cases")},
        "verified_scope": {key: original[key] for key in MODEL_KEYS} | original["model"],
        "archive_squared_score_upper_grid_1e18_primary_then_alternate": archive_scores,
        "coordinate_grid": str(projective["GRID"]),
        "independent_radius_and_shape_guards": guards,
        "native_parity": parity,
        "native_source_checks": native_checks,
        "score_normalization": {"seed_trace": 10, "seed_signed_numerator": 28,
                                "strict_test": "25*N^2 - 196*T^2 < 0 for T > 0"},
        "depth_totals": totals,
        "subclasses": records,
        "unresolved_classes": [],
    }, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
