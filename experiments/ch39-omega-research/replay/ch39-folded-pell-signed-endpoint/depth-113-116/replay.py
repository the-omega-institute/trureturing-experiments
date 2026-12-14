"""Verify the conditional strict-excess cuts at rooted Pell depths 113 and 116."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import native_census as native
import signed_budget as budget
import three_pair_gap as signed

GRID = 2**448
SCOPES = ((113, 38, 10, Q(69, 100000)), (116, 39, 4, Q(775, 100000)))
I = budget.I


def read_report(path, expected):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == expected, f"Unexpected report SHA-256 for {path}"
    return json.loads(raw)


def signed_frontier(gap, finite, window):
    decimal_grid = signed.GRID
    assert gap["grid_denominator"] == finite["signed_grid"] == decimal_grid
    assert tuple(map(Q, gap["closed_eta_bracket"])) == tuple(map(Q, finite["eta_bracket"])) == signed.BRACKET
    assert gap["application_ratio_e105"] == finite["terminal_ratio_e105"]
    assert gap["application_ratio_e105"] == [
        (window[0] * decimal_grid).__floor__(), (window[1] * decimal_grid).__ceil__(),
    ]
    assert all(depth in finite["remaining_depths_through_120"] for depth, *_ in SCOPES)

    prior = finite["signed"]
    rebasing = gap["E_over_D"]["log_gain_e105"]
    assert rebasing == prior["log_E_over_D_e105"] and rebasing[0] > 0
    assert all(gap["admitted_tails"][name] == prior[name] for name in ("D", "E"))
    frontier = {}
    for entry in gap["frontier"]:
        word, tag = entry["canonical"]
        assert tag == 10 and entry["mirror"] == [word.translate(native.SWAP), 4]
        assert word not in frontier and len(word) == 74 and set(word) <= set(native.ROWS)
        via_d = entry["upper_over_D_e105"] - rebasing[0]
        record = prior["maps"][word]
        direct = record["log_H_word_over_H_E_e105"][1]
        upper = Q(min(direct, via_d), decimal_grid)
        assert via_d == entry["upper_over_E_e105"]
        assert Q(via_d, decimal_grid) == Q(record["upper_via_D"])
        assert upper == Q(record["combined_upper"])
        frontier[word] = upper
    assert len(frontier) == 58 and frontier.keys() == prior["maps"].keys()
    kept = {word for word, upper in frontier.items() if upper > 0}
    assert len(kept) == 29 and frontier.keys() - kept == set(prior["pruned_suffixes"])
    return set(frontier), kept


def reference_word(profile):
    entry, loop = profile["root_entry"], profile["loop_tag"]
    period, ending = profile["period"], profile["ending"]
    mirror_loop = native.MIRROR[loop]
    assert native.tagged(entry) == native.tagged(period, loop) == loop
    assert native.tagged(ending, loop) == 10
    assert native.tagged("2" + entry.translate(native.SWAP)) == mirror_loop
    assert native.tagged(period.translate(native.SWAP), mirror_loop) == mirror_loop
    assert native.tagged(ending.translate(native.SWAP), mirror_loop) == 4
    assert profile["copies"] > 0 and period and ending
    return period * profile["copies"] + ending


def signed_extensions(kept, inputs, matched, terminal, c, e):
    def reference(profile):
        word = reference_word(profile)
        return word, matched(word)[1]

    def comparison(word, witness, comparator):
        reference, reference_states = comparator
        _, states, _ = matched(word)
        shared, gain = signed.compare(reference, reference_states, word, states,
                                      terminal, c, e, witness["cells"])
        assert shared == witness["shared_rows"]
        return gain

    witnesses = inputs["R533"]["witnesses"]
    profiles = {name: reference(profile) for name, profile in inputs["R533"]["profiles"].items()}
    pending = kept
    levels, r533_gains = {}, {}
    for length in range(74, 81):
        drop = pending & witnesses.keys()
        for word in sorted(drop):
            witness = witnesses[word]
            gain = comparison(word, witness, profiles[witness["comparator"]])
            assert gain.hi < 0, (word, gain)
            r533_gains[word] = budget.pair(gain)
        remaining = pending - drop
        levels[length] = [len(pending), len(drop), len(remaining)]
        pending = {row + word for row in native.ROWS for word in remaining}
    assert len(r533_gains) == 50 and r533_gains.keys() == witnesses.keys()
    assert len(remaining) == 5 and remaining == inputs["R535"]["witnesses"].keys()

    comparator = reference(inputs["R535"]["profile"])
    assert len(comparator[0]) == 161
    final, r535_gains = set(), {}
    for word in sorted(remaining):
        witness = inputs["R535"]["witnesses"][word]
        gain = comparison(word, witness, comparator)
        assert (gain.hi < 0) == witness["strict_excess_excluded"], (word, gain)
        if gain.hi >= 0:
            final.add(word)
        r535_gains[word] = budget.pair(gain)
    assert len(final) == 2 and {word.count("3") for word in final} == {27}
    return remaining, final, {"R533_levels": levels, "R533_gains": r533_gains, "R535_gains": r535_gains}


def check_language(stages):
    assert native.ACCEPT == {0, 2, 4, 10}
    assert (native.MIRROR[0], native.MIRROR[10]) == (2, 4)
    assert {native.MIRROR[tag] for tag in native.EVEN} == native.ODD
    for tag in range(len(native.TRANSITIONS)):
        assert native.MIRROR[native.MIRROR[tag]] == tag
        for row in native.ROWS:
            end = native.tagged(row, tag)
            assert end == budget.follow(row, tag)
            assert (end in native.EVEN) == (tag in native.ODD)
            assert native.MIRROR[end] == native.tagged(row.translate(native.SWAP), native.MIRROR[tag])
    for words in stages:
        assert len({len(word) for word in words}) == 1
        assert words.isdisjoint(word.translate(native.SWAP) for word in words)
        for word in words:
            assert {native.tagged(word, tag) for tag in native.ODD} == {10}
            assert {native.tagged(word, tag) for tag in native.EVEN} == {14}


def count(length, centers):
    assert 0 <= centers <= length
    return comb(length, centers) * 2**(length - centers)


def center_gaps(depth, total, window, frontier_cuts):
    a, b = signed.BRACKET
    c_min, c_max = 1 - b, 1 - a
    e_min, e_max = a / (2 - a), b / (2 - b)
    side_min = (1 - e_max * budget.M) / (1 - e_min)
    side_max = (1 + e_max * budget.M) / (1 - e_max)
    assert 0 < c_min <= c_max < side_min <= side_max

    def adjacent(length, centers, lo, hi):
        assert 0 < centers < length
        fewer = Q(3, 4) * c_min**(centers - 1) * side_min**(length - centers + 1)
        more = Q(3, 4) * c_max**(centers + 1) * side_max**(length - centers - 1)
        return fewer - hi, lo - more

    whole = adjacent(depth, total, *window)
    local = [adjacent(depth - len(word), total - word.count("3"),
                      Q(cut.lo, GRID), Q(cut.hi, GRID)) for word, cut in frontier_cuts.items()]
    local = [min(column) for column in zip(*local, strict=True)]
    assert min(*whole, *local) > 0
    return {
        "terminal_gap_floors_e12": [gap * 10**12 // 1 for gap in whole],
        "frontier_gap_floors_e12": [gap * 10**12 // 1 for gap in local],
    }


def prefix_classes(length, target, c, e):
    """Enclose rooted prefixes grouped by center count, side-pair balance and three-row history."""
    layer = {(0, 0, ""): ((I.make(Q(3, 4)), budget.ZERO, budget.ZERO, budget.ZERO), 1)}
    for step in range(length):
        following = {}
        for (centers, balance, history), (box, multiplicity) in layer.items():
            ratio, *state = box
            for row in native.ROWS:
                next_centers = centers + (row == "3")
                if not next_centers <= target <= next_centers + length - step - 1:
                    continue
                pair = history[-1:] + row
                delta = int(pair in ("11", "22")) - int(pair in ("12", "21"))
                key = next_centers, balance + delta, (history + row)[-3:]
                gain, image, *_ = budget.row_data(row, ratio, state, c, e)
                assert gain.lo > 0
                clipped = tuple(budget.intersect(a, b) for a, b in zip(image, budget.BROAD, strict=True))
                new_box = (ratio * gain, *clipped)
                total = multiplicity
                if key in following:
                    old_box, old_count = following[key]
                    new_box = tuple(I(min(a.lo, b.lo), max(a.hi, b.hi))
                                    for a, b in zip(new_box, old_box, strict=True))
                    total += old_count
                following[key] = new_box, total
        layer = following
    assert all(centers == target for centers, _, _ in layer)
    assert sum(n for _, n in layer.values()) == count(length, target)
    return layer.values()


def screen(depth, centers, tag, approved_gap, stages, cuts, window, c, e):
    frontier, _, _, final = stages
    frontier_cuts, suffix_cuts = cuts
    counts = {"58_frontier": sum(3**(depth - len(word)) for word in frontier)}
    labels = ("58_center_constrained", "29_R529", "5_R533", "2_R535")
    for label, words in zip(labels, stages, strict=True):
        counts[label] = sum(count(depth - len(word), centers - word.count("3")) for word in words)

    length = depth - 80
    prefix_centers = centers - 27
    classes = prefix_classes(length, prefix_centers, c, e)
    lower = min(box[0].lo for box, _ in classes)
    upper = max(box[0].hi for box, _ in classes)
    joins = sum(n for _, n in classes)
    assert len(final) * joins == counts["2_R535"]
    suffixes = {}
    for word in sorted(final):
        cut = suffix_cuts[word]
        gap = Q(lower - cut.hi, GRID)
        assert gap > approved_gap, (depth, word, gap)
        physical = word if tag == 10 else word.translate(native.SWAP)
        parity = native.ODD if length % 2 else native.EVEN
        assert {native.tagged(physical, start) for start in parity} == {tag}
        suffixes[word] = {
            "physical_suffix": physical, "prefix_rows": length, "prefix_centers": prefix_centers,
            "prefix_classes": len(classes), "prefix_ratio": [lower, upper],
            "required_suffix_inlet": budget.pair(cut), "joins_above_cut": joins,
            "gap_floor_e12": gap * 10**12 // 1,
        }
    return {
        "physical_root": 0, "physical_terminal_tag": tag, "total_centers": centers,
        "counts": counts, "center_gaps": center_gaps(depth, centers, window, frontier_cuts),
        "suffixes": suffixes, "surviving_joins": 0,
        "minimum_gap_floor_e12": min(rec["gap_floor_e12"] for rec in suffixes.values()),
    }


def main():
    if not __debug__:
        raise SystemExit("Run the verifier with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tight_gap_report", type=Path)
    parser.add_argument("finite_100_report", type=Path)
    args = parser.parse_args()
    raw = (HERE / "inputs.json").read_bytes()
    inputs = json.loads(raw)
    pins = inputs["reports"]
    gap = read_report(args.tight_gap_report, pins["tight_gap_sha256"])
    finite = read_report(args.finite_100_report, pins["finite_100_sha256"])

    padding = 1 + 2 * (signed.HIT_RADIUS + signed.ANCHOR_RADIUS)
    window = signed.ANCHOR / padding, signed.ANCHOR * padding
    frontier, kept = signed_frontier(gap, finite, window)
    budget.configure_grid(GRID)
    a, b = signed.BRACKET
    c = I.make(1 - b, 1 - a)
    e = I.make(a / (2 - a), b / (2 - b))
    terminal = I.make(*window)

    def matched(word, passes=12):
        return budget.matched_path(word, terminal, budget.BROAD, c, e, passes=passes)

    remaining, final, gains = signed_extensions(kept, inputs, matched, terminal, c, e)
    stages = frontier, kept, remaining, final
    check_language(stages)
    cuts = ({word: matched(word, passes=9)[0][0] for word in sorted(frontier)},
            {word: matched(word)[0][0] for word in sorted(final)})
    results = {depth: screen(depth, total, tag, gap, stages, cuts, window, c, e)
               for depth, total, tag, gap in SCOPES}
    print(json.dumps({
        "score_cap_squared": str(budget.T),
        "strength_bracket": list(map(str, signed.BRACKET)),
        "terminal_window": list(map(str, window)), "grid": GRID,
        "inputs_sha256": sha256(raw).hexdigest(), "report_sha256": pins,
        "prior_science_sha256": inputs["source_sha256"],
        "signed_exclusions": gains, "depths": results,
    }, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
