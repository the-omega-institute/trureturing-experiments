#!/usr/bin/env python3
"""Replay the finite R529 ratio filters from local inputs and reusable suppliers."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

from cover import SCALE, scan

HERE = Path(__file__).resolve().parent
SIGNED = HERE.parent
sys.path.insert(0, str(SIGNED))
import native_census
import signed_budget
import three_pair_gap

GRID = three_pair_gap.GRID
ROWS = "123"
ROOTS = {0: 10, 2: 4}
SWAP = str.maketrans("12", "21")


def fingerprint(value):
    json_keys = json.loads(json.dumps(value))
    encoded = json.dumps(json_keys, sort_keys=True, separators=(",", ":")).encode()
    return sha256(encoded).hexdigest()


def check_language(frontier, follow, census):
    mirror = census["MIRROR"]
    assert mirror[0] == 2 and mirror[10] == 4
    assert all(mirror[mirror[tag]] == tag for tag in range(16))
    assert all(follow(row, tag) == census["tagged"](row, tag)
               for row in ROWS for tag in range(16))
    assert all(follow(row.translate(SWAP), mirror[tag]) == mirror[follow(row, tag)]
               for row in ROWS for tag in range(16))
    pairs, pending = set(), [(0, 2)]
    while pending:
        pair = pending.pop()
        if pair in pairs:
            continue
        pairs.add(pair)
        pending.extend(tuple(follow(row, tag) for tag in pair) for row in ROWS)
    for word in frontier:
        census["check_mirror"](word)
        assert all(sum(follow(word, tag) == 10 for tag in pair) == 1 for pair in pairs)


def signed_rebase(inputs, math, terminal, c, e):
    """Replay R529's optional signed deletion against the admitted tail E."""
    I, broad = math["I"], math["BROAD"]
    enclose, follow = math["matched_path"], math["follow"]

    def reference(admissions, repeats):
        canonical, mirror = admissions
        assert [entry["terminal_tag"] for entry in admissions] == [10, 4]
        for key in ("period", "ending"):
            assert mirror[key] == canonical[key].translate(SWAP)
        for entry in admissions:
            tag = entry["loop_tag"]
            assert follow(entry["root_entry"]) == tag == follow(entry["period"], tag)
            assert follow(entry["ending"], tag) == entry["terminal_tag"]
        word = canonical["period"] * repeats + canonical["ending"]
        _, states, _ = enclose(word, terminal, broad, c, e, passes=10)
        return word, states

    word_d, states_d = reference(inputs["admissions_D"], 36)
    word_e, states_e = reference(inputs["admissions_E"], 45)
    shared, gain = three_pair_gap.compare(word_d, states_d, word_e, states_e, terminal, c, e, 8)
    assert shared == 69
    lower = Q(gain.lo, GRID)
    assert lower > Q("4.46e-84")
    maps, cuts = {}, {}
    for word in inputs["frontier"]:
        ratios, states, _ = enclose(word, terminal, broad, c, e, passes=7)
        cuts[word] = ratios[0]
        shared, direct = three_pair_gap.compare(word_e, states_e, word, states, terminal, c, e, 1)
        assert shared >= 43
        via_d = Q(inputs["frontier_upper_over_D"][word]) - lower
        maps[word] = {
            "common_suffix_length": shared,
            "log_H_word_over_H_E_e105": [direct.lo, direct.hi],
            "upper_via_D": str(via_d),
            "combined_upper": str(min(via_d, Q(direct.hi, GRID))),
        }
    return [gain.lo, gain.hi], maps, cuts


def ratio_tables(cuts, math, c, e):
    def outward(box):
        return box.lo * SCALE // GRID, -(-box.hi * SCALE // GRID)

    follow, broad, gain = math["follow"], math["BROAD"], math["gain"]
    tags = [[follow(row, tag) for tag in range(16)] for row in ROWS]
    history = ["".join(rows) for n in range(4) for rows in product(ROWS, repeat=n)]
    assert Q(0) < Q(c.lo, GRID) <= Q(c.hi, GRID) < 1
    assert Q(math["gain"]("1", math["I"].make(math["M"]), c, e).hi, GRID) < Q(6, 5)
    assert Q(3, 4) * Q(6, 5)**(120 - 74) < 10**4
    hull = math["I"].make(0, 10**4)
    contexts = []
    for word in history:
        state = broad if word else (math["ZERO"],) * 3
        for row in word:
            _, image, *_ = math["row_data"](row, hull, state, c, e)
            state = tuple(math["intersect"](a, b) for a, b in zip(image, broad, strict=True))
        contexts.append([(history.index((word + row)[-3:]), *outward(gain(row, state[2], c, e)))
                         for row in ROWS])
    suffixes = {word: (outward(cut), [follow(word, tag) == 10 for tag in range(16)])
                for word, cut in cuts.items()}
    return tags, contexts, suffixes


def native_scan(cuts, terminal, strengths, math, census):
    """Enumerate every admitted cut through 85 with the homogeneous Pauli step."""
    first, last = 74, 85
    native_grid = census["GRID"]
    retention = census["qbox"](1 - strengths[1], 1 - strengths[0])
    step, follow = census["step"], math["follow"]
    # Comparison uses cross-products between grids, with positive x.
    cuts_by_tag = [[(word, 2 * cut.lo, 2 * cut.hi) for word, cut in cuts.items()
                    if follow(word, tag) == 10] for tag in range(16)]
    rows = {depth: {"counts_by_terminal_tag": {tag: 0 for tag in ROOTS.values()},
                    "cut_hits_by_terminal_tag": {tag: 0 for tag in ROOTS.values()},
                    "minimum_hit_terminal_separation": None} for depth in range(first, last + 1)}

    def visit(prefix, state, tags):
        depth = first + len(prefix)
        record = rows[depth]
        (xl, xu), (al, au), (bl, bu), _ = state
        assert xl > 0
        left, right = (al + bl) * GRID, (au + bu) * GRID
        for tag, physical_tag in zip(tags, ROOTS.values(), strict=True):
            matches = cuts_by_tag[tag]
            record["counts_by_terminal_tag"][physical_tag] += len(matches)
            for suffix, lo, hi in matches:
                if right < lo * xl or left > hi * xu:
                    continue
                record["cut_hits_by_terminal_tag"][physical_tag] += 1
                word = prefix + suffix
                physical = word if physical_tag == 10 else word.translate(SWAP)
                assert follow(physical) == physical_tag
                end = census["SEED"]
                for row in physical:
                    end = step(end, row, retention)
                (xl_end, xu_end), (al_end, au_end), (bl_end, bu_end), _ = end
                assert xl_end > 0
                separation = max(Q(terminal.lo, GRID) - Q(au_end + bu_end, 2 * xl_end),
                                 Q(al_end + bl_end, 2 * xu_end) - Q(terminal.hi, GRID))
                assert separation > 0, (physical, physical_tag)
                prev = record["minimum_hit_terminal_separation"]
                record["minimum_hit_terminal_separation"] = separation if prev is None else min(separation, prev)
        if depth < last:
            for row in ROWS:
                visit(prefix + row, step(state, row, retention), tuple(follow(row, t) for t in tags))

    assert native_grid == 2**256
    visit("", census["SEED"], tuple(ROOTS))
    for depth, record in rows.items():
        assert sum(record["counts_by_terminal_tag"].values()) == len(cuts) * 3**(depth - first)
        value = record["minimum_hit_terminal_separation"]
        record["minimum_hit_terminal_separation"] = str(value) if value is not None else None
    return rows


def main():
    if not __debug__:
        raise RuntimeError("Evidence replay requires enabled assertions")
    inputs = json.loads((HERE / "inputs.json").read_bytes())
    provenance = json.loads((HERE / "provenance.json").read_bytes())
    for filename, source in provenance["suppliers"].items():
        assert sha256((HERE / filename).read_bytes()).hexdigest() == source["local_sha256"], filename
    if len(sys.argv) != 2:
        raise SystemExit("Usage: replay.py TIGHT_GAP_REPORT.json")
    gap_path = Path(sys.argv[1])
    gap_bytes = gap_path.read_bytes()
    assert sha256(gap_bytes).hexdigest() == provenance["gap81_evidence_sha256"]
    gap = json.loads(gap_bytes)
    assert gap["grid_denominator"] == GRID
    inputs.update(
        admissions_D=gap["admitted_tails"]["D"],
        admissions_E=gap["admitted_tails"]["E"],
        frontier=[record["canonical"][0] for record in gap["frontier"]],
        frontier_upper_over_D={record["canonical"][0]: Q(record["upper_over_D_e105"], GRID)
                               for record in gap["frontier"]},
        strength=gap["closed_eta_bracket"],
        terminal_ratio_e105=gap["application_ratio_e105"],
    )
    assert all(record["canonical"][1] == 10
               and record["mirror"] == [record["canonical"][0].translate(SWAP), 4]
               for record in gap["frontier"])
    signed_budget.configure_grid(GRID)
    math, census = vars(signed_budget), vars(native_census)
    a, b = strengths = tuple(map(Q, inputs["strength"]))
    assert strengths == three_pair_gap.BRACKET
    I = math["I"]
    c = I.make(1 - b, 1 - a)
    e = (1 - c) / (1 + c)
    anchor = three_pair_gap.ANCHOR
    padding = 1 + 2 * (three_pair_gap.HIT_RADIUS + three_pair_gap.ANCHOR_RADIUS)
    terminal = I.make(anchor / padding, anchor * padding)
    assert [terminal.lo, terminal.hi] == inputs["terminal_ratio_e105"]
    frontier = inputs["frontier"]
    assert len(frontier) == len(set(frontier)) == 58 and {len(word) for word in frontier} == {74}
    assert set(frontier) == set(inputs["frontier_upper_over_D"])
    check_language(frontier, math["follow"], census)
    gain, signed_maps, cuts = signed_rebase(inputs, math, terminal, c, e)
    pruned = [word for word, bound in signed_maps.items() if Q(bound["combined_upper"]) <= 0]
    expected = inputs["r529_expected"]
    assert gain == gap["E_over_D"]["log_gain_e105"] == expected["log_E_over_D_e105"], gain
    assert pruned == expected["signed_pruned"] and len(pruned) == 29
    assert fingerprint(signed_maps) == expected["signed_suffix_maps_sha256"]
    tags, contexts, suffixes = ratio_tables(cuts, math, c, e)
    residual = {"finite_ratio_scan": inputs["r528_scan_by_depth"]}
    all_ratios = scan(84, 120, tags, contexts, list(suffixes.values()), residual)
    kept = [cut for word, cut in suffixes.items() if word not in pruned]
    signed_ratios = scan(84, 120, tags, contexts, kept, residual, len(pruned))
    assert fingerprint(all_ratios) == expected["ratio_only_depths_sha256"]
    assert fingerprint(signed_ratios) == expected["signed_ratio_depths_sha256"]
    direct = native_scan(cuts, terminal, strengths, math, census)
    for depth, record in direct.items():
        prior = inputs["r528_scan_by_depth"][str(depth)]
        assert {str(tag): count for tag, count in record["counts_by_terminal_tag"].items()} == prior["counts_by_terminal_tag"]
        assert sum(record["cut_hits_by_terminal_tag"].values()) == prior["cut_hits"], depth
    excluded = (set(inputs["inherited_excluded_depths"]) | direct.keys() |
                {d for d, row in all_ratios.items() if row["outcome"] == "excluded"})
    remaining = sorted(set(range(1, 121)) - excluded)
    assert remaining == expected["open_depths"] == [101, 104, 107, 110, 113, 116]
    assert set(range(1, 101)) <= excluded and 119 in excluded
    assert sorted(set(inputs["r528_original_open_depths"]) - excluded) == remaining
    result = {
        "conditional_excluded_depths": sorted(excluded),
        "inherited_excluded_depths": inputs["inherited_excluded_depths"],
        "remaining_depths_through_120": remaining,
        "terminal_ratio_e105": inputs["terminal_ratio_e105"],
        "eta_bracket": inputs["strength"],
        "root_to_physical_terminal_tag": ROOTS,
        "prefix_ratio_grid": SCALE,
        "signed_grid": GRID,
        "native_grid": census["GRID"],
        "signed": {"D": inputs["admissions_D"], "E": inputs["admissions_E"],
                   "log_E_over_D_e105": gain, "pruned_suffixes": pruned, "maps": signed_maps},
        "native_74_to_85": direct,
        "ratio_only_depths": all_ratios,
        "signed_ratio_depths": signed_ratios,
        "provenance_sha256": sha256((HERE / "provenance.json").read_bytes()).hexdigest(),
        "inputs_sha256": sha256((HERE / "inputs.json").read_bytes()).hexdigest(),
    }
    print(json.dumps(result, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
