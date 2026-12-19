"""Audit the inclusive Pell endpoint using source ledgers and a direct ratio pass."""
import ast
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import comb
from pathlib import Path

EVIDENCE = Path("/tmp/ch39-8453-evidence")
R547 = EVIDENCE / "sshx-r547-rooted-bound-and-layer-cuts.V3UFkQuh"
RELOCATED = (EVIDENCE / "sshx-r546-physical-closure-and-sharper-bound.yxuCor1a"
             / "strict-119-port-audit/relocated case")
PHASE = EVIDENCE / "8453-depth124-phase-root.jHIPuDjY"
ORIGINAL = R547 / "depth119-to-122-endpoint"
ROWS = "123"
EXCHANGE = str.maketrans("12", "21")
GRID = 10**105
SCALE = 2**128
M = Q(137, 10000)
T = Q(196, 25)
DEPTHS = range(119, 125)
PINNED = RELOCATED / "pinned"
PINS = {
    ORIGINAL / "endpoint-data.json": "7c8937dc2f3df2acef8ea6678dc950e057eed5ab77b8e56a883899f738d35d27",
    RELOCATED / "supplier/ch39-folded-pell-native-language.py": "f74f6971d261039df55f2c9f084964942fa3ee4aa513306ef15f9c60631d3f08",
    PINNED / "adaptive.json": "05ec03ccfd267830f2e2ed0e2ddef900e36939851773904a05193e6db1f394a1",
    PINNED / "three-pair.json": "c74a75784ff12e9af872588304049eca12af416db940991d784289c0af4b84da",
    PINNED / "tight-gap.json": "839827be782fb9acca00b8fcda316b52470c9fee778b5cf10eccbbb721eba23c",
    PINNED / "finite.json": "c5ae40b10c05ba2fe653cc29234240148939feee8c7eca0f6c9b8e591d847d09",
    PHASE / "landed-exact.json": "8ecaf15232d255f279f461099f61692ee103985b38c69ffe58ce6a0e16d8c74b",
    R547 / "port-phase-124-refinements/combined-data.json": "cc76eba54e17fc97c30c3f80c2613c2da9cf170ffbab51e700dcca2d2f16b2e9",
    R547 / "admitted-tail-after-2311/certificate.json": "575b10f09dddaee67ed23dbc64734e07d0f860ab23a13ffc7f5697f54833234a",
    R547 / "admitted-tail-after-2311/word-cut.json": "f9f7bdc512ad39e346f906036804cd667df28dcca34c6006cab4a38b65bc4e9f",
}


def input_files():
    sources = {path: path.read_bytes() for path in PINS}
    for path, data in sources.items():
        assert sha256(data).hexdigest() == PINS[path], path
    return sources


def partition(records, roots, field, maximum):
    by_word = {record[field]: record for record in records}
    assert len(by_word) == len(records)
    pending = list(roots)
    leaves = []
    split_lengths = []
    while pending:
        word = pending.pop()
        record = by_word.pop(word)
        assert len(word) <= maximum
        if record["disposition"] == "split":
            assert len(word) < maximum
            split_lengths.append(len(word))
            pending.extend(row + word for row in ROWS)
        else:
            leaves.append(record)
    assert not by_word
    return leaves, max(split_lengths)


def signed_cover(three, tight, finite, adaptive):
    bracket = tuple(map(Q, adaptive["open_eta_bracket"]))
    for report, key in ((three, "closed_eta_bracket"), (tight, "closed_eta_bracket"),
                        (finite, "eta_bracket")):
        assert tuple(map(Q, report[key])) == bracket
    assert adaptive["witness_lower_excess_e80"] > 0
    assert max(adaptive["upper_excess_e80"].values()) < 0

    first, first_split = partition(three["predecessor_partition"], ROWS, "prepend", 9)
    assert {row["disposition"] for row in first} == {"excluded", "frontier"}
    bounds_a = [row["log_gain_over_A_e105"][1] for row in first
                if row["disposition"] == "excluded"]
    compared = {row["prepend"]: row for row in three["comparison_ledger"]}
    assert len(compared) == len(three["comparison_ledger"]) == 172
    assert set(compared) == {row["prepend"] for row in first
                             if row["disposition"] == "frontier"}
    same_ratio = three["same_ratio_log_gains_e105"]
    assert min(same_ratio["B/A"][0], same_ratio["C/B"][0]) > 0
    bounds_c = [row.get("final_upper_e105", row["rebased_upper_e105"])
                for row in compared.values() if row["disposition"] != "open"]
    roots = {entry["canonical"][0]: entry["signed_log_gain_upper_e105"]
             for entry in three["tagged_pairs"]}
    v = "2311322311322311322311322312312312132132"
    assert roots == {p + v: row["final_upper_e105"] for p, row in compared.items()
                     if row["disposition"] == "open"}
    assert len(roots) == 3
    for root in roots:
        assert len(root) == 49
    gain = Q(max(roots.values()), GRID)
    radius, anchor_radius = Q("4.627e-29"), Q("3.4e-42")
    assert gain == Q(three["maximum_signed_log_gain_upper"])
    assert Q(20, 3) * gain < radius**2
    optimizer = three["optimizer"]
    lo, hi = map(lambda n: Q(n, GRID), optimizer["slope_e105"]["C"])
    assert Q(optimizer["log_radius_upper"]) == anchor_radius
    assert -Q(3, 10) * anchor_radius < lo <= hi < 0
    reference = Q(optimizer["anchor"])
    padding = 1 + 2 * (radius + anchor_radius)
    exact_j = reference / padding, reference * padding
    j_numerators = quantize(*exact_j, GRID)
    window = tuple(Q(n, GRID) for n in j_numerators)
    assert list(j_numerators) == three["necessary_native_ratio_e105"]
    assert list(j_numerators) == tight["application_ratio_e105"] == finite["terminal_ratio_e105"]

    last, last_split = partition(tight["cover_rows"], roots, "suffix", 74)
    assert {row["disposition"] for row in last} == {"exclude", "frontier"}
    bounds_d = [row["upper_over_D_e105"] for row in last if row["disposition"] == "exclude"]
    cuts = bounds_a, bounds_c, bounds_d
    assert [len(bounds) for bounds in cuts] == [39, 169, 107]
    assert all(max(bounds) < 0 for bounds in cuts)
    frontier = {row["suffix"] for row in last if row["disposition"] == "frontier"}
    assert len(frontier) == 58 and {len(word) for word in frontier} == {74}
    frontier_records = {row["canonical"][0]: row for row in tight["frontier"]}
    signed = finite["signed"]
    assert set(frontier_records) == set(signed["maps"]) == frontier
    e_over_d = tight["E_over_D"]["log_gain_e105"]
    assert e_over_d == signed["log_E_over_D_e105"] and e_over_d[0] > 0
    bounds_e = {}
    for word, record in frontier_records.items():
        assert record["canonical"] == [word, 10]
        assert record["mirror"] == [word.translate(EXCHANGE), 4]
        rebased = record["upper_over_D_e105"] - e_over_d[0]
        assert rebased == record["upper_over_E_e105"]
        direct = signed["maps"][word]["log_H_word_over_H_E_e105"][1]
        bounds_e[word] = min(rebased, direct)
        assert Q(bounds_e[word], GRID) == Q(signed["maps"][word]["combined_upper"])
    removed = {word for word, upper in bounds_e.items() if upper < 0}
    assert len(removed) == 29 and removed == set(signed["pruned_suffixes"])
    assert all(bounds_e[word] > 0 for word in frontier - removed)
    return bracket, window, frontier, removed, {
        "adaptive_lower_witness_e80": adaptive["witness_lower_excess_e80"],
        "adaptive_upper_components_e80": adaptive["upper_excess_e80"],
        "canonical_early_suffix": v,
        "strict_cut_counts": [len(bounds) for bounds in cuts],
        "strict_cut_maxima_e105": [max(bounds) for bounds in cuts],
        "max_split_lengths": [len(v) + first_split, last_split],
        "remaining_upper_over_C_e105": max(roots.values()),
        "closed_ratio_window_e105": j_numerators,
        "R529_strict_cut_count": len(removed),
        "R529_max_negative_e105": max(bounds_e[word] for word in removed),
        "R529_zero_count": sum(upper == 0 for upper in bounds_e.values()),
    }


def read_dfa(data):
    tables = {}
    for node in ast.parse(data).body:
        if isinstance(node, ast.Assign):
            target = node.targets[0]
            if isinstance(target, ast.Name) and target.id in {"TRANSITIONS", "ACCEPTING"}:
                tables[target.id] = ast.literal_eval(node.value)
    return tables["TRANSITIONS"], tables["ACCEPTING"]


def follow(table, word, tag):
    for row in word:
        tag = table[tag][int(row) - 1]
    return tag


def native_census(table, accepting, frontier, three, tight):
    even = {0, 4, 5, 6, 7, 8, 14, 15}
    assert len(table) == 16 and all(len(edges) == 3 for edges in table)
    assert all(0 <= end < 16 and (start in even) != (end in even)
               for start, edges in enumerate(table) for end in edges)
    assert accepting == {0, 2, 4, 10}
    for word in frontier:
        assert word.endswith("132") and word.translate(EXCHANGE).endswith("231")
        for tag in range(16):
            assert follow(table, word, tag) == (14 if tag in even else 10)
            assert follow(table, word.translate(EXCHANGE), tag) == (4 if tag in even else 9)
    assert [follow(table, "122"[:i], 0) for i in range(4)] == [0, 1, 5, 10]

    for orientations in tight["admitted_tails"].values():
        for row in orientations:
            loop, tag = row["loop_tag"], row["terminal_tag"]
            assert follow(table, row["root_entry"], 0) == loop
            assert follow(table, row["period"], loop) == loop
            assert follow(table, row["ending"], loop) == tag and tag in {4, 10}
    for row in three["profiles"].values():
        for access, exchange, tag in (("root_access", False, 10),
                                      ("mirror_root_access", True, 4)):
            loop = follow(table, row[access], 0)
            period, ending = row["period"], row["ending"]
            if exchange:
                period, ending = period.translate(EXCHANGE), ending.translate(EXCHANGE)
            else:
                assert loop == row["loop_tag"]
            assert follow(table, period, loop) == loop
            assert follow(table, ending, loop) == tag

    census = {}
    counts, seen = [1] + [0]*15, {0}
    for length in range(1, 51):
        updated = [0]*16
        for start, edges in enumerate(table):
            for end in edges:
                updated[end] += counts[start]
        counts = updated
        active = {tag for tag, count in enumerate(counts) if count}
        seen |= active
        assert all((tag in even) == (length % 2 == 0) for tag in active)
        assert sum(counts) == 3**length
        if length + 74 in DEPTHS:
            census[length + 74] = {str(tag): counts[tag] for tag in sorted(active)}
    assert seen == set(range(16))
    return census


def quantize(low, high, scale=SCALE):
    assert low <= high
    return (low*scale).__floor__(), (high*scale).__ceil__()


def phi(e, v):
    return (e+v)/(1+e*v)


def invariant_checks(strength):
    eta_lo, eta_hi = strength
    e_lo, e_hi = (eta/(2-eta) for eta in strength)
    c_lo = 1-eta_hi
    low_ad = min(c_lo, (1-e_hi)/(1+e_hi*M), (1-e_hi*M)/(1+e_hi*M))
    assert Q(15, 16)*low_ad**2 >= Q(3, 5)
    assert (1+e_hi*M)**2 < Q(5, 3)
    assert 0 < M < e_lo <= e_hi < 1 and phi(e_hi, M)**2 <= M
    assert Q(16257, 20000) <= c_lo < 1-eta_lo <= Q(203233, 250000)
    return (e_lo, e_hi)


def gain_table(strength):
    e_lo, e_hi = invariant_checks(strength)
    cache = {}
    for length in range(4):
        for symbols in product(ROWS, repeat=length):
            context = "".join(symbols)
            lo, hi = (-M, M) if length == 3 else (Q(0), Q(0))
            for row in context:
                if row == "3":
                    lo, hi = min(0, M*lo), max(0, M*hi)
                else:
                    signed_lo, signed_hi = (lo, hi) if row == "1" else (-hi, -lo)
                    assert -e_lo < signed_lo <= signed_hi < 1
                    a = phi(e_lo, Q(0))*phi(e_lo, signed_lo)
                    b = phi(e_hi, M)*phi(e_hi, signed_hi)
                    lo, hi = (a, b) if row == "1" else (-b, -a)
                lo, hi = max(-M, lo), min(M, hi)
            cache[context] = {
                "1": quantize((1+e_lo*lo)/(1-e_lo), (1+e_hi*hi)/(1-e_hi)),
                "2": quantize((1-e_lo*hi)/(1-e_lo), (1-e_hi*lo)/(1-e_hi)),
                "3": quantize(1-strength[1], 1-strength[0]),
            }
    assert all(0 < low <= high for gains in cache.values() for low, high in gains.values())
    return cache


def advance(lo, hi, gain):
    return lo*gain[0]//SCALE, -(-hi*gain[1]//SCALE)


def prefix_boxes(gains):
    boxes = {(0, ""): (*quantize(Q(3, 4), Q(3, 4)), 1)}
    for length in range(1, 51):
        updated = {}
        for (centers, context), (lo, hi, count) in boxes.items():
            for row in ROWS:
                key = centers + (row == "3"), (context + row)[-3:]
                a, b = advance(lo, hi, gains[context][row])
                if key in updated:
                    old_a, old_b, old_count = updated[key]
                    a, b, total = min(a, old_a), max(b, old_b), count + old_count
                else:
                    total = count
                updated[key] = a, b, total
        boxes = updated
        if length+74 in DEPTHS:
            for (k, context), (_, _, count) in boxes.items():
                assert count == comb(length-3, k-context.count("3")) * 2**(length-3-k+context.count("3"))
            assert sum(box[-1] for box in boxes.values()) == 3**length
            yield length+74, boxes


def screen(depth, boxes, frontier, gains, target, archived):
    joined = Counter()
    classes = Counter()
    by_suffix = {}
    gap = None
    for canonical in sorted(frontier):
        physical = canonical if depth % 2 else canonical.translate(EXCHANGE)
        suffix_counts = Counter()
        suffix_classes = Counter()
        overlap_counts = set()
        for (k, context), (lo, hi, count) in boxes.items():
            for row in physical:
                lo, hi = advance(lo, hi, gains[context][row])
                context = (context + row)[-3:]
            if hi < target[0]:
                side, distance = "below", target[0]-hi
            elif lo > target[1]:
                side, distance = "above", lo-target[1]
            else:
                side, distance = "overlap", 0
                overlap_counts.add(k + physical.count("3"))
            suffix_counts[side] += count
            suffix_classes[side] += 1
            gap = distance if gap is None else min(gap, distance)
        assert sum(suffix_counts.values()) == 3**(depth-74)
        original = archived["per_suffix"][canonical]
        assert dict(suffix_counts) == original["joins"]
        assert dict(suffix_classes) == original["classes"]
        assert sorted(overlap_counts) == original["overlapping_total_center_counts"]
        by_suffix[physical] = dict(suffix_classes)
        joined.update(suffix_counts)
        classes.update(suffix_classes)
    assert sum(joined.values()) == len(frontier)*3**(depth-74)
    assert sum(classes.values()) == len(frontier)*len(boxes)
    if depth < 124:
        assert classes["overlap"] == 0 and gap > 0
    return {
        "classes": dict(classes),
        "covered_joins": sum(joined.values()),
        "joins": dict(joined),
        "minimum_direct_gap_numerator": gap,
        "minimum_original_gap_numerator": archived["minimum_gap_numerator"],
        "terminal_tag": 10 if depth % 2 else 4,
    }, by_suffix


def fixed_end_phase_counts(end, centers):
    """Count 50-row prefixes with the required ending and phase marks."""
    dp = {(0, 0, 0, "", False): 1}
    for symbols in [ROWS]*(50-len(end)) + list(end):
        updated = defaultdict(int)
        for (n, z, u, last_side, adjacent), count in dp.items():
            for row in symbols:
                if row == "3":
                    if n < centers:
                        updated[n+1, z, u, last_side, False] += count
                else:
                    updated[n, z+adjacent, u+(adjacent and last_side == row),
                            row, True] += count
        dp = updated
    result = Counter()
    for (n, z, u, _, _), count in dp.items():
        if n == centers:
            result[z, u] += count
    assert sum(result.values()) == comb(50-len(end), centers-end.count("3")) * 2**(
        50-len(end)-centers+end.count("3"))
    return result


def phase_summary(phase, refined, edit, cut, frontier, removed, depth124, strength):
    preliminary = phase["depth_124"]
    assert tuple(map(Q, phase["scope"]["eta_closed_bracket"])) == strength
    assert set(preliminary["retained_by_canonical_suffix"]) == frontier - removed
    assert preliminary["after_disjoint_run_cuts_upper"] == 38377936
    assert refined["physical_terminal_tag"] == 4
    assert refined["center_count"] == 42 and refined["cut_row"] == 50
    cells = refined["residual_cells"]
    assert len({(word, z, u) for word, z, u, _ in cells}) == len(cells) == 38
    listed = defaultdict(list)
    for word, z, u, count in cells:
        assert word.translate(EXCHANGE) in set(preliminary["retained_by_canonical_suffix"])
        k = 42-word.count("3")
        m = 50-k
        assert count == 2**(m-z)*comb(m-1, z)*comb(k+1, m-z)*comb(z, u)
        assert depth124[word]["overlap"] > 0
        listed[word].append((z, u, count))
    assert len(listed) == 16 and sum(row[-1] for row in cells) == 34114754
    assert sum(depth124[word]["overlap"] for word in listed) == 397
    assert tuple(map(Q, edit["eta_closed"])) == strength
    checkpoint = edit["crossing_checkpoint"]
    assert strength[0] < Q(checkpoint["F_upper"]) < Q(checkpoint["eta_trial"]) < strength[1]
    assert checkpoint["profile_excess_lower_e105"] > 0
    word_cut = cut["word_cut"]
    assert word_cut["squared_deficit_at_tau_lower_e105"] > 0
    physical = word_cut["suffix"]
    assert len(physical) == 78 and physical.translate(EXCHANGE) == word_cut["mirror"]
    suffix = physical[-74:]
    assert suffix in listed and word_cut["mirror"][-74:] not in listed
    prefix_end = physical[:-74]
    phase_counts = fixed_end_phase_counts(prefix_end, 42-suffix.count("3"))
    deductions = []
    remaining = []
    for word, z, u, count in cells:
        excluded = phase_counts[z, u] if word == suffix else 0
        assert count >= excluded
        if excluded:
            deductions.append([word, z, u, excluded])
        if count > excluded:
            remaining.append([word, z, u, count-excluded])
    return {
        "landed_conditional_ceiling": preliminary["after_disjoint_run_cuts_upper"],
        "audited_conditional_ceiling": sum(row[-1] for row in cells),
        "residual_cells_by_physical_suffix": dict(listed),
        "coarse_overlaps_on_residual_suffix_projection": sum(depth124[word]["overlap"] for word in listed),
        "strict_tail_witness_eta": checkpoint["eta_trial"],
        "strict_tail_witness_lower_excess_e105": checkpoint["profile_excess_lower_e105"],
        "row_47_edit_cut_prefix_end": prefix_end,
        "row_47_edit_cut_deductions": deductions,
        "conditional_ceiling_after_row_47_edit_cut": sum(row[-1] for row in remaining),
        "remaining_cells_after_row_47_edit_cut": remaining,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    sources = input_files()
    original = json.loads(sources[ORIGINAL / "endpoint-data.json"])
    three, tight, finite, adaptive = (json.loads(sources[PINNED / (name+".json")])
                                    for name in ("three-pair", "tight-gap", "finite", "adaptive"))
    strength, ratio, frontier, removed, ledger = signed_cover(three, tight, finite, adaptive)
    table, accepting = read_dfa(sources[RELOCATED / "supplier/ch39-folded-pell-native-language.py"])
    census = native_census(table, accepting, frontier, three, tight)
    assert {str(depth): tags for depth, tags in census.items()} == original["native"]["prefix_tag_counts"]
    target = quantize(*ratio)
    assert list(target) == original["terminal_window_numerators"]
    gains = gain_table(strength)
    results = {}
    for depth, boxes in prefix_boxes(gains):
        results[depth], by_suffix = screen(depth, boxes, frontier, gains, target,
                                           original["screens"][str(depth)])
    assert results[124]["classes"]["overlap"] == 1180
    phase, refined, edit, cut = (json.loads(sources[path]) for path in (
        PHASE / "landed-exact.json",
        R547 / "port-phase-124-refinements/combined-data.json",
        R547 / "admitted-tail-after-2311/certificate.json",
        R547 / "admitted-tail-after-2311/word-cut.json",
    ))
    receipt = {
        "dyadic_denominator": SCALE,
        "strength_bracket": list(map(str, strength)),
        "terminal_window_dyadic": target,
        "signed_localization": ledger,
        "suffix_start_checks": 58*2*16,
        "native_prefix_counts": census,
        "ratio_screens": results,
        "remaining_depth_124": phase_summary(phase, refined, edit, cut, frontier, removed, by_suffix, strength),
        "input_sha256": {str(path): value for path, value in PINS.items()},
    }
    print(json.dumps(receipt, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
