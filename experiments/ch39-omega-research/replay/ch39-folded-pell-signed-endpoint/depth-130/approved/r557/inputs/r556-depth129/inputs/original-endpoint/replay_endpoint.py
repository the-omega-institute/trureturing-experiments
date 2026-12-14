"""Verify the inclusive finite ratio screen and its first remaining depth."""

import ast
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


EVIDENCE = Path("/tmp/ch39-8453-evidence")
R546 = EVIDENCE / "sshx-r546-physical-closure-and-sharper-bound.yxuCor1a"
AUDIT = R546 / "strict-119-port-audit"
RELOCATED = AUDIT / "relocated case"
PHASE = EVIDENCE / "8453-depth124-phase-root.jHIPuDjY"
SUFFIX122 = (
    EVIDENCE / "8453-pell-suffix122-root.eLooC63B" / "landed-exact.TO5mqOJc"
    / "experiments/ch39-omega-research/replay/ch39-folded-pell-suffix122"
)
PINS = {
    AUDIT / "audit.py": "b7d73130ae2e31da264590460b67c05223e1298ba2ac709a1a6fe531103c048b",
    AUDIT / "review-envelope.json": "748de955094a70e41466c6c2216de405588e5bbc3aafb344bdcf15a110408754",
    RELOCATED / "pinned/three-pair.json": "c74a75784ff12e9af872588304049eca12af416db940991d784289c0af4b84da",
    RELOCATED / "pinned/tight-gap.json": "839827be782fb9acca00b8fcda316b52470c9fee778b5cf10eccbbb721eba23c",
    RELOCATED / "pinned/adaptive.json": "05ec03ccfd267830f2e2ed0e2ddef900e36939851773904a05193e6db1f394a1",
    RELOCATED / "pinned/finite.json": "c5ae40b10c05ba2fe653cc29234240148939feee8c7eca0f6c9b8e591d847d09",
    RELOCATED / "pinned/port-119.json": "b26dafc4f631bd0f9886ae4f0ff939a893fcfab26f66ec317aef894b724ba5d3",
    RELOCATED / "supplier/ch39-folded-pell-native-language.py": "f74f6971d261039df55f2c9f084964942fa3ee4aa513306ef15f9c60631d3f08",
    PHASE / "landed-exact.json": "8ecaf15232d255f279f461099f61692ee103985b38c69ffe58ce6a0e16d8c74b",
    PHASE / "merge-after.json": "15d6d15cbcb3810b7e7ac5c719dad6ed2dd476b88c90e924dfcd2114cf4089a5",
    R546 / "phase-124-next-classes/audit-data.json": "0402cec2fdbc9eccd009ac22435db5f6c39d60c6d9405b32faf76d7502f9967a",
    SUFFIX122 / "README.md": "e44e97db98f35e2212a1c715918def7c5d3225fd0ae073f7240eb2db0e5e8925",
}
SWAP = str.maketrans("12", "21")
ROWS = "123"
DEPTHS = tuple(range(119, 125))
SCALE = 2**128


def checked_inputs():
    data = {path: path.read_bytes() for path in PINS}
    for path, digest in PINS.items():
        assert sha256(data[path]).hexdigest() == digest, path
    return data


def native_tables(source):
    """Read only the literal native DFA tables."""
    names = {"TRANSITIONS", "ACCEPTING"}
    tables = {
        node.targets[0].id: ast.literal_eval(node.value)
        for node in ast.parse(source).body
        if isinstance(node, ast.Assign)
        and isinstance(node.targets[0], ast.Name)
        and node.targets[0].id in names
    }
    return tables["TRANSITIONS"], tables["ACCEPTING"]


def native_census(tables, frontier):
    transitions, accepting = tables
    parity = {0: 0}
    pending = [0]
    for start in pending:
        for end in transitions[start]:
            if end not in parity:
                parity[end] = 1 - parity[start]
                pending.append(end)
            assert parity[end] == 1 - parity[start]
    assert len(parity) == len(transitions) == 16
    assert accepting == {0, 2, 4, 10}

    def follow(word, tag):
        for row in word:
            tag = transitions[tag][int(row) - 1]
        return tag

    for suffix in frontier:
        for tag, odd in parity.items():
            assert follow(suffix, tag) == (10 if odd else 14)
            assert follow(suffix.translate(SWAP), tag) == (9 if odd else 4)
    assert {suffix[-3:] for suffix in frontier} == {"132"}
    assert {suffix.translate(SWAP)[-3:] for suffix in frontier} == {"231"}
    assert [follow("122"[:i], 0) for i in range(4)] == [0, 1, 5, 10]

    census = {}
    counts = Counter({0: 1})
    for rows in range(1, max(DEPTHS) - 74 + 1):
        next_counts = Counter()
        for start, count in counts.items():
            for end in transitions[start]:
                next_counts[end] += count
        counts = next_counts
        assert sum(counts.values()) == 3**rows
        assert all(parity[tag] == rows % 2 for tag in counts)
        if rows + 74 in DEPTHS:
            census[rows + 74] = dict(sorted(counts.items()))
    return census, sorted(tag for tag, odd in parity.items() if not odd)


def suffix_factors(frontier, gains, multiply):
    """Bound a suffix multiplier from each of the 27 inlet contexts."""
    contexts = sorted({context for context, _ in gains if len(context) == 3})
    assert len(contexts) == 27
    factors = {}
    for canonical in frontier:
        for suffix in (canonical, canonical.translate(SWAP)):
            per_context = {}
            for inlet_context in contexts:
                interval = (SCALE, SCALE)
                context = inlet_context
                for row in suffix:
                    interval = multiply(interval, gains[context, row])
                    context = (context + row)[-3:]
                per_context[inlet_context] = interval
            factors[suffix] = per_context
    return factors


def screen(depth, frontier, layer, target, factors, multiply):
    result = {}
    for canonical in frontier:
        suffix = canonical if depth % 2 else canonical.translate(SWAP)
        mass = Counter()
        class_counts = Counter()
        nearest = None
        overlapping_centers = set()
        for (centers, context), (box, multiplicity) in layer.items():
            low, high = multiply(box, factors[suffix][context])
            if high < target[0]:
                side, distance = "below", target[0] - high
            elif low > target[1]:
                side, distance = "above", low - target[1]
            else:
                side, distance = "overlap", 0
                overlapping_centers.add(centers + suffix.count("3"))
            mass[side] += multiplicity
            class_counts[side] += 1
            witness = (distance, centers, context, low, high, multiplicity)
            if nearest is None or witness < nearest:
                nearest = witness
        assert sum(mass.values()) == 3**(depth - 74)
        result[canonical] = {
            "joins": dict(mass),
            "classes": dict(class_counts),
            "nearest": nearest,
            "overlapping_total_center_counts": sorted(overlapping_centers),
        }
    joins, classes = Counter(), Counter()
    for entry in result.values():
        joins.update(entry["joins"])
        classes.update(entry["classes"])
    return {
        "physical_tag": 10 if depth % 2 else 4,
        "prefix_rows": depth - 74,
        "full_join_count": len(frontier) * 3**(depth - 74),
        "joins_by_position": dict(joins),
        "classes_by_position": dict(classes),
        "minimum_gap_numerator": min(entry["nearest"][0] for entry in result.values()),
        "per_suffix": result,
    }


def phase_frontier(inputs, finite, frontier, depth_124, bracket):
    receipt = json.loads(inputs[PHASE / "landed-exact.json"])
    merge = json.loads(inputs[PHASE / "merge-after.json"])
    assert merge["merged"] and merge["number"] == 3807
    assert tuple(map(Q, receipt["scope"]["eta_closed_bracket"])) == bracket
    assert receipt["tag_parity"]["physical_mirror_even_tag"] == 4
    assert receipt["tag_parity"]["suffix_start_checks"] == 58 * 2 * 16
    archive = receipt["depth_124"]
    assert archive["frontier_pairs"] == 58 and archive["center_count"] == 42
    assert set(archive["retained_by_canonical_suffix"]) <= set(frontier)
    assert archive["after_disjoint_run_cuts_upper"] == 38377936

    signed = {word: Q(record["combined_upper"])
              for word, record in finite["signed"]["maps"].items()}
    assert set(signed) == set(frontier)
    removed = {word for word in signed if signed[word] < 0}
    assert removed == set(finite["signed"]["pruned_suffixes"])
    assert len(removed) == 29 and all(signed[word] > 0 for word in set(signed) - removed)
    assert set(archive["retained_by_canonical_suffix"]) == set(signed) - removed
    signed_max = max(signed[word] for word in removed)
    assert (signed_max * 10**105).denominator == 1

    prior = json.loads(inputs[R546 / "phase-124-next-classes/audit-data.json"])
    ledger, bell = prior["ledger"], prior["bell"]
    assert prior["PR_3807_landed"] == merge["merge_commit_sha"]
    assert ledger["after_3807"] == archive["after_disjoint_run_cuts_upper"]
    assert ledger["conditional_ceiling"] == 34114754 and ledger["suffix_pairs"] == 16
    assert bell["independent_uniform"]["contrast_e100"] == bell["replayed_r545_uniform"]["H_word_minus_H_L_e100"]
    assert bell["independent_uniform"]["contrast_e100"][1] < 0
    remaining = defaultdict(list)
    for physical, zero, same, count in ledger["remaining_cells"]:
        remaining[physical].append([zero, same, count])
    assert len(remaining) == 16
    assert sum(count for cells in remaining.values() for _, _, count in cells) == ledger["conditional_ceiling"]
    residual = {}
    for physical, cells in sorted(remaining.items()):
        canonical = physical.translate(SWAP)
        assert canonical in archive["retained_by_canonical_suffix"]
        row = depth_124["per_suffix"][canonical]
        assert row["classes"]["overlap"] > 0 and row["overlapping_total_center_counts"] == [42]
        residual[physical] = {"archived_phase_cells": cells,
                              "coarse_overlapping_classes": row["classes"]["overlap"]}
    return {
        "landed_merge": merge["merge_commit_sha"],
        "strictly_negative_R529_count": len(removed),
        "largest_negative_R529_numerator_e105": int(signed_max * 10**105),
        "zero_R529_uppers": 0,
        "landed_residual_upper": archive["after_disjoint_run_cuts_upper"],
        "prior_audited_residual_upper": ledger["conditional_ceiling"],
        "remaining_physical_suffixes": residual,
    }


def main():
    if not __debug__:
        raise RuntimeError("Replay requires assertions.")
    inputs = checked_inputs()
    previous = run_path(str(AUDIT / "audit.py"))
    approved = json.loads(inputs[AUDIT / "review-envelope.json"])["conclusion"]
    assert approved["verdict"] == "approve"
    three, tight, adaptive, finite, port = (
        json.loads(inputs[RELOCATED / "pinned" / (name + ".json")])
        for name in ("three-pair", "tight-gap", "adaptive", "finite", "port-119")
    )
    bracket = tuple(map(Q, tight["closed_eta_bracket"]))
    assert bracket == tuple(map(Q, adaptive["open_eta_bracket"]))
    assert adaptive["witness_lower_excess_e80"] > 0
    assert max(adaptive["upper_excess_e80"].values()) < 0
    assert tight["application_ratio_e105"] == three["necessary_native_ratio_e105"]
    window = tuple(Q(x, 10**105) for x in tight["application_ratio_e105"])
    target = previous["floor_box"](*window)
    assert list(target) == port["terminal_window_e128_binary"]
    frontier = sorted(item["canonical"][0] for item in tight["frontier"])
    assert len(set(frontier)) == 58 and {len(word) for word in frontier} == {74}
    assert set(frontier) == set(port["per_suffix"])
    dfa = native_tables(inputs[RELOCATED / "supplier/ch39-folded-pell-native-language.py"])
    counts, even = native_census(dfa, frontier)

    cache = previous["gains"](bracket)
    multiply = previous["multiply"]
    factors = suffix_factors(frontier, cache, multiply)
    layers = previous["prefix_layers"]({depth - 74 for depth in DEPTHS}, cache)
    results = {depth: screen(depth, frontier, layers[depth - 74], target, factors, multiply)
               for depth in DEPTHS}
    for depth, data in results.items():
        assert sum(data["joins_by_position"].values()) == data["full_join_count"]
        assert sum(data["classes_by_position"].values()) == 58 * len(layers[depth - 74])
    for canonical in frontier:
        assert results[119]["per_suffix"][canonical]["joins"] == port["per_suffix"][canonical]["joins_by_side"]
    assert all(results[depth]["minimum_gap_numerator"] > 0 for depth in range(119, 124))
    assert results[124]["classes_by_position"]["overlap"] == 1180
    phase = phase_frontier(inputs, finite, frontier, results[124], bracket)

    retention = (1 - bracket[1], 1 - bracket[0])
    assert Q(81, 100) < retention[0] < retention[1] < Q(163, 200)
    assert retention[1] < Q("0.819160")
    assert Q(2799, 1000)**2 < Q(196, 25)
    print(json.dumps({
        "dyadic_denominator": SCALE,
        "terminal_window_numerators": target,
        "strength_bracket": list(map(str, bracket)),
        "native": {"even_tags": even, "prefix_tag_counts": counts, "suffix_start_checks": 1856},
        "strict_at_crossing_depths": list(range(119, 124)),
        "first_unresolved_depth_above_119_after_this_screen": 124,
        "screens": results,
        "depth_124_prior_phase_proof": phase,
        "inputs_sha256": {str(path): checksum for path, checksum in PINS.items()},
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
