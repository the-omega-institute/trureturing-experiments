"""Check coverage and report exact margins from the unmodified captures."""

from collections import Counter
from hashlib import sha256
from math import comb
from pathlib import Path
import json


HERE = Path(__file__).resolve().parent
CAPTURES = HERE / "captures"


def capture(name):
    paths = {kind: CAPTURES / f"{name}.{kind}" for kind in ("stdout", "stderr", "exit")}
    payload = {kind: path.read_bytes() for kind, path in paths.items()}
    assert payload["exit"] == b"0\n"
    if name != "signed130-fast":
        assert payload["stderr"] == b""
    metadata = {
        "exit_code": 0,
        "paths": {kind: str(path) for kind, path in paths.items()},
        "sha256": {kind: sha256(raw).hexdigest() for kind, raw in payload.items()},
    }
    return json.loads(payload["stdout"]), metadata


def main():
    assert __debug__
    names = ("ratio130", "signed130-79", "signed130", "signed130-fast")
    pairs = {name: capture(name) for name in names}
    ratio, preview, signed, compared = (pairs[name][0] for name in names)
    assert compared == signed
    assert (CAPTURES / "signed130.stdout").read_bytes() == (CAPTURES / "signed130-fast.stdout").read_bytes()
    assert ratio["depth"] == signed["depth"] == 130
    assert ratio["depth129_control_matches_archive"] and signed["max_suffix"] == 130
    assert signed["ratio_stdout_sha256"] == pairs["ratio130"][1]["sha256"]["stdout"]
    assert sum(ratio["prefix_tag_counts"].values()) == 3**56
    assert ratio["suffix_pairs"] == 58 and ratio["physical_terminal_tag"] == 4
    assert ratio["tag_actions_checked"] == 1856
    assert ratio["grouped"]["full_join_count"] == 58 * 3**56
    overlaps = Counter()
    for item in ratio["overlap_classes"]:
        word, context = item["physical_suffix"], item["prefix_context"]
        k = item["prefix_centers"]
        assert len(word) == 74 and word.endswith("231")
        assert k + word.count("3") == 44 and len(context) == 3
        lo, hi = item["terminal_ratio_numerators"]
        a, b = ratio["closed_window_numerators"]
        assert lo <= b and a <= hi
        free_centers = k - context.count("3")
        assert item["joins"] == comb(53, free_centers) * 2**(53 - free_centers)
        overlaps[word] += item["joins"]
    assert len(overlaps) == 58 and len(ratio["overlap_classes"]) == 1566
    assert sum(overlaps.values()) == ratio["grouped"]["joins_by_position"]["overlap"]

    archived_signs = signed["archived_signed_upper_e105"]
    removed = signed["archived_signed_removed_joins"]
    assert set(archived_signs) == set(overlaps)
    assert removed == {word: overlaps[word] for word, upper in archived_signs.items() if upper < 0}
    assert len(removed) == 29 and all(archived_signs.values())
    roots = set(overlaps) - set(removed)
    tree = signed["tree"]
    pending = sorted(roots)
    visited = set()
    dispositions = Counter()
    raw_leaf_volume = 0
    signs, pivots, inlet_gaps = [], [], []
    guide = signed["comparator_guides"]["mirrored_127_guide"]["word"]
    while pending:
        word = pending.pop()
        assert word not in visited and 74 <= len(word) <= 130 and word[-74:] in roots
        visited.add(word)
        node = tree[word]
        kind = node["disposition"]
        dispositions[kind] += 1
        free_rows = 130 - len(word)
        free_centers = 44 - word.count("3")
        assert 0 <= free_centers <= free_rows
        assert 0 < node["ratio_overlapping_joins"] <= comb(free_rows, free_centers) * 2**(free_rows - free_centers)
        if len(word) == 74:
            assert node["ratio_overlapping_joins"] == overlaps[word]
        if kind == "split":
            assert free_rows > 0
            pending.extend(row + word for row in "123")
        else:
            raw_leaf_volume += 3**free_rows
            if kind == "inlet":
                assert node["inlet_gap_lower_e160"] > 0
                inlet_gaps.append(node["inlet_gap_lower_e160"])
            else:
                assert kind == "signed"
                bound = node["signed"]["mirrored_127_guide"]
                assert bound["contrast_e160"][0] <= bound["contrast_e160"][1] < 0
                assert bound["pivot_lower_e12"] > 0
                shared = bound["shared_rows"]
                assert 40 <= shared <= len(word) and guide.endswith(word[-shared:])
                signs.append(bound["contrast_e160"][1])
                pivots.append(bound["pivot_lower_e12"])
    assert visited == set(tree)
    assert raw_leaf_volume == len(roots) * 3**56
    assert dispositions == signed["tree_dispositions"] == {"split": 98, "signed": 216, "inlet": 9}
    assert signed["residual_joins_upper"] == 0 and signed["residual_suffix_joins_upper"] == {}
    assert preview["max_suffix"] == 79 and preview["tree_dispositions"]["open"] == 1

    return {
        "captures": {name: item[1] for name, item in pairs.items()},
        "ratio_classes": ratio["grouped"]["classes_by_position"],
        "ratio_joins": ratio["grouped"]["joins_by_position"],
        "ratio_cover_joins": ratio["grouped"]["full_join_count"],
        "archive_signed_removed_pairs": len(removed),
        "archive_signed_removed_overlapping_joins": sum(removed.values()),
        "archive_signed_largest_negative_upper_e105": max(archived_signs[word] for word in removed),
        "tree_nodes": len(tree),
        "tree_dispositions": dispositions,
        "tree_deepest_leaf": max(len(word) for word, node in tree.items() if node["disposition"] != "split"),
        "tree_leaf_volume_before_ratio_restriction": raw_leaf_volume,
        "largest_signed_upper_e160": max(signs),
        "smallest_pivot_lower_e12": min(pivots),
        "smallest_inlet_gap_lower_e160": min(inlet_gaps),
        "remaining_joins_upper": 0,
        "byte_identical_exact_division_replay": True,
    }


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=2, allow_nan=False))
