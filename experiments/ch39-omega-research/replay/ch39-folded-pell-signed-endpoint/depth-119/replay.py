"""Verify strictness at the accepted Pell tail crossing at exact rooted depths."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
import json
from math import ceil, comb, floor
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SUFFIX_ROWS = 74
GRID = 2**128
MEMORY = 3


def check_frontier(three, gap, equality, signed, native):
    assert gap["grid_denominator"] == three["grid_denominator"] == signed.GRID
    suffix, early_cap = equality["check_early_localization"](
        {"closed_strength_bracket": gap["closed_eta_bracket"]}, three,
    )
    assert suffix == signed.V and len(suffix) == 40
    roots = equality["check_three_pair_cover"](three, gap, suffix)
    assert len(roots) == 3 and {len(root) for root in roots} == {49}

    leaves = defaultdict(set)
    kept = set()
    cut_uppers = []
    seen = set()
    for row in gap["cover_rows"]:
        word, disposition = row["suffix"], row["disposition"]
        assert word not in seen and set(word) <= set(native.ROWS)
        seen.add(word)
        if disposition == "split":
            assert len(word) < SUFFIX_ROWS
            continue
        leaves[word[-49:]].add(word)
        if disposition == "exclude":
            cut_uppers.append(row["upper_over_D_e105"])
        else:
            assert disposition == "frontier" and len(word) == SUFFIX_ROWS
            kept.add(word)
    assert set(leaves) == roots and len(cut_uppers) == 107 and max(cut_uppers) < 0
    for root in roots:
        equality["check_partition"](leaves[root], root, SUFFIX_ROWS)

    frontier = set()
    for entry in gap["frontier"]:
        word, tag = entry["canonical"]
        assert tag == 10 and entry["mirror"] == [word.translate(native.SWAP), 4]
        assert word not in frontier
        frontier.add(word)
    assert frontier == kept and len(frontier) == 58
    assert frontier.isdisjoint(word.translate(native.SWAP) for word in frontier)

    first = [row["log_gain_over_A_e105"][1] for row in three["predecessor_partition"]
             if row["disposition"] == "excluded"]
    second = [row.get("final_upper_e105", row["rebased_upper_e105"])
              for row in three["comparison_ledger"] if row["disposition"] != "open"]
    assert (len(first), len(second)) == (39, 169)
    return sorted(frontier), early_cap, [max(first), max(second), max(cut_uppers)]


def count_tags(native, rows):
    counts = Counter({0: 1})
    for _ in range(rows):
        following = Counter()
        for start, multiplicity in counts.items():
            for end in native.TRANSITIONS[start]:
                following[end] += multiplicity
        counts = following
    return counts


def check_language(frontier, three, gap, native, budget, signed, prefix_rows):
    assert native.ACCEPT == {0, 2, 4, 10}
    assert 0 in native.EVEN and (native.MIRROR[0], native.MIRROR[10]) == (2, 4)
    for start, edges in enumerate(native.TRANSITIONS):
        assert native.MIRROR[native.MIRROR[start]] == start
        for row, end in zip(native.ROWS, edges, strict=True):
            assert end == budget.follow(row, start)
            assert (start in native.EVEN) == (end in native.ODD)
            assert native.tagged(row.translate(native.SWAP), native.MIRROR[start]) == native.MIRROR[end]

    counts = count_tags(native, prefix_rows)
    prefix_tags = native.ODD if prefix_rows % 2 else native.EVEN
    assert counts.keys() == prefix_tags and sum(counts.values()) == 3**prefix_rows
    for word in frontier:
        mirror = word.translate(native.SWAP)
        for start in range(len(native.TRANSITIONS)):
            odd = start in native.ODD
            assert native.tagged(word, start) == (10 if odd else 14)
            assert native.tagged(mirror, start) == (9 if odd else 4)

    assert set(three["profiles"]) == set(signed.PROFILES) == {"A", "B", "C"}
    for name, profile in three["profiles"].items():
        assert tuple(profile[key] for key in ("period", "ending", "loop_tag",
                                              "root_access", "mirror_root_access")) == signed.PROFILES[name]
        signed.profile_word(name, 1)
    canonical, mirror = gap["admitted_tails"]["D"]
    for profile, tag in ((canonical, 10), (mirror, 4)):
        loop = profile["loop_tag"]
        assert profile["period"]
        assert native.tagged(profile["root_entry"]) == native.tagged(profile["period"], loop) == loop
        assert native.tagged(profile["ending"], loop) == profile["terminal_tag"] == tag
    assert mirror["loop_tag"] == native.MIRROR[canonical["loop_tag"]]
    assert all(canonical[key].translate(native.SWAP) == mirror[key] for key in ("period", "ending"))
    return counts


def context_gains(native, budget, c, e):
    one, zero = budget.ONE, budget.ZERO
    _, t_box, h_box = budget.BROAD
    gains = {}
    for length in range(MEMORY + 1):
        for rows in product(native.ROWS, repeat=length):
            h = h_box if length == MEMORY else zero
            for row in rows:
                # In row_data only the h image is needed, and it is independent of R and k.
                _, (_, _, h), *_ = budget.row_data(row, one, (zero, t_box, h), c, e)
            gains["".join(rows)] = {row: budget.gain(row, h, c, e) for row in native.ROWS}
    for word, factors in gains.items():
        for row, factor in factors.items():
            assert 0 < factor.lo <= factor.hi
            assert factor == gains[word.translate(native.SWAP)][row.translate(native.SWAP)]
    return gains


def prefix_classes(rows, gains, box, prefix_rows, layers=None):
    layer = {(0, ""): (box.make(Q(3, 4)), 1)}
    if layers is not None:
        layers.append(layer)
    for _ in range(prefix_rows):
        following = {}
        for (centers, context), (ratio, count) in layer.items():
            for row in rows:
                key = centers + (row == "3"), (context + row)[-MEMORY:]
                image = ratio * gains[context][row]
                total = count
                if key in following:
                    earlier, earlier_count = following[key]
                    image = box(min(image.lo, earlier.lo), max(image.hi, earlier.hi))
                    total += earlier_count
                following[key] = image, total
        layer = following
        if layers is not None:
            layers.append(layer)
    census = Counter()
    for (centers, _), (_, count) in layer.items():
        census[centers] += count
    assert census == {n: comb(prefix_rows, n) * 2**(prefix_rows - n)
                      for n in range(prefix_rows + 1)}
    return layer


def ratio_intervals(word, layer, gains, one):
    factors = {}
    for context in sorted({context for _, context in layer}):
        current, factor = context, one
        for row in word:
            factor *= gains[current][row]
            current = (current + row)[-MEMORY:]
        factors[context] = factor
    for (centers, context), (ratio, count) in layer.items():
        yield (centers, context), ratio * factors[context], count


def screen(frontier, terminal, layer, gains, one, prefix_rows, overlaps=None, *, count_classes=False):
    per_suffix = {}
    total_centers = Counter()
    for word in frontier:
        sides = Counter()
        classes = Counter()
        nearest = None
        suffix_centers = word.count("3")
        for (centers, context), image, count in ratio_intervals(word, layer, gains, one):
            distance = max(terminal.lo - image.hi, image.lo - terminal.hi)
            if nearest is None or distance < nearest[0]:
                nearest = (distance, centers, context, image.lo, image.hi)
            if distance <= 0 and overlaps is not None:
                overlaps.setdefault(word, set()).add((centers, context))
                side = "overlap"
            else:
                assert distance > 0, (word, centers, context, image)
                side = "below" if image.hi < terminal.lo else "above"
            sides[side] += count
            if count_classes:
                classes[side] += 1
            total_centers[centers + suffix_centers] += count
        assert sum(sides.values()) == 3**prefix_rows
        per_suffix[word] = {"frontier_joins": sum(sides.values()), "nearest": nearest,
                            "joins_by_side": sides}
        if count_classes:
            assert sum(classes.values()) == len(layer)
            per_suffix[word]["classes_by_side"] = classes
    return per_suffix, total_centers


def depth132_center_screen(strength, cap, terminal):
    eta_lo, eta_hi = strength
    e_lo, e_hi = (eta / (2 - eta) for eta in strength)
    c_lo, c_hi = 1 - eta_hi, 1 - eta_lo
    assert 0 < cap < e_lo <= e_hi < 1
    assert ((e_hi + cap) / (1 + e_hi * cap)) ** 2 <= cap
    side_lo = (1 - e_lo * cap) / (1 - e_lo)
    side_hi = (1 + e_hi * cap) / (1 - e_hi)
    assert 0 < c_lo <= c_hi < 1 < side_lo <= side_hi
    # Replacing a side row by a center reduces both ratio bounds.
    lower = floor(GRID * Q(3, 4) * c_lo**44 * side_lo**88)
    upper = ceil(GRID * Q(3, 4) * c_hi**45 * side_hi**87)
    gaps = {"above": lower - terminal.hi, "below": terminal.lo - upper}
    assert min(gaps.values()) > 0
    return {
        "lower_numerator_at_most_44_centers": lower,
        "upper_numerator_at_least_45_centers": upper,
        "gap_numerators": gaps,
        "possible_center_counts": [],
        "ratio_coverage": 3**132,
    }


def main():
    if not __debug__:
        raise SystemExit("Run the verifier with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("three_pair_report", type=Path)
    parser.add_argument("tight_gap_report", type=Path)
    parser.add_argument("adaptive_report", type=Path)
    parser.add_argument("--source", type=Path, default=HERE.parent,
                        help="landed ch39-folded-pell-signed-endpoint directory")
    parser.add_argument("--depth", type=int,
                        choices=(119, 120, 121, 122, 123, 125, 126, 127, 128, 129, 131, 132),
                        default=119)
    args = parser.parse_args()
    prefix_rows = args.depth - SUFFIX_ROWS
    source = args.source.resolve()
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(source))
    import native_census as native
    import signed_budget as budget
    import three_pair_gap as signed

    equality = run_path(str(source / "depth-101/check_equality.py"))
    pins = json.loads((HERE / "inputs.json").read_bytes())
    three = equality["pinned"](args.three_pair_report, pins["three_pair_sha256"])
    gap = equality["pinned"](args.tight_gap_report, pins["tight_gap_sha256"])
    adaptive = equality["pinned"](args.adaptive_report, pins["adaptive_sha256"])
    strength = tuple(map(Q, gap["closed_eta_bracket"]))
    assert strength == tuple(map(Q, three["closed_eta_bracket"])) == signed.BRACKET
    assert strength == tuple(map(Q, adaptive["open_eta_bracket"]))
    assert adaptive["witness_lower_excess_e80"] > 0
    assert max(adaptive["upper_excess_e80"].values()) < 0
    assert Q(adaptive["width_exact"]) == strength[1] - strength[0] > 0
    frontier, early_cap, uppers = check_frontier(three, gap, equality, signed, native)
    counts = check_language(frontier, three, gap, native, budget, signed, prefix_rows)

    budget.configure_grid(GRID)
    box = budget.I
    eta_lo, eta_hi = strength
    c = box.make(1 - eta_hi, 1 - eta_lo)
    e = box.make(eta_lo / (2 - eta_lo), eta_hi / (2 - eta_hi))
    terminal = box.make(*(Q(n, signed.GRID) for n in gap["application_ratio_e105"]))
    depth132 = args.depth == 132
    if depth132:
        assert counts.keys() == native.EVEN
        frontier = sorted(word.translate(native.SWAP) for word in frontier)
        assert all(word.endswith("231") for word in frontier)
        center_screen = depth132_center_screen(strength, budget.M, terminal)
    gains = context_gains(native, budget, c, e)
    layers, overlaps = ([], {}) if args.depth == 127 else (None, None)
    layer = prefix_classes(native.ROWS, gains, box, prefix_rows, layers)
    per_suffix, total_centers = screen(frontier, terminal, layer, gains, budget.ONE, prefix_rows,
                                      overlaps, count_classes=depth132)
    minimum = min(row["nearest"][0] for row in per_suffix.values())
    joins = sum(total_centers.values())
    assert joins == len(frontier) * sum(counts.values())
    result = {
        "depth": args.depth,
        "physical_root": 0,
        "squared_threshold": str(budget.T),
        "closed_strength_bracket": list(map(str, strength)),
        "early_guide_squared_excess_upper": str(early_cap),
        "tag10_joins": joins if prefix_rows % 2 else 0,
        "tag4_joins": 0 if prefix_rows % 2 else joins,
        f"prefix_tag_counts_after_{prefix_rows}_rows": counts,
        "strict_signed_upper_maxima_e105": uppers,
        "terminal_window_e128_binary": budget.pair(terminal),
        "denominator": GRID,
        "prefix_classes": len(layer),
        "frontier_class_intervals": len(layer) * len(frontier),
        "minimum_terminal_gap_numerator": minimum,
        "joins_by_total_centers": total_centers,
        "per_suffix": per_suffix,
    }
    if depth132:
        depth_counts = count_tags(native, args.depth)
        assert sum(depth_counts.values()) == center_screen["ratio_coverage"]
        accepted = {tag: count for tag, count in depth_counts.items() if tag in native.ACCEPT}
        assert accepted.keys() == {0, 4} and joins <= sum(accepted.values())
        result["accepted_depth_row_words_by_tag"] = accepted
        result["physical_ending"] = "231"
        result["center_screen"] = center_screen
        result["strict_signed_cut_counts"] = [39, 169, 107]
    if overlaps:
        # Isolated Python still needs the entry point's directory for this supplier.
        sys.path.insert(0, str(HERE))
        from depth127 import verify_overlap

        assert prefix_rows == 53 and set(counts) == native.ODD
        result["depth127_overlap_exclusion"] = verify_overlap(
            overlaps, layers, gains, terminal, strength, gap, native, budget, ratio_intervals,
        )
    if minimum <= 0:
        signed_coverage = result.get("depth127_overlap_exclusion")
        assert signed_coverage is not None, "Closed ratio overlaps require the signed sweep"
        overlap_joins = sum(row["joins_by_side"].get("overlap", 0) for row in per_suffix.values())
        assert signed_coverage["overlap_joins"] == overlap_joins
        assert signed_coverage["residual_upper"] == 0
    print(json.dumps(result, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
