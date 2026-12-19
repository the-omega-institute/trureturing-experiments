"""Reproduce the exact depth-128 Pell ratio certificate from local pinned inputs."""
import ast
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb, floor, ceil
from os.path import commonprefix
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCALE = 2**128
DEPTH = 128
ROWS = "123"
EXCHANGE = str.maketrans("12", "21")
M = Q(137, 10000)
PINS = {
    "r552/depth126/depth126-exact.json":
        "57fc203d2a8d4b09537e713015b35d64292ecde803ba4f472c651b948a567a8a",
    "r552/depth127/depth127-evidence.json":
        "34eb9da596b946d7d8eb213e3a06393075fdc2579aba3700c196f0acf7fe2f6f",
    "depth124/reference-L/inputs.json":
        "15c96d335785dcfaaa08fd0ff25ea21bf55ebc7fd47bf19bd0b0137503ff7a29",
    "depth124/reference-L/receipt.json":
        "a86ccaa78ba14ea98f035c824a7da2fec4fad3601509ec411efae623e72fc95e",
    "depth124/reference-L/sources/ch39-folded-pell-native-language.py":
        "f74f6971d261039df55f2c9f084964942fa3ee4aa513306ef15f9c60631d3f08",
    "depth124/landed-exact.json":
        "8ecaf15232d255f279f461099f61692ee103985b38c69ffe58ce6a0e16d8c74b",
}


def pinned_inputs():
    data = {}
    for name, expected in PINS.items():
        payload = (HERE / "inputs" / name).read_bytes()
        assert sha256(payload).hexdigest() == expected, name
        data[name] = json.loads(payload) if name.endswith(".json") else payload
    return data


def native_table(source):
    bindings = {}
    for node in ast.parse(source).body:
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            key = node.targets[0].id
            if key in {"TRANSITIONS", "ACCEPTING"}:
                bindings[key] = ast.literal_eval(node.value)
    edges, accepting = bindings["TRANSITIONS"], bindings["ACCEPTING"]
    assert len(edges) == 16 and all(len(row) == 3 for row in edges)
    assert accepting == {0, 2, 4, 10}
    return edges, accepting


def follow(edges, start, word):
    for row in word:
        start = edges[start][int(row)-1]
    return start


def prefix_census(edges, length):
    layer = Counter({0: 1})
    parity_tags = [set(layer), set()]
    for n in range(1, length+1):
        next_layer = Counter()
        for tag, count in layer.items():
            for out in edges[tag]:
                next_layer[out] += count
        layer = next_layer
        parity_tags[n % 2].update(layer)
        assert sum(layer.values()) == 3**n
    even, odd = parity_tags
    assert even.isdisjoint(odd) and even | odd == set(range(len(edges)))
    assert all((tag in even) != (out in even) for tag, row in enumerate(edges) for out in row)
    assert set(layer) == parity_tags[length % 2]
    return layer, even, odd


def phi(e, x):
    return (e+x)/(1+e*x)


def common_ratio_lower(suffix, prefix_centers, c_min, e_min, e_max, min_side):
    prefix_rows = DEPTH-len(suffix)
    assert 0 <= prefix_centers <= prefix_rows
    lower = floor(SCALE*Q(3, 4)*c_min**prefix_centers*min_side**(prefix_rows-prefix_centers))
    h_low, h_high = -M, M
    for row in suffix:
        if row == "3":
            gain_low = c_min
            h_low, h_high = min(0, M*h_low), max(0, M*h_high)
        else:
            sigma = 1 if row == "1" else -1
            signed_low, signed_high = (h_low, h_high) if sigma == 1 else (-h_high, -h_low)
            gain_low = (1+e_min*signed_low)/(1-e_min)
            low = phi(e_min, 0)*phi(e_min, signed_low)
            high = phi(e_max, M)*phi(e_max, signed_high)
            h_low, h_high = (low, high) if sigma == 1 else (-high, -low)
        assert -M <= h_low <= h_high <= M and gain_low > 0
        lower = floor(lower*gain_low)
    return lower


def main():
    assert __debug__
    data = pinned_inputs()
    d126 = data["r552/depth126/depth126-exact.json"]
    d127 = data["r552/depth127/depth127-evidence.json"]
    reference = data["depth124/reference-L/inputs.json"]
    reference_receipt = data["depth124/reference-L/receipt.json"]
    anchor = data["depth124/landed-exact.json"]["anchor"]
    assert (d126["depth"], d127["depth"]) == (126, 127)
    assert d126["ratio_overlaps"] == d127["residual_upper"] == 0
    eta_lo, eta_hi = eta = tuple(map(Q, d126["strength_bracket"]))
    for record in (d127["strength_bracket"], reference["eta_closed"], reference_receipt["eta_closed"]):
        assert eta == tuple(map(Q, record))
    assert SCALE == d126["denominator"] == d127["ratio_denominator"]
    anchor_ratio = Q(reference["R0"])
    pad = 1+2*sum(map(Q, reference["r_summands"]))
    target = [floor(SCALE*anchor_ratio/pad), ceil(SCALE*anchor_ratio*pad)]
    assert target == d126["window_numerators"] == d127["ratio_window_numerators"]
    canonical = {item["canonical"] for item in d126["frontier"]}
    assert len(canonical) == len(d126["frontier"]) == 58
    assert canonical == set(d127["coarse_ratio"]["per_suffix"])
    assert all(len(word) == 74 and word.endswith("132") for word in canonical)

    edges, accepting = native_table(data["depth124/reference-L/sources/ch39-folded-pell-native-language.py"])
    prefix_len = DEPTH-74
    counts, even, odd = prefix_census(edges, prefix_len)
    assert set(counts) == even
    tag_actions = {}
    for item in d126["frontier"]:
        word = item["canonical"]
        mirror = word.translate(EXCHANGE)
        assert mirror == item["physical"] and mirror not in canonical
        canon_tags = [follow(edges, tag, word) for tag in range(len(edges))]
        mirror_tags = [follow(edges, tag, mirror) for tag in range(len(edges))]
        assert canon_tags == item["all_tag_maps"]["canonical"] == [14 if q in even else 10 for q in range(len(edges))]
        assert mirror_tags == item["all_tag_maps"]["physical"] == [4 if q in even else 9 for q in range(len(edges))]
        tag_actions[mirror] = mirror_tags
    assert 4 in accepting and 14 not in accepting

    # R544's original 124-row reference is admitted by its rooted loop.
    # Recheck its action, and the distinct archived 124-row finite anchor.
    ref = reference["L"]
    period, ending = ref["period"], ref["ending"]
    loop_tag = follow(edges, 0, ref["root_entry"])
    assert follow(edges, loop_tag, period) == loop_tag == ref["loop_tag"] == 0
    assert len(ending) == 124 and follow(edges, loop_tag, ending) == 4
    continuation = period*ref["guide_periods"]+ending
    assert len(continuation) == 424
    assert [follow(edges, tag, continuation) for tag in range(len(edges))] == reference_receipt[
        "V_terminal_tags_from_cut_tags_0_through_15"]
    assert reference_receipt["certified_gain_outward_e100"][0] > 0
    assert len(anchor["physical_word"]) == 124
    assert follow(edges, 0, anchor["physical_word"]) == anchor["physical_tag"] == 4
    assert Q(anchor["terminal_ratio_grid_bounds"][0], anchor["grid"]) > Q(target[1], SCALE)

    c_min, c_max = 1-eta_hi, 1-eta_lo
    e_min, e_max = (a/(2-a) for a in eta)
    assert 0 < c_min <= c_max < 1 and 0 < M < e_min <= e_max < 1
    # With u=s^2, the native z has weights (1-u)(1-share) and (1-u)share.
    # The bounds on z keep u <= 1/16, and phi(e_max,M)^2 bounds t' and |h'|.
    smallest_ad = min(c_min, (1-e_max)/(1+e_max*M), (1-e_max*M)/(1+e_max*M))
    assert Q(15, 16)*smallest_ad**2 >= Q(3, 5)
    assert (1+e_max*M)**2 <= Q(5, 3)
    assert phi(e_max, M)**2 <= M

    a = (1-e_min*M)/(1-e_min)
    b = (1+e_max*M)/(1-e_max)
    assert 1 < a <= b
    # Uniform lower and upper products decrease with the total center count.
    low_42 = floor(SCALE*Q(3, 4)*c_min**42*a**(DEPTH-42))
    high_44 = ceil(SCALE*Q(3, 4)*c_max**44*b**(DEPTH-44))
    assert high_44 < target[0] <= target[1] < low_42

    suffix = commonprefix([word[::-1] for word in sorted(tag_actions)])[::-1]
    assert len(suffix) == 69
    prefix_centers = 43-suffix.count("3")
    low_43 = common_ratio_lower(suffix, prefix_centers, c_min, e_min, e_max, a)
    assert target[1] < low_43

    # The common-suffix proof covers all 58 original cylinders, including those
    # with negative signed E upper bounds in the R552 receipts.
    joins = Counter()
    exact_43 = 0
    for word in tag_actions:
        for centers in range(prefix_len+1):
            n = comb(prefix_len, centers)*2**(prefix_len-centers)
            total_centers = centers+word.count("3")
            joins["above" if total_centers <= 43 else "below"] += n
            exact_43 += n if total_centers == 43 else 0
    assert sum(joins.values()) == 58*3**prefix_len
    return {
        "depth": DEPTH,
        "threshold": "196/25",
        "strength_bracket": list(map(str, eta)),
        "ratio_denominator": SCALE,
        "closed_window_numerators": target,
        "root": 0,
        "reachable_even_tags": sorted(even),
        "reachable_odd_tags": sorted(odd),
        "frontier_split_row": prefix_len,
        "frontier_prefix_tag_counts": counts,
        "canonical_terminal_tag": 14,
        "physical_terminal_tag": 4,
        "frontier_tag_actions_checked": 2*len(canonical)*len(edges),
        "physical_frontier_suffixes": sorted(tag_actions),
        "accepted_joins_in_cover": sum(joins.values()),
        "accepted_joins_above": joins["above"],
        "accepted_joins_below": joins["below"],
        "accepted_joins_with_43_centers": exact_43,
        "accepted_joins_overlapping": 0,
        "ratio_certificate": {
            "centers_at_most_42_lower": low_42,
            "centers_at_most_42_gap_above": low_42-target[1],
            "centers_at_least_44_upper": high_44,
            "centers_at_least_44_gap_below": target[0]-high_44,
            "centers_exactly_43_lower": low_43,
            "centers_exactly_43_gap_above": low_43-target[1],
            "common_physical_suffix": suffix,
            "common_suffix_centers": suffix.count("3"),
            "arbitrary_prefix_rows": DEPTH-len(suffix),
            "arbitrary_prefix_centers_when_total_is_43": prefix_centers,
        },
        "reference_124": {
            "original_ending": ending,
            "period": period,
            "loop_tag": loop_tag,
            "terminal_tag": 4,
            "continuation_rows": len(continuation),
            "admitted_score_gain_over_E_e100": reference_receipt["certified_gain_outward_e100"],
            "archived_distinct_anchor_ratio_above_window": True,
        },
        "input_sha256": PINS,
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True, allow_nan=False))
