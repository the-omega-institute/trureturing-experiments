"""Certify the closed terminal-ratio exclusion at native depth 129."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, comb, floor
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
R555 = Path("inputs/r555-depth128")
ORIGINAL = Path("inputs/original-endpoint")
R546 = (
    ORIGINAL / "archive/sshx-r546-physical-closure-and-sharper-bound.yxuCor1a"
    / "strict-119-port-audit"
)
DFA_SOURCE = (
    R555 / "inputs/depth124/reference-L/sources/ch39-folded-pell-native-language.py"
)
DEPTH = 129
SUFFIX_LENGTH = 74
PREFIX_LENGTH = DEPTH - SUFFIX_LENGTH
SCALE = 2**128
EXCHANGE = str.maketrans("12", "21")
CAP = Q(137, 10000)
PINS = {
    R555 / "verify_depth128.py":
        "cc84f68a382074ef69ebfbcd8da564b8ca48706aeebc2cc4d10a67643487c8c6",
    R555 / "depth128.stdout":
        "79ce84480a8dbe55bb1435784dadcb787d8bc472f76c349ba61c9663ac40c377",
    ORIGINAL / "replay_endpoint.py":
        "76d89ef6b0e43da95f2645333f15147f43fc2511abbeb2373b2ff1ee6d526f48",
    ORIGINAL / "endpoint-data.json":
        "7c8937dc2f3df2acef8ea6678dc950e057eed5ab77b8e56a883899f738d35d27",
    R546 / "audit.py":
        "b7d73130ae2e31da264590460b67c05223e1298ba2ac709a1a6fe531103c048b",
    DFA_SOURCE:
        "f74f6971d261039df55f2c9f084964942fa3ee4aa513306ef15f9c60631d3f08",
}


def read_inputs():
    data = {}
    for path, digest in PINS.items():
        payload = (HERE / path).read_bytes()
        assert sha256(payload).hexdigest() == digest, path
        data[path] = payload
    return data


def ratio_bounds(eta, target):
    eta_lo, eta_hi = eta
    c_min, c_max = 1 - eta_hi, 1 - eta_lo
    e_min, e_max = (x / (2 - x) for x in eta)
    assert 0 < c_min <= c_max < 1 and 0 < CAP < e_min <= e_max < 1

    # The native row update has z=(1-u)((1-share)*a^2+share*d^2).
    # These bounds keep u <= 1/16, t in [0,CAP], and |h| <= CAP.
    min_ad = min(c_min, (1 - e_max) / (1 + e_max * CAP),
                 (1 - e_max * CAP) / (1 + e_max * CAP))
    phi_at_cap = (e_max + CAP) / (1 + e_max * CAP)
    assert Q(15, 16) * min_ad**2 >= Q(3, 5)
    assert (1 + e_max * CAP)**2 <= Q(5, 3)
    assert phi_at_cap**2 <= CAP

    side_min = (1 - e_min * CAP) / (1 - e_min)
    side_max = (1 + e_max * CAP) / (1 - e_max)
    assert 1 < side_min <= side_max
    # Both center-count envelopes decrease with the number of centers.
    lower = floor(SCALE * Q(3, 4) * c_min**43 * side_min**(DEPTH - 43))
    upper = ceil(SCALE * Q(3, 4) * c_max**44 * side_max**(DEPTH - 44))
    assert upper < target[0] <= target[1] < lower
    return {
        "at_most_43_lower_numerator": lower,
        "at_most_43_gap_above_numerator": lower - target[1],
        "at_least_44_upper_numerator": upper,
        "at_least_44_gap_below_numerator": target[0] - upper,
        "range_applies_to_all_row_words": True,
        "all_row_words": 3**DEPTH,
        "all_row_words_above": sum(comb(DEPTH, k)*2**(DEPTH-k) for k in range(44)),
        "all_row_words_below": sum(comb(DEPTH, k)*2**(DEPTH-k) for k in range(44, DEPTH+1)),
        "all_row_words_overlapping": 0,
    }


def main():
    if not __debug__:
        raise RuntimeError("Replay requires assertions.")
    data = read_inputs()
    prior = json.loads(data[R555 / "depth128.stdout"])
    original = json.loads(data[ORIGINAL / "endpoint-data.json"])
    previous = run_path(str(HERE / R555 / "verify_depth128.py"))
    endpoint = run_path(str(HERE / ORIGINAL / "replay_endpoint.py"))
    arithmetic = run_path(str(HERE / R546 / "audit.py"))

    assert prior["depth"] == 128 and prior["accepted_joins_overlapping"] == 0
    assert prior["threshold"] == "196/25" and prior["root"] == 0
    assert SCALE == prior["ratio_denominator"] == original["dyadic_denominator"]
    assert SCALE == endpoint["SCALE"] == arithmetic["DYADIC"]
    assert CAP == previous["M"] == arithmetic["LIMIT"]
    assert prior["strength_bracket"] == original["strength_bracket"]
    eta = tuple(map(Q, prior["strength_bracket"]))
    target = tuple(prior["closed_window_numerators"])
    assert list(target) == original["terminal_window_numerators"]

    # The depth-128 accepted orientation is the exchange of the canonical one.
    frontier = sorted(word.translate(EXCHANGE) for word in prior["physical_frontier_suffixes"])
    old_screen = original["screens"]["123"]
    assert len(frontier) == len(set(frontier)) == 58
    assert frontier == sorted(old_screen["per_suffix"])
    assert all(len(word) == SUFFIX_LENGTH and word.endswith("132") for word in frontier)
    assert set(frontier).isdisjoint(prior["physical_frontier_suffixes"])

    edges, accepting = previous["native_table"](data[DFA_SOURCE])
    assert (edges, accepting) == endpoint["native_tables"](data[DFA_SOURCE])
    tags, even, odd = previous["prefix_census"](edges, PREFIX_LENGTH)
    assert set(tags) == odd
    assert sorted(even) == prior["reachable_even_tags"] == original["native"]["even_tags"]
    assert sorted(odd) == prior["reachable_odd_tags"]
    assert 10 in accepting and 9 not in accepting
    follow = previous["follow"]
    for word in frontier:
        for tag in range(16):
            assert follow(edges, tag, word) == (10 if tag in odd else 14)
            assert follow(edges, tag, word.translate(EXCHANGE)) == (9 if tag in odd else 4)

    analytic = ratio_bounds(eta, target)
    assert analytic["all_row_words_above"] + analytic["all_row_words_below"] == 3**DEPTH
    expected = {}
    totals = Counter()
    for word in frontier:
        prefix_centers_limit = 43 - word.count("3")
        above = sum(comb(PREFIX_LENGTH, k)*2**(PREFIX_LENGTH-k)
                    for k in range(prefix_centers_limit+1))
        expected[word] = {"above": above, "below": 3**PREFIX_LENGTH - above}
        totals.update(expected[word])
    accepted_joins = len(frontier) * 3**PREFIX_LENGTH
    assert sum(totals.values()) == accepted_joins

    # Run the original endpoint functions at 123 as a control and at 129.
    cache = arithmetic["gains"](eta)
    multiply = arithmetic["multiply"]
    factors = endpoint["suffix_factors"](frontier, cache, multiply)
    layers = arithmetic["prefix_layers"]({49, PREFIX_LENGTH}, cache)
    assert sum(count for _, count in layers[PREFIX_LENGTH].values()) == 3**PREFIX_LENGTH
    for (centers, history), (_, count) in layers[PREFIX_LENGTH].items():
        free_centers = centers - history.count("3")
        assert len(history) == 3
        assert count == comb(PREFIX_LENGTH-3, free_centers)*2**(PREFIX_LENGTH-3-free_centers)
    screen = endpoint["screen"]
    control = screen(123, frontier, layers[49], target, factors, multiply)
    assert json.loads(json.dumps(control)) == old_screen

    replay = screen(DEPTH, frontier, layers[PREFIX_LENGTH], target, factors, multiply)
    direct, per_suffix = arithmetic["direct_screen"](
        DEPTH, frontier, target, layers[PREFIX_LENGTH], cache)
    assert replay["full_join_count"] == accepted_joins
    assert replay["joins_by_position"] == direct["words_by_interval_side"] == totals
    assert replay["minimum_gap_numerator"] > 0 and direct["minimum_gap_numerator"] > 0
    assert "overlap" not in replay["classes_by_position"] and direct["overlap_class_intervals"] == 0
    assert sum(replay["classes_by_position"].values()) == direct["class_intervals"]
    assert replay["physical_tag"] == direct["physical_terminal_tag"] == 10
    for word, record in replay["per_suffix"].items():
        assert not record["overlapping_total_center_counts"] and record["nearest"][0] > 0
        assert record["joins"] == per_suffix[word] == expected[word]

    return {
        "depth": DEPTH,
        "threshold": prior["threshold"],
        "strength_bracket": prior["strength_bracket"],
        "ratio_denominator": SCALE,
        "closed_window_numerators": target,
        "center_count_exclusion": analytic,
        "parity": {
            "prefix_rows": PREFIX_LENGTH,
            "root": 0,
            "prefix_tag_counts": dict(sorted(tags.items())),
            "canonical_terminal_tag": 10,
            "exchanged_terminal_tag": 9,
            "tag_actions_checked": 2*len(frontier)*len(edges),
            "accepted_joins_in_cover": accepted_joins,
            "accepted_joins_above": totals["above"],
            "accepted_joins_below": totals["below"],
            "accepted_joins_overlapping": 0,
        },
        "original_endpoint": {
            "depth123_receipt_agrees": True,
            "grouped": replay,
            "direct": direct,
            "per_suffix_counts_agree": True,
        },
        "input_sha256": {str(path): digest for path, digest in PINS.items()},
    }


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, allow_nan=False, indent=2))
