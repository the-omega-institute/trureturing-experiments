"""Replay the inherited closed ratio test at native depth 130."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, comb, floor
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R556 = HERE / "inputs/r556-depth129"
DEPTH = 130
SUFFIX_LENGTH = 74
PREFIX_LENGTH = DEPTH - SUFFIX_LENGTH
D = 2**128
M = Q(137, 10000)
EXCHANGE = str.maketrans("12", "21")


def inherited_inputs():
    manifest = (R556 / "SHA256SUMS").read_bytes()
    assert sha256(manifest).hexdigest() == (
        "3568a5dcecdb63057e601479d31670e4d7c6af4591dd4eb84a44293d6392ed2e"
    )
    archive = {}
    for entry in manifest.decode().splitlines():
        digest, path = entry.split("  ", 1)
        payload = (R556 / path).read_bytes()
        assert sha256(payload).hexdigest() == digest, path
        archive[path] = payload
    assert archive["captures/depth129.exit"] == b"0\n"
    assert archive["captures/depth129.stderr"] == b""
    source = run_path(str(R556 / "verify_depth129.py"))
    previous = run_path(str(R556 / source["R555"] / "verify_depth128.py"))
    endpoint = run_path(str(R556 / source["ORIGINAL"] / "replay_endpoint.py"))
    arithmetic = run_path(str(R556 / source["R546"] / "audit.py"))
    depth128 = json.loads(archive[str(source["R555"] / "depth128.stdout")])
    depth129 = json.loads(archive["captures/depth129.stdout"])
    original = json.loads(archive[str(source["ORIGINAL"] / "endpoint-data.json")])
    assert depth129["depth"] == 129 and depth128["depth"] == 128
    assert depth129["parity"]["accepted_joins_overlapping"] == 0
    assert depth129["threshold"] == depth128["threshold"] == "196/25"
    assert depth129["ratio_denominator"] == depth128["ratio_denominator"] == D
    assert original["dyadic_denominator"] == endpoint["SCALE"] == arithmetic["DYADIC"] == D
    assert depth129["closed_window_numerators"] == depth128["closed_window_numerators"]
    assert depth129["closed_window_numerators"] == original["terminal_window_numerators"]
    assert depth129["strength_bracket"] == depth128["strength_bracket"] == original["strength_bracket"]
    assert source["CAP"] == previous["M"] == arithmetic["LIMIT"] == M
    frontier = sorted(word.translate(EXCHANGE) for word in depth128["physical_frontier_suffixes"])
    assert len(frontier) == len(set(frontier)) == 58
    assert all(len(word) == SUFFIX_LENGTH and word.endswith("132") for word in frontier)
    assert frontier == sorted(original["screens"]["123"]["per_suffix"])
    assert frontier == sorted(depth129["original_endpoint"]["grouped"]["per_suffix"])
    data = {
        "eta": tuple(map(Q, depth129["strength_bracket"])),
        "eta_text": depth129["strength_bracket"],
        "window": tuple(depth129["closed_window_numerators"]),
        "frontier": frontier,
        "depth129": depth129,
    }
    tables = previous["native_table"](archive[str(source["DFA_SOURCE"])])
    assert tables == endpoint["native_tables"](archive[str(source["DFA_SOURCE"])])
    return data, tables, previous, endpoint, arithmetic


def center_bounds(eta, window):
    eta_lo, eta_hi = eta
    c_min, c_max = 1 - eta_hi, 1 - eta_lo
    e_min, e_max = (value / (2 - value) for value in eta)
    assert 0 < c_min <= c_max < 1 and 0 < M < e_min <= e_max < 1
    min_ad = min(c_min, (1 - e_max) / (1 + e_max * M),
                 (1 - e_max * M) / (1 + e_max * M))
    assert Q(15, 16) * min_ad**2 >= Q(3, 5)
    assert (1 + e_max * M)**2 <= Q(5, 3)
    assert ((e_max + M) / (1 + e_max * M))**2 <= M
    side_min = (1 - e_min * M) / (1 - e_min)
    side_max = (1 + e_max * M) / (1 - e_max)
    assert 1 < side_min <= side_max

    def lower(centers):
        return floor(D * Q(3, 4) * c_min**centers * side_min**(DEPTH - centers))

    def upper(centers):
        return ceil(D * Q(3, 4) * c_max**centers * side_max**(DEPTH - centers))

    assert upper(45) < window[0] <= window[1] < lower(43)
    assert lower(44) <= window[0] <= window[1] <= upper(44)
    return {
        "at_most_43_lower": lower(43),
        "at_most_43_gap_above": lower(43) - window[1],
        "at_least_45_upper": upper(45),
        "at_least_45_gap_below": window[0] - upper(45),
        "44_center_interval": [lower(44), upper(44)],
    }


def position(box, window):
    if box[0] > window[1]:
        return "above", box[0] - window[1]
    if box[1] < window[0]:
        return "below", window[0] - box[1]
    return "overlap", 0


def main():
    if not __debug__:
        raise RuntimeError("Replay requires assertions.")
    data, (edges, accepting), previous, endpoint, arithmetic = inherited_inputs()
    frontier, eta, window = data["frontier"], data["eta"], data["window"]
    counts, even, odd = previous["prefix_census"](edges, PREFIX_LENGTH)
    assert set(counts) == even and 4 in accepting and 14 not in accepting
    for canonical in frontier:
        physical = canonical.translate(EXCHANGE)
        for tag in range(len(edges)):
            assert previous["follow"](edges, tag, canonical) == (14 if tag in even else 10)
            assert previous["follow"](edges, tag, physical) == (4 if tag in even else 9)

    center = center_bounds(eta, window)
    gains = arithmetic["gains"](eta)
    multiply = arithmetic["multiply"]
    layers = arithmetic["prefix_layers"]({55, PREFIX_LENGTH}, gains)
    factors = endpoint["suffix_factors"](frontier, gains, multiply)
    control = endpoint["screen"](129, frontier, layers[55], window, factors, multiply)
    assert json.loads(json.dumps(control)) == data["depth129"]["original_endpoint"]["grouped"]
    layer = layers[PREFIX_LENGTH]
    for (centers, context), (_, multiplicity) in layer.items():
        free_centers = centers - context.count("3")
        free_rows = PREFIX_LENGTH - 3
        assert len(context) == 3
        assert multiplicity == comb(free_rows, free_centers) * 2**(free_rows - free_centers)

    grouped = endpoint["screen"](DEPTH, frontier, layer, window, factors, multiply)
    direct, per_suffix = arithmetic["direct_screen"](DEPTH, frontier, window, layer, gains)
    assert grouped["joins_by_position"] == direct["words_by_interval_side"]
    assert {word: entry["joins"] for word, entry in grouped["per_suffix"].items()} == per_suffix
    assert grouped["physical_tag"] == direct["physical_terminal_tag"] == 4
    assert grouped["full_join_count"] == len(frontier) * 3**PREFIX_LENGTH
    assert sum(grouped["classes_by_position"].values()) == direct["class_intervals"]

    overlaps = []
    census = Counter()
    for canonical in frontier:
        physical = canonical.translate(EXCHANGE)
        suffix_centers = physical.count("3")
        for (centers, context), (inlet, multiplicity) in sorted(layer.items()):
            box = multiply(inlet, factors[physical][context])
            side, _ = position(box, window)
            census[side] += multiplicity
            if side == "overlap":
                assert centers + suffix_centers == 44
                overlaps.append({
                    "physical_suffix": physical,
                    "prefix_centers": centers,
                    "prefix_context": context,
                    "prefix_ratio_numerators": inlet,
                    "terminal_ratio_numerators": box,
                    "joins": multiplicity,
                })

    assert census == grouped["joins_by_position"]
    assert len(overlaps) == grouped["classes_by_position"].get("overlap", 0)
    assert len(overlaps) == direct["overlap_class_intervals"]
    return {
        "depth": DEPTH,
        "strength_bracket": data["eta_text"],
        "threshold": "196/25",
        "ratio_denominator": D,
        "closed_window_numerators": window,
        "center_count_screen": center,
        "physical_ending": "231",
        "physical_terminal_tag": 4,
        "root": 0,
        "prefix_rows": PREFIX_LENGTH,
        "prefix_tag_counts": dict(sorted(counts.items())),
        "tag_actions_checked": 2 * len(frontier) * len(edges),
        "suffix_pairs": len(frontier),
        "depth129_control_matches_archive": True,
        "grouped": grouped,
        "direct": direct,
        "overlap_suffixes": len({item["physical_suffix"] for item in overlaps}),
        "overlap_classes": overlaps,
    }


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=2, allow_nan=False))
