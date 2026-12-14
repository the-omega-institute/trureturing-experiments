"""Cross-check the pinned Pell ledgers and independently enclose native ratios."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
PINNED = HERE / "relocated case" / "pinned"
REPORTS = HERE / "relocated case" / "report work"
DYADIC = 2**128
DECIMAL = 10**105
ROWS = "123"
SWAP = str.maketrans("12", "21")
LIMIT = Q(137, 10000)
SEED = Q(3, 4)


def pinned(name, expected):
    raw = (PINNED / (name + ".json")).read_bytes()
    assert sha256(raw).hexdigest() == expected
    return json.loads(raw)


def floor_box(lo, hi):
    return (lo * DYADIC).__floor__(), (hi * DYADIC).__ceil__()


def multiply(left, right):
    lo, hi = left[0] * right[0], left[1] * right[1]
    return lo // DYADIC, -(-hi // DYADIC)


def hull(a, b):
    return min(a[0], b[0]), max(a[1], b[1])


def factor(eta, transverse):
    return (eta + transverse) / (1 + eta * transverse)


def h_image(row, h, e):
    if row == "3":
        return min(Q(0), LIMIT * h[0]), max(Q(0), LIMIT * h[1])
    signed_h = h if row == "1" else (-h[1], -h[0])
    assert -e[0] < signed_h[0] <= signed_h[1] < 1
    # Each positive factor increases in both arguments on these domains.
    lo = factor(e[0], Q(0)) * factor(e[0], signed_h[0])
    hi = factor(e[1], LIMIT) * factor(e[1], signed_h[1])
    return (lo, hi) if row == "1" else (-hi, -lo)


def gains(bracket):
    a, b = bracket
    e = a / (2 - a), b / (2 - b)
    cache = {}
    for size in range(4):
        for symbols in product(ROWS, repeat=size):
            history = "".join(symbols)
            h = (-LIMIT, LIMIT) if size == 3 else (Q(0), Q(0))
            for row in history:
                h = h_image(row, h, e)
            cache[history, "3"] = floor_box(1 - b, 1 - a)
            for row, signed_h in (("1", h), ("2", (-h[1], -h[0]))):
                assert signed_h[0] > -1
                # (1+e*h)/(1-e) increases in e and signed h.
                lo = (1 + e[0] * signed_h[0]) / (1 - e[0])
                hi = (1 + e[1] * signed_h[1]) / (1 - e[1])
                cache[history, row] = floor_box(lo, hi)
    assert all(0 < bounds[0] <= bounds[1] for bounds in cache.values())
    assert all(bounds == cache[history.translate(SWAP), row.translate(SWAP)]
               for (history, row), bounds in cache.items())
    return cache


def prefix_layers(depths, cache):
    layers = {}
    layer = {(0, ""): (floor_box(SEED, SEED), 1)}
    for depth in range(1, max(depths) + 1):
        next_layer = {}
        for (centers, history), (box, count) in layer.items():
            for row in ROWS:
                key = centers + (row == "3"), (history + row)[-3:]
                image = multiply(box, cache[history, row])
                if key in next_layer:
                    old_box, old_count = next_layer[key]
                    next_layer[key] = hull(image, old_box), count + old_count
                else:
                    next_layer[key] = image, count
        layer = next_layer
        if depth in depths:
            totals = Counter()
            for (centers, _), (_, count) in layer.items():
                totals[centers] += count
            assert totals == {n: comb(depth, n) * 2**(depth-n) for n in range(depth + 1)}
            layers[depth] = layer
    return layers


def direct_screen(depth, frontier, target, layer, cache):
    counts = Counter()
    overlap_classes = 0
    min_gap = None
    per_suffix = {}
    for canonical in frontier:
        suffix = canonical if depth % 2 else canonical.translate(SWAP)
        word_counts = Counter()
        for (_, history), (box, count) in layer.items():
            for row in suffix:
                box = multiply(box, cache[history, row])
                history = (history + row)[-3:]
            if box[1] < target[0]:
                side, gap = "below", target[0] - box[1]
            elif box[0] > target[1]:
                side, gap = "above", box[0] - target[1]
            else:
                side, gap = "overlap", 0
                overlap_classes += 1
            word_counts[side] += count
            min_gap = gap if min_gap is None else min(min_gap, gap)
        counts.update(word_counts)
        per_suffix[canonical] = dict(word_counts)
    assert sum(counts.values()) == len(frontier) * 3**(depth - 74)
    return {
        "class_intervals": len(frontier) * len(layer),
        "minimum_gap_numerator": min_gap,
        "overlap_class_intervals": overlap_classes,
        "physical_terminal_tag": 10 if depth % 2 else 4,
        "words_by_interval_side": dict(counts),
    }, per_suffix


def leaves(records, roots, key):
    unexplored = {record[key]: record for record in records}
    assert len(unexplored) == len(records)
    pending = list(roots)
    result = []
    while pending:
        word = pending.pop()
        record = unexplored.pop(word)
        if record["disposition"] == "split":
            assert len(word) < 113
            pending.extend(row + word for row in ROWS)
        else:
            result.append(record)
    assert not unexplored
    return result


def main():
    three = pinned("three-pair", "c74a75784ff12e9af872588304049eca12af416db940991d784289c0af4b84da")
    tight = pinned("tight-gap", "839827be782fb9acca00b8fcda316b52470c9fee778b5cf10eccbbb721eba23c")
    adaptive = pinned("adaptive", "05ec03ccfd267830f2e2ed0e2ddef900e36939851773904a05193e6db1f394a1")
    finite = pinned("finite", "c5ae40b10c05ba2fe653cc29234240148939feee8c7eca0f6c9b8e591d847d09")
    old = pinned("original-119", "ba326c0a25f4588447dc9a75aad77b863930aaf1e78c48bee57a7ba91d802b0b")
    port = json.loads((REPORTS / "depth-119.pinned.json").read_bytes())
    assert all(old[key] == port[key] for key in old.keys() & port.keys())

    bracket = tuple(map(Q, tight["closed_eta_bracket"]))
    for report, key in ((three, "closed_eta_bracket"), (adaptive, "open_eta_bracket"),
                        (finite, "eta_bracket"), (port, "closed_strength_bracket")):
        assert bracket == tuple(map(Q, report[key]))
    assert adaptive["witness_lower_excess_e80"] > 0
    assert max(adaptive["upper_excess_e80"].values()) < 0

    stage1 = leaves(three["predecessor_partition"], ROWS, "prepend")
    cut1 = [item["log_gain_over_A_e105"][1] for item in stage1 if item["disposition"] == "excluded"]
    comparison = {item["prepend"]: item for item in three["comparison_ledger"]}
    assert comparison.keys() == {item["prepend"] for item in stage1 if item["disposition"] == "frontier"}
    cut2 = [item.get("final_upper_e105", item["rebased_upper_e105"])
            for item in comparison.values() if item["disposition"] != "open"]
    stage3 = leaves(tight["cover_rows"], [x["canonical"][0] for x in three["tagged_pairs"]], "suffix")
    cut3 = [item["upper_over_D_e105"] for item in stage3 if item["disposition"] == "exclude"]
    frontier = sorted(item["suffix"] for item in stage3 if item["disposition"] == "frontier")
    assert len(frontier) == 58 and all(len(word) == 74 for word in frontier)
    assert set(frontier) == {item["canonical"][0] for item in tight["frontier"]} == set(finite["signed"]["maps"]) == set(port["per_suffix"])
    assert [len(cut) for cut in (cut1, cut2, cut3)] == [39, 169, 107]
    maxima = [max(cut) for cut in (cut1, cut2, cut3)]
    assert max(maxima) < 0 and maxima == port["strict_signed_upper_maxima_e105"]

    window = tight["application_ratio_e105"]
    assert window == three["necessary_native_ratio_e105"] == finite["terminal_ratio_e105"]
    direct, anchor_error = Q("4.627e-29"), Q("3.4e-42")
    assert Q(20, 3) * Q(three["maximum_signed_log_gain_upper"]) < direct**2
    optimizer = three["optimizer"]
    assert Q(optimizer["log_radius_upper"]) == anchor_error
    slope_lo, slope_hi = [Q(n, DECIMAL) for n in optimizer["slope_e105"]["C"]]
    assert -Q(3, 10) * anchor_error < slope_lo <= slope_hi < 0
    anchor = Q(optimizer["anchor"])
    padding = 1 + 2 * (direct + anchor_error)
    assert window == [(anchor / padding * DECIMAL).__floor__(), (anchor * padding * DECIMAL).__ceil__()]
    target = floor_box(*[Q(n, DECIMAL) for n in window])
    assert target == tuple(port["terminal_window_e128_binary"])

    archived = finite["ratio_only_depths"]["119"]["tags"]
    assert archived["4"]["tagged_words"] == 0 and not archived["4"]["root_ratio_intervals_e35"]
    boxes = archived["10"]["root_ratio_intervals_e35"]
    scale = 10**35
    seed = SEED * scale
    backward_gap = min(max(int(seed) - hi, lo - int(seed)) for lo, hi in boxes)
    assert len(boxes) == 50 and archived["10"]["tagged_words"] == 58 * 3**45
    assert backward_gap == archived["10"]["seed_separation_lower_e35"] == old["archived_root_ratio_gap_numerator_e35"] > 0

    cache = gains(bracket)
    layers = prefix_layers({39, 42, 45}, cache)
    screens = {}
    for depth in (113, 116, 119):
        screens[depth], per_suffix = direct_screen(depth, frontier, target, layers[depth - 74], cache)
    assert screens[119]["overlap_class_intervals"] == 0
    assert per_suffix == {word: row["joins_by_side"] for word, row in port["per_suffix"].items()}
    assert screens[119]["minimum_gap_numerator"] > 0
    print(json.dumps({
        "backward_gap_numerator_e35": backward_gap,
        "backward_root_boxes": len(boxes),
        "cut_counts": [len(cut1), len(cut2), len(cut3)],
        "cut_maxima_e105": maxima,
        "premise": "ratio enclosure conditional on the pinned native recurrence and invariant box",
        "direct_screens": screens,
        "dyadic_denominator": DYADIC,
        "target_e105": window,
        "target_dyadic": target,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
