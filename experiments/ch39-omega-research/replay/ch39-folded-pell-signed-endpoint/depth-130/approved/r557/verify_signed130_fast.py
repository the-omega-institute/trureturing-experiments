"""Apply matched-score bounds after the exact depth-130 ratio test."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RATIO = run_path(str(HERE / "verify_ratio130.py"))
D, M, DEPTH, EXCHANGE = (RATIO[key] for key in ("D", "M", "DEPTH", "EXCHANGE"))
ROWS = "123"
R556 = RATIO["R556"]
BASE = R556 / "inputs/r555-depth128/inputs"
TRIAL = BASE / "trial-archive"
DIGITS = 160


def pinned(relative, digest):
    path = R556 / relative
    payload = path.read_bytes()
    assert sha256(payload).hexdigest() == digest, path
    return payload


def load_pinned(path, digest):
    pinned(path.relative_to(R556), digest)
    return run_path(str(path))


def matched_kernel():
    previous = load_pinned(
        TRIAL / "sshx-r544-sharpen-and-land.5F2jOqGw/portable-L-tail-proof-audit/independent.py",
        "8a43dc3181e6acef9aa0bef41b31829c3e6b545e5746746749edbdb189a71588",
    )
    path = TRIAL / "sshx-r546-physical-closure-and-sharper-bound.yxuCor1a/ratio-dependent-tail-gaps/recompute.py"
    payload = pinned(path.relative_to(R556),
                     "8f8d56492cbff178038d5d7a88168368f35c4fee767fb479eac7fd401aa40543")
    # Bind the archived comparison to its byte-identical local arithmetic.
    import ast
    tree = ast.parse(payload, filename=str(path))
    names = {"cost", "matched_path", "matched_difference"}
    tree.body = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names]
    namespace = dict(previous, Q=Q)
    exec(compile(tree, str(path), "exec"), namespace)
    I, unit = namespace["I"], namespace["UNIT"]
    archived_divide = I.__truediv__

    def divide(interval, denominator):
        denominator = I.point(denominator)
        assert denominator.low > 0
        lower_divisor = denominator.high if interval.low >= 0 else denominator.low
        upper_divisor = denominator.low if interval.high >= 0 else denominator.high
        return I(interval.low * unit // lower_divisor, -(-interval.high * unit // upper_divisor))

    positive = [I(1, 2), I(unit // 3, unit // 2), I(unit + 1, 3 * unit)]
    numerators = positive + [-value for value in positive] + [I(-1, 1), I(0, 0)]
    for numerator in numerators:
        for denominator in positive:
            assert divide(numerator, denominator) == archived_divide(numerator, denominator)
    I.__truediv__ = divide
    return namespace


def signed_frontier(data):
    archived = json.loads(pinned(
        Path("inputs/r555-depth128/inputs/r552/depth127/depth127-evidence.json"),
        "34eb9da596b946d7d8eb213e3a06393075fdc2579aba3700c196f0acf7fe2f6f",
    ))
    tight, finite = (json.loads(pinned(path.relative_to(R556), digest)) for path, digest in (
        (TRIAL / "sshx-r546-physical-closure-and-sharper-bound.yxuCor1a/strict-119-port-audit/relocated case/pinned/tight-gap.json",
         "839827be782fb9acca00b8fcda316b52470c9fee778b5cf10eccbbb721eba23c"),
        (TRIAL / "sshx-r546-physical-closure-and-sharper-bound.yxuCor1a/strict-119-port-audit/relocated case/pinned/finite.json",
         "c5ae40b10c05ba2fe653cc29234240148939feee8c7eca0f6c9b8e591d847d09"),
    ))
    assert tuple(map(Q, finite["eta_bracket"])) == tuple(map(Q, tight["closed_eta_bracket"])) == data["eta"]
    assert archived["ratio_window_numerators"] == list(data["window"])
    rebased = {record["canonical"][0]: record["upper_over_E_e105"] for record in tight["frontier"]}
    upper = {}
    assert set(rebased) == set(finite["signed"]["maps"]) == set(data["frontier"])
    for word in data["frontier"]:
        record = finite["signed"]["maps"][word]
        bound = min(rebased[word], record["log_H_word_over_H_E_e105"][1])
        assert Q(bound, 10**105) == Q(record["combined_upper"])
        assert bound == archived["E_upper_comparison_e105"][word]["minimum_upper"]
        assert bound != 0
        upper[word.translate(EXCHANGE)] = bound
    assert {word.translate(EXCHANGE) for word, bound in upper.items() if bound < 0} == (
        set(finite["signed"]["pruned_suffixes"])
    )
    assert sum(bound < 0 for bound in upper.values()) == 29
    return upper, archived["admitted_guide"]


def guides(kernel, archive, edges, accepting, follow, data, c, terminal):
    I, unit, path = kernel["I"], kernel["UNIT"], kernel["path"]
    reference = json.loads(pinned(
        Path("inputs/r555-depth128/inputs/depth124/reference-L/inputs.json"),
        "15c96d335785dcfaaa08fd0ff25ea21bf55ebc7fd47bf19bd0b0137503ff7a29",
    ))
    assert tuple(map(Q, reference["eta_closed"])) == data["eta"]
    mirror = archive["word"].translate(EXCHANGE)
    ending = archive["ending"].translate(EXCHANGE)
    period = archive["period"].translate(EXCHANGE)
    ref = reference["L"]
    records = [
        ("mirrored_127_guide", "1", period, ending, mirror),
        ("L", ref["root_entry"], ref["period"], ref["ending"],
         ref["period"] * ref["guide_periods"] + ref["ending"]),
    ]
    outputs = {}
    details = {}
    for name, entry, period, ending, word in records:
        tag = follow(edges, 0, entry)
        assert period and follow(edges, tag, period) == tag
        terminal_tag = follow(edges, tag, ending)
        assert terminal_tag in accepting and terminal_tag == 4
        assert word == period * ((len(word) - len(ending)) // len(period)) + ending

        # Use approximate fixed-point iteration to find a trial bracket.
        # Validate strict straddling independently at both exact inlet endpoints.
        eta = sum(data["eta"]) / 2
        ratio = Q(sum(data["window"]), 2 * D)
        c_mid = 1 - eta
        e_mid = eta / (2 - eta)
        centers = word.count("3")
        guess = ratio * (1 - e_mid)**(len(word) - centers) / c_mid**centers
        grid = 10**100
        estimate = Q((guess * grid).__floor__(), grid)
        for _ in range(24):
            result = path(word, I.point(estimate), I.point(c_mid))[-1][0]
            next_estimate = 2 * unit * estimate * ratio / (result.low + result.high)
            estimate = Q((next_estimate * grid).__floor__(), grid)
        inlet = [estimate * (1 + sign * Q(1, 10**18)) for sign in (-1, 1)]
        guide_path = kernel["matched_path"](word, inlet, terminal, c)
        error = kernel["cost"](word)
        assert error < Q(1, 10**115)
        outputs[name] = (word, guide_path, I.bounds(-error, error))
        details[name] = {
            "word": word, "root_entry": entry, "period": period, "ending": ending,
            "loop_tag": tag, "terminal_tag": terminal_tag, "inlet": list(map(str, inlet)),
            "transfer_upper_e170": (error * 10**170).__ceil__(),
        }
    return outputs, details


def main(max_suffix):
    assert __debug__
    assert 74 <= max_suffix <= DEPTH
    data, (edges, accepting), previous, _, arithmetic = RATIO["inherited_inputs"]()
    ratio_path = HERE / "captures/ratio130.stdout"
    ratio = json.loads(ratio_path.read_bytes())
    assert (HERE / "captures/ratio130.exit").read_bytes() == b"0\n"
    assert ratio["depth"] == DEPTH and ratio["closed_window_numerators"] == list(data["window"])
    assert ratio["strength_bracket"] == data["eta_text"]
    upper, archive = signed_frontier(data)
    root_overlaps = defaultdict(Counter)
    for item in ratio["overlap_classes"]:
        root_overlaps[item["physical_suffix"]][item["prefix_centers"], item["prefix_context"]] = item["joins"]
    assert set(root_overlaps) == set(upper)
    removed = {word: sum(root_overlaps[word].values()) for word, bound in upper.items() if bound < 0}

    kernel = matched_kernel()
    I, unit, step = kernel["I"], kernel["UNIT"], kernel["step"]
    c = I.bounds(1 - data["eta"][1], 1 - data["eta"][0])
    e = (1 - c) / (1 + c)
    window = data["window"]
    terminal = I.bounds(*(Q(value, D) for value in window))
    invariant = I.bounds(0, Q(1, 16)), I.bounds(0, M), I.bounds(-M, M)
    guide_paths, guide_details = guides(kernel, archive, edges, accepting, previous["follow"], data, c, terminal)

    gains = arithmetic["gains"](data["eta"])
    multiply = arithmetic["multiply"]
    prefix_layers = arithmetic["prefix_layers"](set(range(max(1, DEPTH - max_suffix), 57)), gains)
    prefix_layers[0] = {(0, ""): ((3 * D // 4, 3 * D // 4), 1)}
    grouped_layers = defaultdict(list)
    for free, layer in prefix_layers.items():
        for (centers, context), (box, count) in sorted(layer.items()):
            grouped_layers[free, centers].append((context, box, count))

    @lru_cache(maxsize=16384)
    def factor(word, context):
        if not word:
            return (D, D)
        first = word[0]
        return multiply(gains[context, first], factor(word[1:], (context + first)[-3:]))

    def intersect(left, right):
        low, high = max(left.low, right.low), min(left.high, right.high)
        assert low <= high
        return I(low, high)

    def physical_boxes(word):
        hs = [invariant[2]] * len(word)
        for _ in range(3):
            ratios = [terminal]
            for row, h in reversed(list(zip(word, hs, strict=True))):
                sigma = 1 if row == "1" else -1
                gain = c if row == "3" else (1 + sigma * e * h) / (1 - e)
                ratios.append(ratios[-1] / gain)
            cuts = list(reversed(ratios))
            states = [(cuts[0], *invariant)]
            for row, cut in zip(word, cuts[1:], strict=True):
                state = step(states[-1], row, c)
                states.append(tuple(intersect(x, y) for x, y in zip(state, (cut, *invariant), strict=True)))
            hs = [intersect(h, state[3]) for h, state in zip(hs, states[:-1], strict=True)]
        return states

    roots = sorted(set(upper) - set(removed))
    pending = list(reversed(roots))
    tree = {}
    residual = Counter()
    dispositions = Counter()
    while pending:
        word = pending.pop()
        free = DEPTH - len(word)
        n_centers = 44 - word.count("3")
        overlaps = {}
        min_gap = None
        for context, box, count in grouped_layers[free, n_centers]:
            full = multiply(box, factor(word, context))
            gap = max(window[0] - full[1], full[0] - window[1])
            if gap <= 0:
                overlaps[context] = box, count
            else:
                min_gap = gap if min_gap is None else min(min_gap, gap)
        if word in roots:
            assert dict(( (n_centers, k), count) for k, (_, count) in overlaps.items()) == root_overlaps[word]
        node = {"ratio_overlapping_joins": sum(count for _, count in overlaps.values())}
        if not overlaps:
            kind = "ratio"
            node["ratio_gap_numerator"] = min_gap
            assert min_gap is None or min_gap > 0
        else:
            states = physical_boxes(word)
            inlet = states[0][0]
            inlet_gap = min(
                max(inlet.low * D - hi * unit, lo * unit - inlet.high * D)
                for (lo, hi), _ in overlaps.values()
            )
            if inlet_gap > 0:
                kind = "inlet"
                node["inlet_gap_lower_e160"] = inlet_gap * 10**DIGITS // (D * unit)
            else:
                bounds = {}
                kind = "open"
                for name, (guide_word, guide_path, error) in guide_paths.items():
                    shared = 0
                    for row, guide_row in zip(reversed(word), reversed(guide_word)):
                        if row != guide_row:
                            break
                        shared += 1
                    assert shared >= 40
                    contrast, pivot = kernel["matched_difference"](
                        word[-shared:], guide_path[-shared-1:], states[-shared-1:], terminal, c
                    )
                    bound = (contrast + error).out(DIGITS)
                    bounds[name] = {
                        "shared_rows": shared, "contrast_e160": bound,
                        "pivot_lower_e12": pivot * 10**12 // unit,
                    }
                    if bound[1] < 0:
                        kind = "signed"
                        break
                node["signed"] = bounds
                if kind == "open" and len(word) == DEPTH:
                    tag = previous["follow"](edges, 0, word)
                    assert tag == 4
                    terminal_state = kernel["path"](word, I.point(Q(3, 4)), c)[-1]
                    excess = kernel["score"](terminal_state) - Q(196, 25)
                    node["exact_word"] = {"score_excess_e160": excess.out(DIGITS),
                                          "ratio_e160": terminal_state[0].out(DIGITS), "tag": tag}
                    if excess.high < 0:
                        kind = "exact_score"
                    elif terminal_state[0].high < terminal.low or terminal_state[0].low > terminal.high:
                        kind = "exact_ratio"
                if kind == "open" and len(word) < max_suffix:
                    kind = "split"
                    pending.extend(row + word for row in reversed(ROWS))
        node["disposition"] = kind
        dispositions[kind] += 1
        if kind == "open":
            residual[word[-74:]] += node["ratio_overlapping_joins"]
        tree[word] = node
        if len(sys.argv) > 2 and (len(tree) % 20 == 0 or kind == "open"):
            print(len(tree), len(word), len(pending), dict(dispositions), flush=True, file=sys.stderr)

    assert len(tree) == len(roots) + 3 * dispositions["split"]
    assert set(roots) | {row + node for node, result in tree.items()
                         if result["disposition"] == "split" for row in ROWS} == set(tree)
    return {
        "depth": DEPTH, "max_suffix": max_suffix, "score_scale": 10**DIGITS,
        "ratio_stdout_sha256": sha256(ratio_path.read_bytes()).hexdigest(),
        "archived_signed_upper_e105": upper, "archived_signed_removed_joins": removed,
        "comparator_guides": guide_details,
        "tree_dispositions": dispositions, "tree": tree,
        "residual_suffix_joins_upper": residual, "residual_joins_upper": sum(residual.values()),
    }


if __name__ == "__main__":
    print(json.dumps(main(int(sys.argv[1])), sort_keys=True, indent=2, allow_nan=False))
