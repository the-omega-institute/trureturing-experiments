"""Exact-depth signed exclusion for the rooted tag-10 ratio overlaps."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

INPUTS = Path(__file__).resolve().parent / "depth127-inputs"
REFERENCE = INPUTS / "r552-receipt.json"
SECANT = INPUTS / "r544-secant.py"
DEPTH, SUFFIX_ROWS, MEMORY = 127, 74, 3
ROWS = "123"
GRID = 2**128
LOG_GRID = 10**105
REPORT_DIGITS = 160


def pinned(path, digest):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == digest, path
    return raw


def e_upper_bounds(overlaps, gap, strength, budget):
    """Regenerate the direct comparison and the E-over-D rebasing."""
    source = Path(budget.__file__).resolve().parent
    archived = source / "depth-110-capacity/input/inputs/finite-100-3795.json"
    expected = json.loads(pinned(
        archived, "c5ae40b10c05ba2fe653cc29234240148939feee8c7eca0f6c9b8e591d847d09"
    ))["signed"]
    d_bounds = {row["canonical"][0]: row for row in gap["frontier"]}
    assert overlaps.keys() <= d_bounds.keys()
    inputs = {
        "admissions_D": gap["admitted_tails"]["D"],
        "admissions_E": gap["admitted_tails"]["E"],
        "frontier": sorted(overlaps),
        "frontier_upper_over_D": {
            word: Q(d_bounds[word]["upper_over_D_e105"], LOG_GRID) for word in overlaps
        },
    }
    finite = source / "finite-100"
    sys.path.insert(0, str(finite))
    try:
        regenerate = run_path(str(finite / "replay.py"))["signed_rebase"]
    finally:
        sys.path.pop(0)
    # The endpoint Box class has a configurable grid. Restore it before using
    # any of the endpoint recurrence's already-constructed dyadic intervals.
    budget.configure_grid(LOG_GRID)
    try:
        a, b = strength
        c = budget.I.make(1-b, 1-a)
        e = (1-c)/(1+c)
        terminal = budget.I(*gap["application_ratio_e105"])
        gain, maps, _ = regenerate(inputs, vars(budget), terminal, c, e)
    finally:
        budget.configure_grid(GRID)
    assert expected["D"] == inputs["admissions_D"] and expected["E"] == inputs["admissions_E"]
    assert gain == gap["E_over_D"]["log_gain_e105"] == expected["log_E_over_D_e105"]
    assert maps.keys() == overlaps.keys()
    report = {}
    for word, record in maps.items():
        assert record == expected["maps"][word], word
        direct = record["log_H_word_over_H_E_e105"][1]
        rebased = d_bounds[word]["upper_over_D_e105"] - gain[0]
        assert rebased == d_bounds[word]["upper_over_E_e105"]
        minimum = min(direct, rebased)
        assert Q(minimum, LOG_GRID) == Q(record["combined_upper"])
        report[word] = {"direct": direct, "rebased": rebased, "upper": minimum}
    return report


def intersect(a, b):
    lo, hi = max(a.low, b.low), min(a.high, b.high)
    assert lo <= hi
    return type(a)(lo, hi)


def physical_boxes(word, terminal, c, broad, step):
    """Three backward ratio and forward transverse intersections from R552."""
    e = (1-c)/(1+c)
    hs = [broad[2]] * len(word)
    for _ in range(3):
        ratios = [terminal]
        for row, h in reversed(list(zip(word, hs, strict=True))):
            sign = 1 if row == "1" else -1
            multiplier = c if row == "3" else (1 + sign*e*h)/(1-e)
            ratios.append(ratios[-1]/multiplier)
        states = [(ratios[-1], *broad)]
        for row, ratio in zip(word, reversed(ratios[:-1]), strict=True):
            image = step(states[-1], row, c)
            states.append(tuple(intersect(x, y) for x, y in zip(image, (ratio, *broad), strict=True)))
        hs = [intersect(h, state[3]) for h, state in zip(hs, states[:-1], strict=True)]
    return states


def backward_bound(word, guide, candidate, terminal, c, arithmetic, alternate=False):
    """Eliminate the ratio difference from the common terminal cut backwards."""
    dot, matrix = arithmetic["dot"], arithmetic["matrix"]
    constraint = (0, 0, 0)
    if alternate:
        # Exact score secant with the quotient split by u first, then t.
        _, u0, t0, _ = guide[-1]
        _, _, t1, _ = candidate[-1]
        balance = 8 - 4*(terminal-1).square()/(1+terminal.square())
        score_row = (
            -balance/(1+t1).square(),
            -balance*(1-u0)*(2+t0+t1)/((1+t0).square()*(1+t1).square()),
            0,
        )
    else:
        paired = arithmetic["paired"](guide[-1], candidate[-1])
        score_row = arithmetic["score"]((arithmetic["D"].lift(terminal), *paired[1:])).row[1:]
    minimum_pivot = arithmetic["UNIT"]
    for row, a, b in reversed(list(zip(word, guide[:-1], candidate[:-1], strict=True))):
        # Swapping states gives a different exact product/quotient expansion.
        phase, *transverse = matrix(row, b, a, c) if alternate else matrix(row, a, b, c)
        r_column, *columns = zip(*transverse, strict=True)
        pivot = phase[0] - dot(constraint, r_column)
        assert pivot.low > 0, (word, row)
        minimum_pivot = min(minimum_pivot, pivot.low)
        constraint = tuple((dot(constraint, col)-a)/pivot
                           for a, col in zip(phase[1:], columns, strict=True))
        ratio_score = dot(score_row, r_column)
        score_row = tuple(dot(score_row, col) + ratio_score*p
                          for col, p in zip(columns, constraint, strict=True))
    delta = tuple(b-a for a, b in zip(guide[0][1:], candidate[0][1:], strict=True))
    return dot(score_row, delta), minimum_pivot


def verify_overlap(overlaps, layers, gains, terminal, strength, gap, native, budget, ratio_intervals):
    prefix_rows = DEPTH - SUFFIX_ROWS
    assert len(layers) == prefix_rows + 1 and overlaps
    assert all(centers + word.count("3") == 43
               for word, keys in overlaps.items() for centers, _ in keys)
    reference = json.loads(pinned(
        REFERENCE,
        "34eb9da596b946d7d8eb213e3a06393075fdc2579aba3700c196f0acf7fe2f6f",
    ))
    assert list(map(str, strength)) == reference["strength_bracket"]
    assert [terminal.lo, terminal.hi] == reference["ratio_window_numerators"]
    overlap_joins = sum(layers[-1][key][1] for keys in overlaps.values() for key in keys)
    assert overlap_joins == reference["coarse_ratio"]["words"]["overlap"]
    assert sum(map(len, overlaps.values())) == reference["coarse_ratio"]["classes"]["overlap"]
    for word, keys in overlaps.items():
        archived = reference["coarse_ratio"]["per_suffix"][word]
        assert len(keys) == archived["classes"]["overlap"]
        assert sum(layers[-1][key][1] for key in keys) == archived["words"]["overlap"]
    comparison = e_upper_bounds(overlaps, gap, strength, budget)

    pinned(SECANT, "8a43dc3181e6acef9aa0bef41b31829c3e6b545e5746746749edbdb189a71588")
    arithmetic = run_path(str(SECANT))
    I, unit, path = (arithmetic[key] for key in ("I", "UNIT", "path"))
    a, b = strength
    c = I.bounds(1-b, 1-a)
    target = I.bounds(Q(terminal.lo, GRID), Q(terminal.hi, GRID))
    guide = reference["admitted_guide"]
    period, ending, loop = guide["period"], guide["ending"], guide["loop_tag"]
    guide_word = period*245 + ending
    assert len(ending) == DEPTH and ending[-SUFFIX_ROWS:] in overlaps
    assert guide_word == guide["word"] and native.tagged(guide["root_entry"]) == loop
    assert native.tagged(period, loop) == loop
    assert native.tagged(ending, loop) == guide["terminal_tag"] == 10
    assert 10 in native.ACCEPT
    lo, hi = map(Q, guide["inlet_bracket"])
    assert 0 < lo < hi
    margins = [
        target.low - path(guide_word, I.point(lo), c)[-1][0].high,
        path(guide_word, I.point(hi), c)[-1][0].low - target.high,
    ]
    assert min(margins) > 0
    guide_path = path(guide_word, I.bounds(lo, hi), c)
    centers = guide_word.count("3")
    transfer = 5*Q(5, 8)**(len(guide_word)-centers)*Q(17, 40)**centers
    assert (transfer*10**170).__ceil__() == guide["transfer_ceiling_e170"]
    transfer_box = I.bounds(-transfer, transfer)
    m = Q(137, 10000)
    broad = (I.bounds(0, Q(1, 16)), I.bounds(0, m), I.bounds(-m, m))
    rooted_state = path(ending, I.point(Q(3, 4)), c)[-1]
    rooted_excess = arithmetic["score"](rooted_state)-Q(196, 25)
    assert rooted_state[0].high < target.low and rooted_excess.high < 0
    assert native.tagged(ending[:prefix_rows]) == native.tagged(ending) == 10

    tree = {}
    dispositions = Counter()

    def visit(word, classes):
        free = DEPTH-len(word)
        layer = layers[free]
        joins = sum(layer[key][1] for key in classes)
        node = tree[word] = {"incoming_joins": joins, "incoming_classes": len(classes)}
        assert joins > 0

        def close(disposition):
            node["disposition"] = disposition
            dispositions[disposition] += 1

        # Each child class maps to exactly one parent class. Closed overlap is
        # retested before sending the remaining classes to a score comparison.
        active = {key for key, image, _ in ratio_intervals(word, layer, gains, budget.ONE)
                  if key in classes and image.lo <= terminal.hi and terminal.lo <= image.hi}
        active_joins = sum(layer[key][1] for key in active)
        node["ratio_excluded_joins"] = joins-active_joins
        if not active:
            close("terminal_ratio")
            return joins
        if not free:
            assert native.tagged(word) == 10
            state = path(word, I.point(Q(3, 4)), c)[-1]
            excess = arithmetic["score"](state)-Q(196, 25)
            if state[0].high < target.low or target.high < state[0].low or excess.high < 0:
                node["root_score_excess_e160"] = excess.out(REPORT_DIGITS)
                close("exact_root")
                return joins
            raise ValueError(f"Unresolved exact depth-127 word {word}")
        candidate = physical_boxes(word, target, c, broad, arithmetic["step"])
        inlet = candidate[0][0]
        gap_numerator = min(
            max(Q(inlet.low, unit)-Q(layer[key][0].hi, GRID),
                Q(layer[key][0].lo, GRID)-Q(inlet.high, unit))
            for key in active
        )
        if gap_numerator > 0:
            node["inlet_gap_lower_e160"] = (gap_numerator*10**REPORT_DIGITS).__floor__()
            assert node["inlet_gap_lower_e160"] > 0
            close("inlet_ratio")
            return joins
        shared = 0
        for x, y in zip(reversed(word), reversed(guide_word)):
            if x != y:
                break
            shared += 1
        assert shared >= 40
        guide_tail, candidate_tail = guide_path[-shared-1:], candidate[-shared-1:]
        sign, pivot = backward_bound(word[-shared:], guide_tail, candidate_tail, target, c, arithmetic)
        upper = (sign+transfer_box).out(REPORT_DIGITS)[1]
        node.update(shared_rows=shared, upper_e160=upper, pivot_lower_e12=pivot*10**12//unit)
        if upper < 0:
            close("negative")
            return joins

        close("split")
        partition_joins = 0
        for row in ROWS:
            child = {
                (centers, context) for centers, context in layers[free-1]
                if (centers+(row == "3"), (context+row)[-MEMORY:]) in active
            }
            if child:
                partition_joins += visit(row+word, child)
        assert partition_joins == active_joins
        return joins

    excluded_e, excluded_tree = 0, 0
    for word, keys in sorted(overlaps.items()):
        if comparison[word]["upper"] < 0:
            excluded_e += sum(layers[-1][key][1] for key in keys)
        else:
            excluded_tree += visit(word, keys)
    residual = overlap_joins - excluded_e - excluded_tree
    assert residual == 0
    weakest = max((word for word in tree if tree[word]["disposition"] == "negative"),
                  key=lambda word: tree[word]["upper_e160"])
    archived_signs = {
        word: row["matched_sign"]["H_word_minus_guide_profile_e160"][1]
        for word, row in reference["signed_predecessor_tree"].items() if row["disposition"] == "negative"
    }
    audit_word = max(archived_signs, key=archived_signs.__getitem__)
    shared = reference["signed_predecessor_tree"][audit_word]["matched_sign"]["shared_rows"]
    candidate = physical_boxes(audit_word, target, c, broad, arithmetic["step"])
    alternate, pivot = backward_bound(audit_word[-shared:], guide_path[-shared-1:],
                                      candidate[-shared-1:], target, c, arithmetic, alternate=True)
    weakest_alternate = (alternate + transfer_box).out(REPORT_DIGITS)
    return {
        "overlap_center_count": 43,
        "overlap_classes": sum(map(len, overlaps.values())),
        "overlap_joins": overlap_joins,
        "original_overlap_classes_by_suffix": {word: sorted(keys) for word, keys in overlaps.items()},
        "E_upper_comparison_e105": comparison,
        "E_excluded_roots": sum(row["upper"] < 0 for row in comparison.values()),
        "E_excluded_joins": excluded_e,
        "tree_excluded_joins": excluded_tree,
        "tree_dispositions": dispositions,
        "r552_tree_dispositions": reference["tree_dispositions"],
        "tree": tree,
        "admitted_guide": guide,
        "matching_straddle_margins_e179": margins,
        "weakest_signed_leaf": weakest,
        "weakest_signed_leaf_upper_e160": tree[weakest]["upper_e160"],
        "r552_weakest_leaf": audit_word,
        "r552_weakest_leaf_alternate_secant_e160": weakest_alternate,
        "r552_weakest_leaf_alternate_pivot_lower_e12": pivot*10**12//unit,
        "rooted_control_ratio_e100": rooted_state[0].out(100),
        "rooted_control_score_excess_e100": rooted_excess.out(100),
        "minimum_pivot_lower_e12": min(node["pivot_lower_e12"] for node in tree.values()
                                       if "pivot_lower_e12" in node),
        "minimum_inlet_gap_lower_e160": min(node["inlet_gap_lower_e160"] for node in tree.values()
                                           if node["disposition"] == "inlet_ratio"),
        "residual_upper": residual,
    }
