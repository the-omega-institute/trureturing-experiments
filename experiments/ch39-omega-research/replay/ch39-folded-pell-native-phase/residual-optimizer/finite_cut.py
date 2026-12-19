"""Recompute the R569 P9 cover and the reviewed R572 rooted boundary."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import comb


GRID = 10**90
SCORE_SCALE = 16
PASSES = 3
ROWS = "123"
MIRROR = str.maketrans("12", "21")
U = "132231"
B = "13223231"
D = B + U * 3
LAST_DEPTH = 257


class Comparison:
    """The R569 matched pullback at fixed strength and terminal ratio."""

    def __init__(self, kernel, prior, edges, eta, window, ending, follow):
        self.a = kernel
        self.edges = edges
        self.follow = follow
        self.old = prior
        self.enc = kernel.Enclosure(eta, window, window)
        # Match the original P9 guide length and enclose its invariant inlet.
        extension = max(48, LAST_DEPTH - len(ending) + 36)
        self.guide = D * ((extension + len(D) - 1) // len(D)) + ending
        self.guide_path = prior.path_for(kernel, self.enc, self.guide, False)

    def contrast(self, cylinder):
        path = self.old.path_for(self.a, self.enc, cylinder, False)
        shared = self.a.trailing_word(self.guide, cylinder)
        count = len(shared)
        gap, divisor = self.scaled_pullback(shared, self.guide_path[-count-1:], path[-count-1:])
        assert divisor * 10000 > 8128 * GRID
        return {"shared": count, "scaled_gap": [gap.lo, gap.hi], "minimum_divisor": divisor}

    def scaled_pullback(self, shared, guide, candidate):
        # This is the pinned pullback with a positive scaling of the score row.
        a = self.a
        left_ss, left_t = guide[-1][1:3]
        right_t = candidate[-1][2]
        left_norm, right_norm = (1+left_t)*(1+left_t), (1+right_t)*(1+right_t)
        score = (-1/right_norm, -(1-left_ss)*(2+left_t+right_t)/(left_norm*right_norm), a.Interval(0))
        ratio = (a.Interval(0),)*3
        lower = GRID
        rows = list(zip(shared, guide[:-1], candidate[:-1], strict=True))
        for row, left, right in reversed(rows):
            ratio_row, *other_rows = a.matrix(row, left, right, self.enc.c, self.enc.e)
            m, affine = ratio_row[0], ratio_row[1:]
            b = tuple(entries[0] for entries in other_rows)
            columns = tuple(zip(*(entries[1:] for entries in other_rows), strict=True))
            denominator = m-a.dot(ratio, b)
            assert denominator.lo > 0
            lower = min(lower, denominator.lo)
            ratio = tuple((a.dot(ratio, col)-term)/denominator
                          for col, term in zip(columns, affine, strict=True))
            score_b = a.dot(score, b)
            score = tuple(SCORE_SCALE*(a.dot(score, col) + score_b*slope)
                          for col, slope in zip(columns, ratio, strict=True))
        delta = tuple(y-x for x, y in zip(guide[0][1:], candidate[0][1:], strict=True))
        return a.balance(self.enc.window)*a.dot(score, delta), lower

    def rooted_stop(self, word):
        depth = len(word)
        physical = word.translate(MIRROR) if depth % 2 else word
        tag = self.follow(self.edges, physical)
        required = 10 if depth % 2 else 4
        ratio = self.a.trace(word, self.enc.I(Fraction(3, 4)), self.enc.c, self.enc.e)[-1][0]
        disjoint = ratio.hi < self.enc.window.lo or ratio.lo > self.enc.window.hi
        return {'tag': tag, 'required_tag': required, 'ratio_times_grid': [ratio.lo, ratio.hi],
                'ratio_disjoint': disjoint, 'excluded': disjoint or tag != required}


def replay_cover(comparison, eight, layers_sha256):
    live = eight
    layers = []
    permanent = rooted = 0
    for depth in range(153, LAST_DEPTH + 1):
        records, remaining = [], []
        for word in live:
            assert len(word) == depth
            bound = comparison.contrast(word)
            record = {"word_even": word, "bound": bound}
            if bound["scaled_gap"][1] < 0:
                permanent += 1
            else:
                stop = comparison.rooted_stop(word)
                assert stop["ratio_disjoint"] and stop["tag"] == stop["required_tag"]
                record["rooted_stop"] = stop
                rooted += 1
                remaining.append(word)
            records.append(record)
        layers.append({"depth": depth, "records": records, "remaining_even": remaining})
        live = [row + word for word in remaining for row in ROWS]
    digest = sha256(json.dumps(layers, sort_keys=True).encode("utf-8")).hexdigest()
    if digest != layers_sha256:
        raise ValueError("Recomputed P9 cover differs from the original R569 layers")
    assert (permanent, rooted) == (386, 192)
    return remaining, permanent, rooted


def replay_boundary(independent, glue, edges, suffixes, routes, pairs, prefix_tags, permanent, roots):
    # These are the R572 checks, with the original Pauli arithmetic supplied by its verifier.
    interval = independent["Interval"]
    follow = independent["follow"]
    rooted_ratio = independent["rooted_ratio"]
    report_grid = independent["REPORT_GRID"]
    eta = tuple(map(Fraction, glue["eta"]))
    j_lo, j_hi = (interval.point(v) for v in glue["terminal_ratio"])
    original_grid = glue["grid"]
    records = []
    for added, reported, lower, upper in zip(
            (1, 2, 3), glue["boundary_rooted_stops"],
            ("0.07746788", "0.12241840", "0.020002625"),
            ("0.07746789", "0.12241841", "0.020002626"), strict=True):
        depth = 257+added
        stops = []
        for head in product("123", repeat=added):
            for suffix in suffixes:
                word = "".join(head)+suffix
                physical = word.translate(MIRROR) if depth % 2 else word
                tag = follow(edges, physical)
                assert tag == (10 if depth % 2 else 4)
                ratio = rooted_ratio(physical, eta)
                if ratio.hi < j_lo.lo:
                    gap = j_lo-ratio
                else:
                    assert ratio.lo > j_hi.hi
                    gap = ratio-j_hi
                stops.append({"normalized_word": word, "physical_word": physical,
                              "tag": tag, "ratio": ratio.report(), "separation_from_J_plus": gap.report()})
        assert len(stops) == len({item["physical_word"] for item in stops}) == reported["root_stops"]
        assert depth == reported["depth"]
        smallest = min(stops, key=lambda item: item["separation_from_J_plus"][0])
        assert smallest["normalized_word"] == reported["nearest_word_even_normalized"]
        minimum = smallest["separation_from_J_plus"][0]
        minimum_upper = min(item["separation_from_J_plus"][1] for item in stops)
        original = Fraction(reported["minimum_separation_times_grid"], original_grid)
        assert Fraction(lower) < Fraction(minimum, report_grid)
        assert Fraction(minimum_upper, report_grid) < Fraction(upper)
        assert Fraction(lower) < original < Fraction(upper)
        records.append({"depth": depth, "count": len(stops), "minimum_separation_strict_lower": lower,
                        "minimum_separation_strict_upper": upper,
                        "minimum_enclosure": [minimum, minimum_upper], "checks": stops})

    return {
        "issue": 8453,
        "strength_eta_closed": glue["eta"],
        "terminal_ratio_J_plus_closed": glue["terminal_ratio"],
        "grid": report_grid,
        "arithmetic_grid": independent["GRID"],
        "jacobian_block_size": independent["BLOCK"],
        "reachable_tag_parity_pairs": len(pairs),
        "compatible_older_prefix_tags_by_total_depth_parity": prefix_tags,
        "validated_profile_routes": routes,
        "r569_cover": {"permanent_comparisons": permanent, "root_checks": roots, "last_depth": 257},
        "boundary": records,
        "necessary_even_suffixes": suffixes,
        "necessary_odd_suffixes": [word.translate(MIRROR) for word in suffixes],
    }


def replay_rooted_cut(kernel, native, prior, original):
    """Check the exact finite prepends of the inherited length-257 endings."""
    eta = prior["strength_eta_closed"]
    window = prior["terminal_ratio_J_plus_closed"]
    left, right = map(Fraction, window)
    endings = prior["necessary_even_suffixes"]
    grid = original["report_grid"]
    threshold = Fraction(196, 25)
    assert native["SEED"] == (2, 1, 1, -2)
    assert native["CENTER_SCORE_STATES"] == {4, 10}
    assert len(set(endings)) == 2 and all(len(ending) == LAST_DEPTH for ending in endings)

    # Match the R573/R574 outward chart arithmetic and restore the caller's grid.
    arithmetic = kernel.Interval.__init__.__globals__
    saved_grid = arithmetic["GRID"]
    arithmetic["GRID"] = original["chart_grid"]
    groups = []
    try:
        enclosure = kernel.Enclosure(tuple(map(Fraction, eta)), (left, right), (left, right))
        for depth in range(261, 265):
            for ending in endings:
                expected = original["groups"][len(groups)]
                assert (depth, ending[:3]) == (expected["depth"], expected["ending_head"])
                groups.append(replay_rooted_group(
                    kernel, enclosure, native["follow"], depth, ending, (left, right),
                    grid, threshold, expected))
    finally:
        arithmetic["GRID"] = saved_grid
    assert len(groups) == len(original["groups"])

    return {
        "issue": 8453,
        "root_seed": list(native["SEED"]),
        "root_tag": 0,
        "root_chart": ["3/4", "0", "0", "0"],
        "eta_closed": eta,
        "J_plus_closed": window,
        "squared_threshold": str(threshold),
        "necessary_even_suffixes": endings,
        "necessary_odd_suffixes": prior["necessary_odd_suffixes"],
        "report_grid": grid,
        "groups": groups,
        "additional_checked_words": sum(group["routes"] for group in groups),
        "last_excluded_nonempty_depth_at_crossing": 264,
        "first_possible_nonempty_depth_at_crossing": 265,
    }


def replay_rooted_group(kernel, enclosure, follow, depth, ending, window, grid, threshold, expected):
    left, right = window
    physical_ending = ending.translate(MIRROR) if depth % 2 else ending
    required_tag = 10 if depth % 2 else 4
    rows, score_bounds, gaps = [], [], []
    sides = {"above": 0, "below": 0}
    for letters in product(ROWS, repeat=depth - LAST_DEPTH):
        prefix = "".join(letters)
        physical_prefix = prefix.translate(MIRROR) if depth % 2 else prefix
        prefix_tag = follow(physical_prefix)
        tag = follow(physical_ending, prefix_tag)
        assert tag == required_tag
        word = physical_prefix + physical_ending
        state = kernel.trace(word, kernel.Interval(Fraction(3, 4)), enclosure.c, enclosure.e)[-1]
        ratio = state[0].grid_pair(grid)
        lo, hi = (Fraction(endpoint, grid) for endpoint in ratio)
        if hi < left:
            side, gap = "below", (left - hi, left - lo)
        else:
            assert lo > right, (word, ratio)
            side, gap = "above", (lo - right, hi - right)
        sides[side] += 1
        gaps.append((gap, physical_prefix))
        rows.append([prefix, physical_prefix, prefix_tag, tag, side, ratio])

        # In either accepting tag, the extra absolute branch |x+z| is at most 2.
        bell_lo, bell_hi = kernel.score(state).grid_pair(grid)
        score = (bell_lo, max(bell_hi, 4 * grid))
        assert Fraction(score[1], grid) < threshold, word
        score_bounds.append(score)

    assert len(rows) == expected["routes"] == 3 ** (depth - LAST_DEPTH)
    assert sides == expected["ratio_sides"]
    ratio_digest = sha256(json.dumps(rows, separators=(",", ":")).encode("utf-8")).hexdigest()
    assert ratio_digest == expected["ratio_records_sha256"], (depth, ending[:3], ratio_digest)
    if "score_bounds_sha256" in expected:
        score_digest = sha256(json.dumps(score_bounds, separators=(",", ":")).encode("utf-8")).hexdigest()
        assert score_digest == expected["score_bounds_sha256"], (depth, ending[:3], score_digest)

    nearest, second = sorted(gaps)[:2]
    assert nearest[0][1] < second[0][0]
    assert nearest[1] == expected["nearest_physical_prefix"]
    return {
        "depth": depth, "ending_head": ending[:3], "physical_ending_head": physical_ending[:3],
        "routes": len(rows), "terminal_tag": required_tag, "ratio_sides": sides,
        "nearest_physical_prefix": nearest[1],
        "minimum_gap_to_J_plus": list(map(str, nearest[0])),
        "maximum_H_upper_times_grid": max(hi for _, hi in score_bounds),
        "ratio_records_sha256": ratio_digest,
    }


def rooted_prefix_layers(enc, transitions, length):
    """Enclose each row-3 class and count its literal prefixes by native tag."""
    root = tuple(enc.I(value) for value in (Fraction(3, 4), 0, 0, 0))
    layers = [({0: root}, {0: Counter({0: 1})})]
    for _ in range(length):
        boxes, counts = layers[-1]
        next_boxes, next_counts = {}, {}
        for k, box in boxes.items():
            for index, row in enumerate(ROWS):
                new_k = k + (row == "3")
                image = enc.step(box, row)
                old = next_boxes.get(new_k, image)
                next_boxes[new_k] = tuple(
                    enc.I.bounds(min(x.lo, y.lo), max(x.hi, y.hi))
                    for x, y in zip(old, image, strict=True)
                )
                tags = next_counts.setdefault(new_k, Counter())
                for tag, count in counts[k].items():
                    tags[transitions[tag][index]] += count
        layers.append((next_boxes, next_counts))
    return layers


def rooted_score_upper(enc, state):
    ratio, ss, t, _ = state
    lo, hi = ratio.grid_pair(enc.grid)
    # The balance increases up to R=1 and decreases thereafter.
    r = max(Fraction(lo, enc.grid), min(Fraction(1), Fraction(hi, enc.grid)))
    balance = 4 * (1 + r)**2 / (1 + r*r)
    shape = (1 - Fraction(ss.lo, enc.grid)) / (1 + Fraction(t.lo, enc.grid))**2
    # The extra absolute branch in accepting tags 4 and 10 is |x+z| <= 2.
    return max(4, balance * shape)


def rooted_binned_score_upper(enc, ratio, ending, tail_length, bins):
    """Enclose the score on each closed terminal-ratio bin."""
    ending = ending[-tail_length:]
    lo, hi = (Fraction(value, enc.grid) for value in ratio.grid_pair(enc.grid))
    width = (hi - lo) / bins
    upper = Fraction(0)
    for bin_index in range(bins):
        terminal = enc.I(lo + bin_index * width, lo + (bin_index + 1) * width)
        shapes = [enc.box] * (len(ending) + 1)
        # Each sweep keeps every trajectory in the bin. The gain depends on
        # the incoming shape, and the forward pass encloses the outgoing shape.
        for _ in range(2):
            ratios = [terminal] * (len(ending) + 1)
            for index in reversed(range(len(ending))):
                row = ending[index]
                h = shapes[index][2]
                sign = 1 if row == "1" else -1
                gain = enc.c if row == "3" else (1 + sign * enc.e * h) / (1 - enc.e)
                ratios[index] = ratios[index + 1] / gain
            for index, row in enumerate(ending):
                shapes[index + 1] = enc.step((ratios[index], *shapes[index]), row)[1:]
        upper = max(upper, rooted_score_upper(enc, (terminal, *shapes[-1])))
    return upper


def replay_rooted_class(enc, inlet, length, k, ending, windows, threshold, refine, terminal_bins):
    state = inlet
    for row in ending:
        state = enc.step(state, row)
    lo, hi = (Fraction(value, enc.grid) for value in state[0].grid_pair(enc.grid))
    left, right = windows[0]
    if hi < left or lo > right:
        side = "below" if hi < left else "above"
        gaps = tuple(a - hi if side == "below" else lo - b for a, b in windows)
        upper = rooted_score_upper(enc, state)
        if upper >= threshold and terminal_bins is not None:
            upper = rooted_binned_score_upper(enc, state[0], ending, *terminal_bins)
        if upper < threshold:
            return [(side, gaps, upper, comb(length, k) * 2**(length - k), 1)]
    if refine is None:
        raise ValueError(f"Unresolved rooted class: depth {length + LAST_DEPTH}, {ending[:3]=}, {k=}")
    return refine(length, k, ending, windows, threshold)


def replay_rooted_extension(kernel, native, prior, narrow, last_depth, refine, terminal_bins):
    """Continue the pinned rooted frontier using exhaustive prefix partitions."""
    eta = tuple(map(Fraction, prior["eta_closed"]))
    wide = tuple(map(Fraction, prior["J_plus_closed"]))
    narrow = tuple(map(Fraction, narrow))
    assert wide[0] < narrow[0] < narrow[1] < wide[1]
    enc = kernel.Enclosure(eta, wide, wide)
    assert native["SEED"] == tuple(prior["root_seed"]) == (2, 1, 1, -2)
    assert prior["root_tag"] == 0 and prior["root_chart"] == ["3/4", "0", "0", "0"]
    threshold = Fraction(prior["squared_threshold"])
    assert threshold == Fraction(196, 25)
    first_depth = prior["first_possible_nonempty_depth_at_crossing"]
    assert first_depth == prior["last_excluded_nonempty_depth_at_crossing"] + 1
    assert LAST_DEPTH < first_depth <= last_depth
    endings = prior["necessary_even_suffixes"]
    assert len(set(endings)) == 2 and all(len(ending) == LAST_DEPTH for ending in endings)
    reflected = [ending.translate(MIRROR) for ending in endings]
    assert prior["necessary_odd_suffixes"] == reflected

    layers = rooted_prefix_layers(enc, native["TRANSITIONS"], last_depth - LAST_DEPTH)
    report_grid = prior["report_grid"]
    groups = []
    for depth in range(first_depth, last_depth + 1):
        length = depth - LAST_DEPTH
        parity = depth % 2
        terminal = 10 if parity else 4
        assert terminal in native["ACCEPTING"] and terminal in native["CENTER_SCORE_STATES"]
        for ending, physical in zip(endings, reflected if parity else endings, strict=True):
            classes = []
            for k, tags in sorted(layers[length][1].items()):
                assert {native["follow"](physical, tag) for tag in tags} == {terminal}
                blocks = replay_rooted_class(
                    enc, layers[length][0][k], length, k, physical, (wide, narrow), threshold,
                    refine, terminal_bins.get(depth),
                )
                side_counts = Counter()
                for side, _, _, count, _ in blocks:
                    side_counts[side] += count
                routes = sum(side_counts.values())
                assert routes == sum(tags.values()) == comb(length, k) * 2**(length - k)
                gaps = [min(pair[i] for _, pair, _, _, _ in blocks) for i in range(2)]
                gap_bounds = [int(gap * report_grid) for gap in gaps]
                upper = max(score for _, _, score, _, _ in blocks)
                rounded_upper = -int(-upper * report_grid // 1)
                assert min(gap_bounds) > 0 and Fraction(rounded_upper, report_grid) < threshold
                classes.append({
                    "row_3_count": k, "routes": routes, "ratio_side_counts": dict(side_counts),
                    "prefix_tag_counts": dict(tags), "closed_blocks": sum(block[4] for block in blocks),
                    "J_plus_gap_lower": gap_bounds[0], "R571_window_gap_lower": gap_bounds[1],
                    "H_upper": rounded_upper,
                })
            assert len(classes) == length + 1 and sum(row["routes"] for row in classes) == 3**length
            groups.append({
                "depth": depth, "ending_head": ending[:3], "physical_ending": physical,
                "terminal_tag": terminal, "classes": classes,
            })

    return {
        "issue": prior["issue"],
        "root_seed": prior["root_seed"], "root_tag": prior["root_tag"], "root_chart": prior["root_chart"],
        "eta_closed": list(map(str, eta)), "retention_c_closed": [str(1 - eta[1]), str(1 - eta[0])],
        "J_plus_closed": list(map(str, wide)), "R571_narrow_ratio_closed": list(map(str, narrow)),
        "squared_threshold": str(threshold), "necessary_even_suffixes": endings,
        "necessary_odd_suffixes": reflected, "chart_grid": enc.grid, "report_grid": report_grid,
        "groups": groups,
        "additional_checked_words": sum(row["routes"] for group in groups for row in group["classes"]),
        "last_excluded_nonempty_depth_at_crossing": last_depth,
        "first_possible_nonempty_depth_at_crossing": last_depth + 1,
    }
