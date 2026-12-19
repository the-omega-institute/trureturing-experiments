#!/usr/bin/env python3
"""Exact closed-band exclusion for rooted finite Pell words."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from runpy import run_path

from interval_guide import GRID, ONE, Box as I, Jet, audit_grid, terminal
from replay import (
    CEILING, HERE, REPORT, ROWS, SWAP, T, checked_guide, endpoints, guide_score,
    local_error, preimages, refine, replay, score_report, transport,
)

B = F("0.187101096662163536144233935499481236628394184")
B_REFINED = F("0.187101096662163536144233935499481236628346385448")
CUTOFF = 38
REFINED_CUTOFF = 39
TAGS = {"132": {2, 10}, "231": {0, 4}}
R522_DEPTHS = (20, 23, 26, 29)
R522_SHA256 = "457a40ad48c32c118d7cb797b0c14d981ac90470f309b1a8fb7c2a28d59e2a5b"
REFINED_TAIL_SHA256 = "8f51c3b5a016d151cd4361b5fe523f8863144c236ca5c73fc0dace4ca82da333"


class PauliBox(I):
    """Outward grid used by the independent R524 Pauli recurrence."""
    __slots__ = ()
    scale = 10**75


def report_bytes(report):
    return (json.dumps(report, indent=2) + "\n").encode()


def stage_bounds(stages, eta, final_words, follow):
    """Transport the verified checkpoint bounds and check their reverse tree."""
    full, suffix = {}, {}
    for pin, nodes in stages:
        for node in nodes:
            if node["classification"] == "inadmissible":
                continue
            word = node["word"]
            for bounds, field in ((full, "guide_upper_excess_e50"),
                                  (suffix, "profile_upper_excess_e50")):
                upper = transport(T + F(node[field], REPORT), pin, eta)
                bounds[word] = min(bounds.get(word, upper), upper)

    tree = {}

    def visit(word):
        children = tuple(row + word for row in ROWS if row + word in suffix)
        if children:
            assert children == legal_children(word, follow)
        tree[word] = children
        for child in children:
            visit(child)

    visit("132")
    assert tree.keys() == suffix.keys()
    assert max(map(len, tree)) == CUTOFF
    leaves = {word for word, children in tree.items() if not children}
    assert final_words <= leaves
    return tree, full, suffix, leaves - final_words


def legal_children(word, follow):
    return tuple(row + word for row in ROWS if preimages(follow, row + word, TAGS["132"]))


def fresh_guide(word, eta, error, *, refined):
    """Certify a secant trial in the common curvature domain."""
    previous, trial = F("1.00155"), F("1.00155001")
    _, _, _, derivative = guide_score(word, I.make(previous), eta)
    old = F(derivative.lo + derivative.hi, 2 * GRID)
    # The two archived ledgers used different rational trial stopping rules.
    scale = 10**56 if refined else GRID
    goal = max(F(1, 10**48), error / 128)
    for _ in range(12 if refined else 10):
        ratio, score, slope, derivative = guide_score(word, I.make(trial), eta)
        current = F(derivative.lo + derivative.hi, 2 * GRID)
        ratio_lo, ratio_hi = endpoints(ratio)
        if F(3, 4) <= ratio_lo <= ratio_hi <= F(4, 3):
            slope_bound = max(map(abs, endpoints(slope)))
            if refined:
                ready = slope_bound < F(1, 10**25)
            else:
                low, high = endpoints(score)
                q = F(5, 3) * slope_bound**2
                ready = q < 1 and (high / (1 - q) - low <= goal or old == current)
            if ready:
                return trial, checked_guide(word, eta, trial)[1]
        assert old != current
        next_trial = trial - current * (trial - previous) / (current - old)
        assert F(1, 2) < next_trial < 2
        previous, trial, old = trial, F((next_trial * scale).__floor__(), scale), current
    raise AssertionError(("guide trial did not converge", word))


def finite_cover(tree, full, suffix, roots, eta, follow, *, refined):
    """Split a single reverse cover and collect eligible rooted endings."""
    cutoff = REFINED_CUTOFF if refined else CUTOFF
    visited = 0
    archive_leaves, fresh_leaves = [], []
    trials, endings = [], []

    def refresh(word):
        error = local_error(word, eta, exact_e=True)
        inlet, guide = fresh_guide(word, eta, error, refined=refined)
        trials.append((word, inlet, guide, error))
        full[word] = min(full.get(word, guide), guide)
        suffix[word] = min(suffix.get(word, guide + error), guide + error)

    if not refined:
        # Preserve all 62 independent trial rows in the original ledger.
        for word in sorted(roots):
            refresh(word)
            assert suffix[word] < T

    def visit(word, inherited):
        nonlocal visited
        visited += 1
        upper = min(suffix.get(word, inherited), inherited)
        if upper < T:
            leaves = fresh_leaves if not refined and word in roots else archive_leaves
            leaves.append((word, upper))
            return
        if refined and (word in roots or word not in tree):
            refresh(word)
            upper = min(suffix[word], inherited)
            if upper < T:
                fresh_leaves.append((word, upper))
                return

        own_upper = min(upper, full[word])
        if own_upper >= T:
            for oriented in (word, word.translate(SWAP)):
                tag = follow(oriented, 0)
                if tag in TAGS[oriented[-3:]]:
                    endings.append((oriented, tag, own_upper))

        assert len(word) < cutoff, ("unresolved canonical suffix", word, upper)
        children = tree.get(word) or legal_children(word, follow)
        assert children
        assert refined or word in tree and all(child in tree for child in children)
        assert len(word) >= CUTOFF or all(child in tree for child in children)
        for child in children:
            visit(child, upper)

    visit("132", F(8))
    assert len(endings) == len({word for word, _, _ in endings})
    return visited, archive_leaves, fresh_leaves, trials, endings


def strength(eta):
    return eta / (2 - eta)


def residual_end(eta, upper):
    last_e = strength(eta) + F(5, 2) * (upper / T - 1)
    end = min(CEILING, 2 * last_e / (1 + last_e))
    assert eta <= end <= CEILING
    return end


def check_word(word, tag, upper, seed):
    """Evaluate both outward recurrences on the original closed band."""
    end = residual_end(B, upper)
    c = I.make(1 - end, 1 - B)

    retention = Jet(c, dc=ONE)
    inlet = Jet(I.make(F(3, 4)))
    for row in word:
        inlet *= retention if row == "3" else (1 + retention) / (2 * retention)
    ratio, s, t, _ = terminal(word, inlet, retention)
    chart = (4 * (1 + ratio).sq() * (1 - s.sq()) / ((1 + ratio.sq()) * (1 + t).sq())).value

    state = tuple(map(I.make, seed))
    for row in word:
        x, a, b, z = (value if preserved == row else c * value
                      for preserved, value in zip("3123", state, strict=True))
        normalizer = 1 + 2 * x.sq() + a.sq() + b.sq() + z.sq()
        state = tuple(value / normalizer for value in
                      (2 * x * (1 + z), 2 * (a + b * z), 2 * (b + a * z),
                       2 * (z + x.sq() + a * b)))
    x, a, b, _ = state
    pauli = (2 * x + a + b).sq()
    assert max(chart.lo, pauli.lo) <= min(chart.hi, pauli.hi)
    assert F(max(chart.hi, pauli.hi), GRID) < T
    return {
        "word": word, "terminal_tag": tag,
        "closed_strength": [str(B), str(end)],
        "guide_upper_excess_e50": score_report(upper),
        "chart_excess_upper_e15": ((F(chart.hi, GRID) - T) * 10**15).__ceil__(),
        "pauli_excess_upper_e15": ((F(pauli.hi, GRID) - T) * 10**15).__ceil__(),
        "terminal_ratio_interval": list(map(str, endpoints(ratio.value))),
    }


def physical_score(word, lo, hi, seed):
    """Squared Bell arm in Pauli coordinates (x, a+b, a-b, z)."""
    c = PauliBox.make(1 - hi, 1 - lo)
    average, difference = (1 + c) / 2, (1 - c) / 2
    x, a, b, z = seed
    x, u, v, z = map(PauliBox.make, (x, a + b, a - b, z))
    for row in word:
        if row == "3":
            u, v = c * u, c * v
        else:
            cross = difference if row == "1" else -difference
            x, u, v, z = c * x, average * u + cross * v, cross * u + average * v, c * z
        xx, uu, vv, zz = x.sq(), u.sq(), v.sq(), z.sq()
        norm = 1 + 2 * xx + (uu + vv) / 2 + zz
        x, u, v, z = (2 * x * (1 + z) / norm, 2 * u * (1 + z) / norm,
                      2 * v * (1 - z) / norm, 2 * (z + xx + (uu - vv) / 4) / norm)
    arm = (2 * x + u).sq()
    return F(arm.lo, arm.scale), F(arm.hi, arm.scale)


def check_physical_recurrence(native, seed):
    """Compare selected trajectories with the native Pauli squaring identities."""
    checked = 0
    for eta in (B_REFINED, F(3, 16)):
        for word in ("1", "2", "3", "12", "21", "132", "231", "3112", "3221"):
            state = seed
            for row in word:
                pinched = [value if row == kept else (1 - eta) * value
                           for kept, value in zip("3123", state, strict=True)]
                norm, *image = native["square_coordinates"](1, *pinched)
                state = [value / norm for value in image]
            x, a, b, _ = state
            low, high = physical_score(word, eta, eta, seed)
            assert low <= (2 * x + a + b)**2 <= high
            checked += 1
    return checked


def check_refined_word(word, tag, guide, seed):
    stop = residual_end(B_REFINED, guide)
    cells, upper = 0, F(0)
    pending = [(B_REFINED, stop, 0)]
    while pending:
        lo, hi, depth = pending.pop()
        _, bound = physical_score(word, lo, hi, seed)
        if bound < T:
            upper = max(upper, bound)
            cells += 1
        else:
            assert lo < hi and depth < 18, (word, lo, hi, bound)
            mid = (lo + hi) / 2
            pending.extend(((lo, mid, depth + 1), (mid, hi, depth + 1)))
    return {"word": word, "tag": tag, "closed_strength": [str(B_REFINED), str(stop)],
            "cells": cells, "squared_excess_upper_e30": ((upper - T) * 10**30).__ceil__()}


def check_cover(native, canonical_leaves, cutoff):
    """Compare the suffix partition with independent forward counts."""
    leaves = set(canonical_leaves)
    leaves |= {word.translate(SWAP) for word in leaves}
    assert len(leaves) == 2 * len(canonical_leaves)
    assert all(all(word[i:] not in leaves for i in range(1, len(word) - 2)) for word in leaves)
    assert cutoff == max(map(len, leaves))
    transitions, follow = native["TRANSITIONS"], native["follow"]
    counts = {}
    for label, seeds in (("root_0", [0]), ("all_cut_tags", range(len(transitions)))):
        prefixes = [Counter(seeds)]
        for _ in range(cutoff - 3):
            advanced = Counter()
            for tag, count in prefixes[-1].items():
                for end in transitions[tag]:
                    advanced[end] += count
            prefixes.append(advanced)

        def count_extensions(suffixes):
            total = Counter()
            for word in suffixes:
                accept = TAGS[word[-3:]]
                for start, count in prefixes[cutoff - len(word)].items():
                    end = follow(word, start)
                    if end in accept:
                        total[end] += count
            return total

        total = count_extensions(leaves)
        assert total == count_extensions(TAGS)
        counts[label] = dict(sorted(total.items()))
    return counts


def original_report(complement, suffix, trials, endings, seed):
    new_checks = [{
        "word": word, "compensated_inlet": str(inlet),
        "guide_upper_excess_e50": score_report(guide),
        "matched_error_upper_e50": (error * REPORT).__ceil__(),
        "combined_upper_excess_e50": score_report(guide + error),
    } for word, inlet, guide, error in trials]
    short = {depth: [] for depth in range(3, CUTOFF)}
    for word, tag, upper in endings:
        short[len(word)].append(check_word(word, tag, upper, seed))
    r522 = {
        "eta_upper": str(B),
        "analytic_cutoff": CUTOFF,
        "canonical_archived_complement_leaves": len(complement),
        "canonical_archived_complement_max_excess_e50":
            max(score_report(suffix[word]) for word in complement),
        "new_checks": new_checks,
        "archived_excluded_below_cutoff":
            [depth for depth in range(1, CUTOFF) if depth not in R522_DEPTHS],
        "short_word_checks_by_depth": {depth: short[depth] for depth in R522_DEPTHS},
        "strict_excess_survivors": 0,
    }
    assert sha256(report_bytes(r522)).hexdigest() == R522_SHA256
    return {
        "closed_strength_band": [str(B), str(CEILING)],
        "r522_replay": r522,
        "additional_short_word_checks_by_depth":
            {depth: rows for depth, rows in short.items() if depth not in R522_DEPTHS},
    }


def refined_report(native, seed, archive_digest, cover):
    visited, archive_leaves, fresh_leaves, trials, endings = cover
    audit_grid(PauliBox)
    assert physical_score("", B_REFINED, CEILING, seed) == (T, T)
    crosschecks = check_physical_recurrence(native, seed)
    leaves = archive_leaves + fresh_leaves
    counts = check_cover(native, [word for word, _ in leaves], REFINED_CUTOFF)
    checked = [check_refined_word(word, tag, upper, seed) for word, tag, upper in endings]
    fresh = [{
        "word": word, "trial": str(inlet), "guide_upper_excess_e50": score_report(guide),
        "error_upper_e50": (error * REPORT).__ceil__(),
        "suffix_upper_excess_e50": score_report(guide + error),
    } for word, inlet, guide, error in trials]
    summary = {
        "strength_band": [str(B_REFINED), str(CEILING)],
        "archived_tail_report_sha256": archive_digest,
        "visited_canonical_nodes": visited,
        "archive_leaf_count": len(archive_leaves),
        "fresh_leaf_counts_by_depth": dict(sorted(Counter(len(w) for w, _ in fresh_leaves).items())),
        "archived_weakest_leaf": max(archive_leaves, key=lambda item: item[1])[0],
        "archived_max_upper_excess_e50": max(score_report(u) for _, u in archive_leaves),
        "fresh_weakest_leaf": max(fresh_leaves, key=lambda item: item[1])[0],
        "fresh_max_upper_excess_e50": max(score_report(u) for _, u in fresh_leaves),
        "max_negative_leaf_depth": max(len(word) for word, _ in leaves),
        "unresolved_canonical_suffixes": [],
        "count_checked_depth": REFINED_CUTOFF,
        "coverage_counts_by_tag": counts,
        "rooted_words_checked": len(checked),
        "rooted_words_by_depth": dict(sorted(Counter(len(item["word"]) for item in checked).items())),
        "rational_short_cells": sum(item["cells"] for item in checked),
        "exact_pauli_sample_crosschecks": crosschecks,
        "short_max_upper_excess_e30": max(item["squared_excess_upper_e30"] for item in checked),
        "short_weakest_word": max(checked, key=lambda item: item["squared_excess_upper_e30"])["word"],
    }
    return {"summary": summary, "fresh_nodes": fresh, "short_checks": checked}


def main():
    if not __debug__:
        raise SystemExit("Run the certificate with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--refined", action="store_true", help="start finite exclusion at the refined tail upper")
    args = parser.parse_args()
    audit_grid()
    native = run_path(str(HERE.parent / "ch39-folded-pell-native-language.py"))
    seed = native["SEED_COORDINATES"]
    assert seed == (F(4, 5), F(3, 5), F(3, 5), F(1))
    x, a, b, _ = seed
    assert (2 * x + a + b)**2 == T and native["follow"]("", 0) in native["ACCEPTING"]
    config = json.loads((HERE / "inputs.json").read_bytes())
    stages = []

    def collect(eta, nodes):
        stages.append((eta, nodes))

    with (HERE / "inlets.txt").open() as inlets:
        tail, leaves, complement_upper = replay(config, inlets, native, collect=collect,
                                                include_cover=True)
    archive_digest = sha256(report_bytes(tail)).hexdigest()
    assert archive_digest == config["report_sha256"]
    assert F(tail["open_eta_bracket"][1]) == B
    eta = B
    if args.refined:
        refinement = json.loads((HERE / "refined-inputs.json").read_bytes())
        refined_tail = refine(refinement, tail, leaves, complement_upper,
                              native["follow"], config["mirror"])
        assert sha256(report_bytes(refined_tail)).hexdigest() == REFINED_TAIL_SHA256
        eta = F(refined_tail["open_eta_bracket"][1])
        assert eta == B_REFINED < B
    assert F(16257, 20000) <= 1 - CEILING < 1 - eta <= F(203233, 250000)
    roots = {leaf["word"] for leaf in tail["survivors"]}
    assert len(roots) == 62 and all(len(word) == CUTOFF for word in roots)
    assert all(set(leaf["tag_preimages"]) == {"10"} and
               set(leaf["mirror_tag_preimages"]) == {"4"} for leaf in tail["survivors"])
    follow = native["follow"]
    tree, full, suffix, complement = stage_bounds(stages, eta, roots, follow)
    if not args.refined:
        assert all(suffix[word] < T for word in complement)
    cover = finite_cover(tree, full, suffix, roots, eta, follow, refined=args.refined)
    if args.refined:
        report = refined_report(native, seed, archive_digest, cover)
    else:
        _, _, _, trials, endings = cover
        report = original_report(complement, suffix, trials, endings, seed)
    print(report_bytes(report).decode(), end="")


if __name__ == "__main__":
    main()
