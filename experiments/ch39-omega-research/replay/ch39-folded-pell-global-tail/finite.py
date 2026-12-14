#!/usr/bin/env python3
"""Exact closed-band exclusion for rooted finite Pell words."""
from fractions import Fraction as F
from hashlib import sha256
import json
from runpy import run_path

from interval_guide import GRID, ONE, Box as I, Jet, audit_grid, terminal
from replay import (
    CEILING, HERE, REPORT, ROWS, SWAP, T, checked_guide, endpoints, guide_score,
    local_error, preimages, replay, score_report, transport,
)

B = F("0.187101096662163536144233935499481236628394184")
CUTOFF = 38
TAGS = {"132": {2, 10}, "231": {0, 4}}
R522_DEPTHS = (20, 23, 26, 29)
R522_SHA256 = "457a40ad48c32c118d7cb797b0c14d981ac90470f309b1a8fb7c2a28d59e2a5b"


def report_bytes(report):
    return (json.dumps(report, indent=2) + "\n").encode()


def stage_bounds(stages, final_words, follow):
    """Join every verified checkpoint and verify coverage across stages."""
    full, suffix = {}, {}
    for eta, nodes in stages:
        for node in nodes:
            if node["classification"] == "inadmissible":
                continue
            word = node["word"]
            for bounds, field in ((full, "guide_upper_excess_e50"),
                                  (suffix, "profile_upper_excess_e50")):
                upper = transport(T + F(node[field], REPORT), eta, B)
                bounds[word] = min(bounds.get(word, F(8)), upper)

    tree = {}

    def visit(word):
        children = tuple(row + word for row in ROWS if row + word in suffix)
        if children:
            assert all((row + word in children) ==
                       bool(preimages(follow, row + word, TAGS["132"])) for row in ROWS)
        tree[word] = children
        for child in children:
            visit(child)

    visit("132")
    assert tree.keys() == suffix.keys()
    assert max(map(len, tree)) == CUTOFF
    leaves = {word for word, children in tree.items() if not children}
    assert final_words <= leaves
    complement = leaves - final_words
    assert all(suffix[word] < T for word in complement)
    return tree, full, suffix, complement


def fresh_guide(word, error):
    """Select the R522 rational trial by secant iteration and certify its score."""
    trial = I.make("1.00155")
    _, _, _, previous_derivative = guide_score(word, trial, B)
    previous, trial = trial, trial + I.make("0.00000001")
    goal = max(F(1, 10**48), error / 128)
    for _ in range(10):
        ratio, score, slope, directional = guide_score(word, trial, B)
        derivative = F(directional.lo + directional.hi, 2 * GRID)
        old = F(previous_derivative.lo + previous_derivative.hi, 2 * GRID)
        ratio_lo, ratio_hi = endpoints(ratio)
        if F(3, 4) <= ratio_lo <= ratio_hi <= F(4, 3):
            q = F(5, 3) * max(map(abs, endpoints(slope)))**2
            if q < 1:
                low, high = endpoints(score)
                if high / (1 - q) - low <= goal or old == derivative:
                    inlet = F(trial.lo, GRID)
                    return inlet, checked_guide(word, B, inlet)[1]
        assert old != derivative
        next_trial = F(trial.lo, GRID) - derivative * F(trial.lo - previous.lo, GRID) / (
            derivative - old
        )
        assert F(1, 2) < next_trial < 2
        previous, trial = trial, I.make(next_trial).midpoint()
        previous_derivative = directional
    raise AssertionError(("guide trial did not converge", word))


def residual_words(depth, tree, full, suffix, follow):
    """Test exact word endings at internal nodes, using the true root for each side."""
    def visit(word, inherited):
        upper = min(suffix[word], inherited)
        if upper <= T:
            return
        if len(word) < depth:
            assert tree[word]
            for child in tree[word]:
                yield from visit(child, upper)
            return
        upper = min(upper, full[word])
        if upper > T:
            for oriented in (word, word.translate(SWAP)):
                tag = follow(oriented, 0)
                if tag in TAGS[oriented[-3:]]:
                    yield oriented, tag, upper

    yield from visit("132", F(8))


def check_word(word, tag, upper, seed):
    """Evaluate both outward recurrences on the same closed strength interval."""
    e_end = B / (2 - B) + F(5, 2) * (upper / T - 1)
    end = min(CEILING, 2 * e_end / (1 + e_end))
    assert B < end <= CEILING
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


def main():
    if not __debug__:
        raise SystemExit("Run the certificate with Python assertions enabled.")
    audit_grid()
    native = run_path(str(HERE.parent / "ch39-folded-pell-native-language.py"))
    seed = native["SEED_COORDINATES"]
    assert seed == (F(4, 5), F(3, 5), F(3, 5), F(1))
    x, a, b, _ = seed
    assert (2 * x + a + b)**2 == T and native["follow"]("") in native["ACCEPTING"]
    config = json.loads((HERE / "inputs.json").read_bytes())
    stages = []

    def collect(eta, nodes):
        stages.append((eta, nodes))

    with (HERE / "inlets.txt").open() as inlets:
        tail = replay(config, inlets, native, collect=collect)
    assert sha256(report_bytes(tail)).hexdigest() == config["report_sha256"]
    assert F(tail["open_eta_bracket"][1]) == B
    assert F(16257, 20000) <= 1 - CEILING < 1 - B <= F(203233, 250000)
    roots = {leaf["word"] for leaf in tail["survivors"]}
    assert len(roots) == 62 and all(len(word) == CUTOFF for word in roots)
    assert all(set(leaf["tag_preimages"]) == {"10"} and
               set(leaf["mirror_tag_preimages"]) == {"4"} for leaf in tail["survivors"])
    follow = native["follow"]
    tree, full, suffix, complement = stage_bounds(stages, roots, follow)
    new_checks = []
    for word in sorted(roots):
        error = local_error(word, B, exact_e=True)
        inlet, guide = fresh_guide(word, error)
        suffix[word] = guide + error
        assert suffix[word] < T
        new_checks.append({
            "word": word, "compensated_inlet": str(inlet),
            "guide_upper_excess_e50": score_report(guide),
            "matched_error_upper_e50": (error * REPORT).__ceil__(),
            "combined_upper_excess_e50": score_report(suffix[word]),
        })

    short = {}
    for depth in range(3, CUTOFF):
        rows = [check_word(word, tag, upper, seed)
                for word, tag, upper in residual_words(depth, tree, full, suffix, follow)]
        assert len({row["word"] for row in rows}) == len(rows)
        short[depth] = rows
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
    report = {
        "closed_strength_band": [str(B), str(CEILING)],
        "r522_replay": r522,
        "additional_short_word_checks_by_depth":
            {depth: rows for depth, rows in short.items() if depth not in R522_DEPTHS},
    }
    print(report_bytes(report).decode(), end="")


if __name__ == "__main__":
    main()
