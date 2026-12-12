"""Replay the additional cap-1293 cylinder bounds from the landed #3435 output."""

import ast
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
import sys


PINS = {
    "single-cylinder.json": "431b68934b3dbb6a3a3d7092a8b93eca15118f87871af3d66bcfb1488939a684",
    "folded-singlet-charged-nine-symbol-tolerance.py":
        "796a81334d1985fd105ebc17a0105e5997d2dcf970b5c7cfc57d2022b04f28e7",
    "dispatch-risk.tsv": "a3583257eb6d8cdbaf2956b8bf665d2b2d54facb8fae6a07e168f939029c2494",
}
SYMBOLS = range(9)
U, V = (7, 2), (8, 3)
CAP = Q(1, 100)
CUTOFF = Q(7, 10)


def load_inputs(paths):
    blobs = []
    for (name, digest), path in zip(PINS.items(), paths, strict=True):
        blob = Path(path).read_bytes()
        if sha256(blob).hexdigest() != digest:
            raise SystemExit(f"SHA-256 mismatch for {name}: {path}")
        blobs.append(blob)
    return blobs


def registered_rows(source):
    assignments = {
        node.targets[0].id: node.value
        for node in ast.parse(source).body
        if isinstance(node, ast.Assign)
        and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name)
    }
    denominator = ast.literal_eval(assignments["den"])

    def normalized(rows):
        assert all(len(row) == len(SYMBOLS) and min(row) >= 0 and sum(row) == denominator
                   for row in rows)
        return tuple(tuple(Q(value, denominator) for value in row) for row in rows)

    null = normalized(ast.literal_eval(assignments["nulls"]))
    signal = normalized(ast.literal_eval(assignments["signal_attained"]))
    enclosing = signal + normalized(ast.literal_eval(assignments["signal_outer"].right))
    charge = Q(*(ast.literal_eval(arg) for arg in assignments["a"].args))
    return null, signal, enclosing, charge


def size_bounds(capture):
    leaves, dispatch = {}, {}
    for line in capture.splitlines():
        tag, *fields = line.split()
        if tag in (b"leaf", b"dispatch"):
            index, *values = map(int, fields)
            table = leaves if tag == b"leaf" else dispatch
            assert index not in table
            table[index] = values
    assert set(dispatch) == set(SYMBOLS)
    assert all(len(row) == len(SYMBOLS) for row in dispatch.values())
    return {(j, k): tuple(Q(value, 10**24) for value in leaves[dispatch[j][k]][:2])
            for j in SYMBOLS for k in SYMBOLS}


def maximum(bank, values):
    return max(sum(p * v for p, v in zip(row, values, strict=True)) for row in bank)


def union_mass(words, bank):
    """Maximize cylinder-union mass from the leaves of its occupied prefix tree."""
    values = {tuple(map(int, word)): Q(1) for word in words}
    assert len(values) == len(words) and all(len(word) == 6 for word in values)
    for _ in range(6):
        parents = {}
        for word, value in values.items():
            children = parents.setdefault(word[:-1], [Q(0)] * len(SYMBOLS))
            children[word[-1]] = value
        values = {prefix: maximum(bank, children) for prefix, children in parents.items()}
    return values[()]


def main():
    if not __debug__ or len(sys.argv) != len(PINS) + 1:
        raise SystemExit("With assertions enabled, pass " + " ".join(PINS))
    baseline, source, capture = load_inputs(sys.argv[1:])
    folded = json.loads(baseline)
    delta = Q(folded["delta"])
    c, f = map(Q, folded["coefficients"])
    null, signal, enclosing, charge = registered_rows(source)
    bounds = size_bounds(capture)

    null_peak, signal_peak = Q(8, 25), Q(9, 50)
    assert max(map(max, null)) == null[0][3] == null[0][4] == null_peak
    assert max(map(max, enclosing)) == signal_peak
    assert all(row[7] == row[8] == signal_peak for row in null + enclosing)
    assert all(outer == (row[0] + row[1], Q(0), *row[2:])
               for row, outer in zip(signal, enclosing[len(signal):], strict=True))
    assert all((100 * p).denominator == 1 for row in signal for p in row)
    assert all(max(row[d] for row in bank) > 0 for bank in (null, signal) for d in SYMBOLS)
    assert Q(7, 10) < delta / (f * signal_peak**5) < Q(71, 100)
    max_cardinality = int(CUTOFF / min(signal[1]))
    ceiling = f * signal_peak**5 * CUTOFF
    miss_floor = CAP + (1 - charge) * (delta - ceiling)

    def charged_size(null_mass, endpoint):
        values = {prefix: pair[endpoint] for prefix, pair in bounds.items()}
        values[U], values[V] = null_mass, Q(0)
        parent = [maximum(null, [values[j, k] for k in SYMBOLS]) for j in SYMBOLS]
        return charge + (1 - charge) * maximum(null, parent)

    def example(words):
        counts = Counter(int(word[0]) for word in words)
        profile = tuple(counts[j] for j in SYMBOLS)
        score = maximum(signal, profile)
        assert profile[0] <= profile[1] and max(profile) <= 32
        assert score == maximum(enclosing, profile)
        n = union_mass(words, null)
        s = union_mass(words, signal)
        assert s == union_mass(words, enclosing)
        null_capacity = null_peak**5 * maximum(null, profile)
        signal_capacity = signal_peak**5 * score
        assert n <= null_capacity and s == signal_capacity
        return {
            "words": words, "profile": profile, "signal_score": score,
            "null_mass": n, "signal_mass": s,
            "null_profile_capacity": null_capacity, "signal_profile_capacity": signal_capacity,
            "fold_loss": min(c * n, f * s),
            "charged_size_lower": charged_size(n, 0),
            "charged_size_upper": charged_size(n, 1),
        }

    eight = example(tuple(f"{j}77777" for j in range(7)) + ("377778",))
    seventeen = example(
        tuple("17" + "".join(tail) for tail in product("78", repeat=4)) + ("377777",)
    )
    edge = example(tuple(f"{j}77777" for j in (1, 3, 4, 5, 6, 7)) + ("377778",))
    for event in (eight, seventeen, edge):
        assert sum(count > 0 for count in event["profile"]) > 1
        assert event["charged_size_upper"] < CAP
        assert event["null_mass"] == signal_peak**5 * maximum(null, event["profile"])
    for event in (eight, seventeen):
        assert event["signal_score"] == CUTOFF and event["fold_loss"] == ceiling
    assert len(seventeen["words"]) == max_cardinality == 17
    assert edge["signal_score"] == Q(71, 100) and edge["fold_loss"] > delta

    single_word_sums = tuple(
        sum(prod(max(row[int(d)] for row in bank) for d in word) for word in eight["words"])
        for bank in (null, enclosing)
    )
    assert min(c * single_word_sums[0], f * single_word_sums[1]) > delta

    null_tails = tuple("3" + "".join(tail) for tail in product("34", repeat=5))[:11]
    profile = tuple(11 if j == 3 else 0 for j in SYMBOLS)
    score = maximum(signal, profile)
    mass = union_mass(null_tails, null)
    template_size = charged_size(mass, 0)
    assert score == Q(33, 50) <= CUTOFF
    assert mass == null_peak**5 * maximum(null, profile)
    assert template_size > CAP

    print(json.dumps({
        "input_sha256": PINS,
        "delta": delta,
        "coefficients": [c, f],
        "signal_cutoff": CUTOFF,
        "max_profile_cardinality": max_cardinality,
        "fold_loss_ceiling": ceiling,
        "charged_miss_floor": miss_floor,
        "eight": eight,
        "seventeen": seventeen,
        "score_0_71": edge,
        "eight_single_word_bound_sums_null_signal": single_word_sums,
        "template_size_counterexample": {
            "words": null_tails, "profile": profile, "signal_score": score,
            "null_mass": mass, "charged_size_lower": template_size,
        },
    }, default=str, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
