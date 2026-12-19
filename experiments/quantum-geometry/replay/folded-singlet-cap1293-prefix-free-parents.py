"""Check the cap-1293 prefix-free parent examples with exact rational arithmetic."""

from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


def tree_mass(values, bank, maximum):
    """Evaluate an antichain of terminal payoffs on the registered symbol tree."""
    assert all(set(word) <= set("012345678") for word in values)
    assert all(word[:i] not in values for word in values for i in range(len(word)))
    masses = dict(values)
    for depth in range(max(map(len, masses), default=0), 0, -1):
        parents = {}
        for word in tuple(masses):
            if len(word) == depth:
                row = parents.setdefault(word[:-1], [Q(0)] * 9)
                row[int(word[-1])] = masses.pop(word)
        masses.update({prefix: maximum(bank, row) for prefix, row in parents.items()})
    return masses.get("", Q(0))


def expanded_at_six(words):
    return tuple(
        word + "".join(tail)
        for word in words
        for tail in product("012345678", repeat=6 - len(word))
    )


def main():
    if not __debug__ or len(sys.argv) != 5:
        raise SystemExit(
            "Use assertions and pass the R254 checker, landed fold JSON, "
            "registered tolerance Python source, and R137 dispatch TSV."
        )
    r254 = run_path(sys.argv[1])
    baseline, source, capture = r254["load_inputs"](sys.argv[2:])
    folded = json.loads(baseline)
    delta = Q(folded["delta"])
    c, f = map(Q, folded["coefficients"])
    null, signal, enclosing, charge = r254["registered_rows"](source)
    maximum = r254["maximum"]
    bounds = r254["size_bounds"](capture)
    r254_budget = Q(9, 50)**5 * Q(7, 10)
    assert max(row[1] for row in enclosing) == signal[1][1] == Q(1, 25)
    assert max(row[3] for row in enclosing) == signal[1][3] == Q(3, 50)
    assert signal[2][2] == signal[2][5] == Q(4, 25)
    assert all(row[7] == row[8] == Q(9, 50) for row in null + enclosing)
    assert all(max(row[:7]) <= Q(4, 25) for row in enclosing)

    def size_upper(null_mass):
        values = {prefix: upper for prefix, (_, upper) in bounds.items()}
        values[r254["U"]], values[r254["V"]] = null_mass, Q(0)
        parent = [maximum(null, [values[j, k] for k in range(9)]) for j in range(9)]
        return charge + (1 - charge) * maximum(null, parent)

    def budget_floor(loss):
        return Q(1, 100) + (1 - charge) * (delta - loss)

    def analyze(words):
        payoffs = dict.fromkeys(words, Q(1))
        assert len(payoffs) == len(words)
        n, s, outer_s = (tree_mass(payoffs, bank, maximum)
                         for bank in (null, signal, enclosing))
        expanded = expanded_at_six(words)
        assert n == r254["union_mass"](expanded, null)
        assert s == r254["union_mass"](expanded, signal)
        assert outer_s == r254["union_mass"](expanded, enclosing)
        assert s == outer_s
        size = size_upper(n)
        assert size < Q(1, 100)
        loss = min(c * n, f * s)
        return {
            "prefixes": words,
            "depth_six_cardinality": len(expanded),
            "null_mass": n,
            "signal_mass": s,
            "weighted_union_mass_bound": loss,
            "charged_miss_floor_from_fold": budget_floor(loss),
            "charged_size_upper_r137_template": size,
        }

    pair = analyze(("17777", "37777"))
    mixed = analyze(("1773", "37773"))
    q = Q(9, 50)
    other_signal_peak = Q(4, 25)
    assert pair["depth_six_cardinality"] == 18
    assert pair["null_mass"] == Q(8, 25) * q**4
    assert pair["signal_mass"] == Q(1, 10) * q**4
    assert mixed["depth_six_cardinality"] == 90
    assert mixed["signal_mass"] == Q(1, 25) * q**2 * Q(3, 50) + Q(3, 50)**2 * q**3
    assert all(test["signal_mass"] <= r254_budget for test in (pair, mixed))

    one = analyze(("22222",))
    other = analyze(("52222",))
    over_budget = analyze(("22222", "52222"))
    assert all(test["signal_mass"] == other_signal_peak**5 for test in (one, other))
    assert all(test["signal_mass"] <= r254_budget for test in (one, other))
    assert over_budget["signal_mass"] == 2 * other_signal_peak**5
    assert over_budget["null_mass"] == 2 * other_signal_peak**5
    assert over_budget["weighted_union_mass_bound"] > delta

    # Only four two-record tails can use peak-probability symbols at both steps.
    # Each additional tail uses a subpeak symbol at least once.
    reach_complete_parent = Q(1, 25) * q**2 * Q(3, 50)
    reach_capped_parent = Q(3, 50) * q**3
    tails = ("77", "78", "87", "88", "75", "76")
    sharp = {}
    for k in (5, 6):
        local_bound = 4 * q**2 + (k - 4) * q * other_signal_peak
        profile_bound = reach_complete_parent + reach_capped_parent * local_bound
        payoffs = {"1773": Q(1), "3777": local_bound}
        assert tree_mass(payoffs, enclosing, maximum) == profile_bound
        example = analyze(("1773",) + tuple("3777" + tail for tail in tails[:k]))
        assert example["signal_mass"] == profile_bound
        assert example["depth_six_cardinality"] == 81 + k
        sharp[k] = {"uniform_signal_mass": profile_bound, "attaining_example": example}
    assert r254_budget < sharp[5]["uniform_signal_mass"] < delta / f
    assert sharp[6]["attaining_example"]["weighted_union_mass_bound"] > delta

    # An unbalanced profile still has a certified enclosing upper bound.
    unbalanced = {"0": q**5}
    unbalanced_attained = tree_mass(unbalanced, signal, maximum)
    unbalanced_enclosing = tree_mass(unbalanced, enclosing, maximum)
    assert unbalanced_attained == Q(3, 25) * q**5
    assert unbalanced_enclosing == Q(4, 25) * q**5

    print(json.dumps({
        "input_sha256": r254["PINS"],
        "delta": delta,
        "coefficients": [c, f],
        "r254_signal_mass_budget": r254_budget,
        "strict_signal_threshold": delta / f,
        "two_complete_five_record_parents": pair,
        "mixed_depth_complete_parents": mixed,
        "per_parent_budget_failure": {
            "first": one, "second": other, "union": over_budget,
        },
        "profile_one_complete_and_one_capped_parent": sharp,
        "unbalanced_root_caps": {"attained": unbalanced_attained,
                                 "enclosing": unbalanced_enclosing},
    }, default=str, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
