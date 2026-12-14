"""Replay the R528/R529 arbitrary-depth signed strength bound."""
from collections import Counter
from fractions import Fraction as Q
import json

from native_census import ACCEPT, MIRROR, ROWS, TRANSITIONS, check_mirror
import signed_budget as budget
from signed_budget import I, SWAP, T, follow, matched_path, native_pauli, pair
import three_pair_gap as earlier

GRID = earlier.GRID
DEPTH = 74
PREPENDS = ("213113132", "123113132", "223113132")
UPPER_STRENGTH = Q("0.187101096662163536144233935499481236628340844468618") + Q("6e-48")


def admitted_profile(period, ending, loop, entries, copies):
    """Check root access, repeatability and accepted ending in each orientation."""
    admissions = []
    for index, tag in enumerate((10, 4)):
        turned = bool(index)
        p = period.translate(SWAP) if turned else period
        w = ending.translate(SWAP) if turned else ending
        start = MIRROR[loop] if turned else loop
        entry = entries[index]
        assert follow(entry) == follow(p, start) == start
        assert follow(w, start) == tag and tag in ACCEPT
        admissions.append({"period": p, "ending": w, "loop_tag": start,
                           "root_entry": entry, "terminal_tag": tag})
    return period * copies + ending, admissions


def split_terminations(suffix, terminal, c):
    """Test each physical root-0 word that ends at the split itself."""
    results = []
    for root, tag in ((0, 10), (2, 4)):
        word = suffix if root == 0 else suffix.translate(SWAP)
        physical_tag = follow(word)
        expected_canonical = follow(suffix, root)
        assert physical_tag == (expected_canonical if root == 0 else MIRROR[expected_canonical])
        if physical_tag not in ACCEPT:
            continue
        assert physical_tag == tag
        ratio, score = native_pauli(word, c)
        outside = ratio.hi < terminal.lo or terminal.hi < ratio.lo
        assert outside or score.hi <= I.make(T).lo, (word, tag, ratio, score)
        results.append({"word": word, "tag": tag, "ratio_e105": pair(ratio),
                        "score_e105": pair(score), "test": "ratio" if outside else "score"})
    return results


def suffix_cover(roots, d_word, d_states, terminal, c, e):
    rows, frontier = [], {}
    counts_by_pair = {}
    tested_by_tag = Counter()

    def visit(suffix, inherited, counts):
        states = matched_path(suffix, terminal, budget.BROAD, c, e, passes=7)[1]
        for cells in (1, 8):
            common, gain = earlier.compare(d_word, d_states, suffix, states, terminal, c, e, cells)
            assert common >= 43
            upper = min(inherited, gain.hi)
            if upper <= 0:
                break
        row = {"suffix": suffix, "shared_suffix_length": common, "cells": cells,
               "direct_log_gain_e105": pair(gain), "upper_over_D_e105": upper}
        rows.append(row)
        if upper <= 0:
            disposition = "exclude"
            mass = 3**(DEPTH-len(suffix))
        elif len(suffix) == DEPTH:
            disposition = "frontier"
            frontier[suffix] = upper
            mass = 1
        else:
            disposition = "split"
            tests = split_terminations(suffix, terminal, c)
            row["rooted_terminations"] = tests
            tested_by_tag.update(test["tag"] for test in tests)
            mass = sum(visit(symbol + suffix, upper, counts) for symbol in ROWS)
        counts[disposition] += 1
        row["disposition"] = disposition
        return mass

    for prepend in PREPENDS:
        suffix = prepend + earlier.V
        counts = Counter()
        mass = visit(suffix, roots[suffix], counts)
        assert mass == 3**(DEPTH-len(suffix))
        counts_by_pair[prepend] = dict(counts)
    leaves = [row["suffix"] for row in rows if row["disposition"] != "split"]
    assert len(leaves) == len(set(leaves))
    assert all(not w.endswith(v) for w in leaves for v in leaves if w != v)
    assert counts_by_pair == {
        "213113132": {"exclude": 3, "split": 1},
        "123113132": {"exclude": 5, "split": 2},
        "223113132": {"exclude": 99, "split": 78, "frontier": 58},
    }
    assert tested_by_tag == {10: 49, 4: 32}
    assert len(frontier) == 58 and all(w.endswith(PREPENDS[-1] + earlier.V) for w in frontier)
    return rows, frontier, counts_by_pair, dict(tested_by_tag)


def main():
    if not __debug__:
        raise SystemExit("Run the verifier with Python assertions enabled.")
    inherited = earlier.main()
    a, b = earlier.BRACKET
    assert a < UPPER_STRENGTH < b
    c = I.make(1-b, 1-a)
    e = (1-c)/(1+c)
    terminal = I(*inherited["necessary_native_ratio_e105"])
    original_box = I(*inherited["localized_ratio_e105"])
    assert original_box.lo < terminal.lo < terminal.hi < original_box.hi
    assert inherited["first_depth_left_by_this_replay"] == 54
    assert {MIRROR[t] for t in ACCEPT} == ACCEPT
    assert (MIRROR[0], MIRROR[10]) == (2, 4)
    assert all(MIRROR[MIRROR[t]] == t for t in range(len(TRANSITIONS)))

    roots = {}
    for record in inherited["tagged_pairs"]:
        word, tag = record["canonical"]
        assert len(word) == 49 and tag == 10
        assert record["mirror"] == [word.translate(SWAP), 4]
        check_mirror(word)
        roots[word] = record["signed_log_gain_upper_e105"]
    assert set(roots) == {p + earlier.V for p in PREPENDS}

    c_word = earlier.profile_word("C", 95)
    c_states = matched_path(c_word, terminal, budget.BROAD, c, e, passes=10)[1]
    d_word, d_admissions = admitted_profile("113223", "113223113132" + earlier.V,
                                            9, ("111", "1112"), 36)
    d_states = matched_path(d_word, terminal, budget.BROAD, c, e, passes=12)[1]
    common_dc, dc = earlier.compare(c_word, c_states, d_word, d_states, terminal, c, e, 8)
    assert common_dc == 53 and Q(dc.lo, GRID) > Q("2.15e-64")
    d_upper = max(roots.values())
    for suffix in roots:
        roots[suffix] = min(d_upper, roots[suffix] - dc.lo)
    rows, frontier, counts, terminations = suffix_cover(roots, d_word, d_states, terminal, c, e)

    e_word, e_admissions = admitted_profile("31", "1313223113223113223113223113132" + earlier.V,
                                            0, ("", "2"), 45)
    # Use the same ten-pass enclosure for D as in the R528 E-over-D replay.
    d_states = matched_path(d_word, terminal, budget.BROAD, c, e, passes=10)[1]
    e_states = matched_path(e_word, terminal, budget.BROAD, c, e, passes=10)[1]
    common_ed, ed = earlier.compare(d_word, d_states, e_word, e_states, terminal, c, e, 8)
    assert common_ed == 69 and Q(ed.lo, GRID) > Q("4.46e-84")
    upper = Q(max(frontier.values()) - ed.lo, GRID)
    assert 0 < upper < Q("7.34e-83")
    radius_squared = Q(20, 3)*upper
    assert radius_squared < Q("2.213e-41")**2
    rate = Q(17, 200)*2/(2-a)**2
    gap = upper/rate
    assert 0 < gap < Q("1.42e-81")

    return {
        "grid_denominator": GRID,
        "closed_eta_bracket": list(map(str, earlier.BRACKET)),
        "application_ratio_e105": pair(terminal),
        "inherited_strength_gap_upper": inherited["strength_gap_upper"],
        "admitted_tails": {"D": d_admissions, "E": e_admissions},
        "D_over_C": {"shared_suffix_length": common_dc, "log_gain_e105": pair(dc)},
        "E_over_D": {"shared_suffix_length": common_ed, "log_gain_e105": pair(ed)},
        "counts_by_pair": counts,
        "split_terminations_by_tag": terminations,
        "cover_rows": rows,
        "frontier": [{"canonical": [w, 10], "mirror": [w.translate(SWAP), 4],
                      "upper_over_D_e105": v, "upper_over_E_e105": v - ed.lo}
                     for w, v in frontier.items()],
        "uniform_log_gain_upper": str(upper),
        "necessary_log_ratio_radius_squared_upper": str(radius_squared),
        "native_log_rate_in_eta_lower": str(rate),
        "strength_gap_upper": str(gap),
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True, allow_nan=False))
