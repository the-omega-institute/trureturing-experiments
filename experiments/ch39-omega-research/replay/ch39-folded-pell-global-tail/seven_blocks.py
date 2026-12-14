#!/usr/bin/env python3
"""Verify the three-to-six block bound for maximizing Pell depth-tail histories."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import ceil, floor
from runpy import run_path

from interval_guide import configure_grid

configure_grid(10**120)

from replay import (
    ALPHA, CEILING, GRID, HERE, I, ROWS, R_WINDOW, SWAP, T, audit_grid,
    decimal, endpoints, guide_score, local_error, preimages, replay, transport,
)

BLOCK = "113223"
SUFFIX = "12312312132132"
R521_LOWER = "0.187101096662163536144233935499481236628340844468618"
SEPARATOR = "0.1871010966621635361442339354994812366283408444686970436993084599703193"
R521_UPPER = "0.187101096662163536144233935499481236628346385448"
UNIT = 10**65


def trial(word, eta):
    """Use a rational secant search, then certify the resulting trial by interval."""
    previous_inlet, previous_slope = None, None
    inlet = F(1)
    for _ in range(16):
        ratio, score, slope, _ = guide_score(word, I.make(inlet), eta)
        slope_lo, slope_hi = endpoints(slope)
        slope_bound = max(abs(slope_lo), abs(slope_hi))
        if slope_bound <= F(1, 10**40):
            assert R_WINDOW.lo <= ratio.lo <= ratio.hi <= R_WINDOW.hi
            q = F(5, 3) * slope_bound**2
            low, high = endpoints(score)
            assert low > 0 and q < 1
            return low, high / (1 - q), inlet
        middle_slope = (slope_lo + slope_hi) / 2
        if previous_inlet is None:
            next_inlet = F(1001, 1000)
        else:
            assert middle_slope != previous_slope
            next_inlet = inlet - middle_slope * (inlet - previous_inlet) / (
                middle_slope - previous_slope)
        previous_inlet, previous_slope = inlet, middle_slope
        inlet = F(floor(next_inlet * GRID), GRID)
        assert F(1, 2) < inlet < 2
    raise AssertionError(f"rational trial search did not converge for {word}")


def verify_minimum(parent):
    """The length-38 cover already forces three right-aligned copies."""
    survivors = parent["survivors"]
    assert len(survivors) == len({row["word"] for row in survivors}) == 62
    tally = Counter()
    for row in survivors:
        word, mirror_word = row["word"], row["mirror"]
        assert len(word) == len(mirror_word) == 38
        assert set(row["tag_preimages"]) == {"10"}
        assert set(row["mirror_tag_preimages"]) == {"4"}
        assert mirror_word == word.translate(SWAP)
        assert word.endswith(BLOCK * 3 + SUFFIX)
        assert mirror_word.endswith((BLOCK * 3 + SUFFIX).translate(SWAP))
        copies = 3 + int(word.endswith(BLOCK * 4 + SUFFIX))
        tally[copies] += 1
    assert tally == {3: 61, 4: 1}
    return {
        "cover_length": 38,
        "mirror_pairs": len(survivors),
        "forced_suffix_length": len(BLOCK * 3 + SUFFIX),
        "visible_blocks_per_pair": dict(tally),
        "four_visible_blocks_word": BLOCK * 4 + SUFFIX,
    }


def verify_upper(parent, follow, accept):
    """Close the landed cover at the R521 upper endpoint using new trials."""
    eta = F(R521_UPPER)
    pending = [row["word"] for row in parent["survivors"]]
    counts = Counter()
    worst_word, worst_bound = None, F(0)
    while pending:
        word = pending.pop()
        tags = preimages(follow, word, accept)
        if not tags:
            counts["inadmissible"] += 1
            continue
        assert set(tags) == {"10"}
        _, guide_upper, _ = trial(word, eta)
        bound = guide_upper + local_error(word, eta)
        if bound < T:
            counts["excluded"] += 1
            if bound > worst_bound:
                worst_word, worst_bound = word, bound
        else:
            counts["split"] += 1
            assert len(word) < 44, (word, bound - T)
            pending.extend(row + word for row in ROWS)
    assert worst_word is not None and worst_bound < T
    # The landed cover's complement is already strictly subthreshold at
    # its pin and stays so by the same transport (or terminal separation).
    return {
        "counts": dict(counts),
        "weakest_exclusion_word": worst_word,
        "cover_upper_excess_e50": ceil((worst_bound - T) * 10**50),
        "cover_upper_excess_exact": str(worst_bound - T),
    }


def rooted_witness(name, tail, entries, repeats, follow):
    eta = F(SEPARATOR)
    witnesses = []
    for terminal_tag, entry, prefix in entries:
        word_swap = SWAP if terminal_tag == 4 else {}
        period, suffix = BLOCK.translate(word_swap), tail.translate(word_swap)
        assert follow(prefix) == entry == follow(period, entry)
        assert follow(suffix, entry) == terminal_tag
        guide = period * repeats + suffix
        assert follow(prefix + guide) == terminal_tag
        # Uniform matched-ratio error from the all-tag closure theorem.
        error = 5 * F(7, 10)**len(guide)
        low, high, inlet = trial(guide, eta)
        margin = [floor((low - error - T) * UNIT), ceil((high + error - T) * UNIT)]
        expected = [-781, -780] if name == "uninterrupted" else [2092, 2093]
        assert margin == expected
        old_low, old_high, _ = trial(guide, F(R521_LOWER))
        earlier_margin = [floor((old_low - error - T) * UNIT),
                          ceil((old_high + error - T) * UNIT)]
        assert earlier_margin[0] > 0
        witnesses.append({
            "terminal_tag": terminal_tag, "root_prefix": prefix, "entry_tag": entry,
            "period": period, "terminal_suffix": suffix, "guide_repetitions": repeats,
            "guide_length": len(guide), "inlet": str(inlet), "transfer_error": str(error),
            "optimized_excess_e65": margin, "R521_lower_optimized_excess_e65": earlier_margin,
        })
    return witnesses


def verify_seven(follow, accept, transitions, mirror):
    eta, root = F(SEPARATOR), BLOCK * 7 + SUFFIX
    pending, records, leaves = [""], [], []
    while pending:
        prefix = pending.pop()
        word = prefix + root
        tags = preimages(follow, word, accept)
        mirror_word = word.translate(SWAP)
        mirror_tags = preimages(follow, mirror_word, accept)
        assert set(tags) == {"10"} and set(mirror_tags) == {"4"}
        assert len(tags["10"]) == 8
        assert mirror_tags["4"] == sorted(mirror[tag] for tag in tags["10"])
        _, guide_upper, inlet = trial(word, eta)
        error = local_error(word, eta)
        mirror_low, mirror_upper, mirror_inlet = trial(mirror_word, eta)
        assert mirror_low > 0 and mirror_inlet == inlet and mirror_upper == guide_upper
        assert local_error(mirror_word, eta) == error
        bound = guide_upper + error
        node = {
            "prepended_rows": prefix, "word": word, "mirror": mirror_word,
            "tag_preimages": tags, "mirror_tag_preimages": mirror_tags,
            "inlet": str(inlet),
            "guide_upper_excess_e70": ceil((guide_upper - T) * 10**70),
            "transfer_upper_e70": ceil(error * 10**70),
            "profile_upper_excess_e70": ceil((bound - T) * 10**70),
        }
        records.append(node)
        if bound < T:
            node["status"] = "excluded"
            leaves.append((prefix, node, bound))
        else:
            node["status"] = "split"
            assert len(prefix) < 3
            pending.extend(row + prefix for row in reversed(ROWS))

    counts = Counter(node["status"] for node in records)
    assert counts == {"split": 8, "excluded": 17}
    assert Counter(len(prefix) for prefix, _, _ in leaves) == {2: 5, 3: 12}
    for rows in product(ROWS, repeat=3):
        extension = "".join(rows)
        (prefix, leaf, _), = (entry for entry in leaves if extension.endswith(entry[0]))
        residual = extension[:3 - len(prefix)]
        for swap, word_key, tags_key, tag in (
            ({}, "word", "tag_preimages", 10),
            (SWAP, "mirror", "mirror_tag_preimages", 4),
        ):
            old = residual.translate(swap)
            descendent = old + leaf[word_key]
            inverse = preimages(follow, descendent, accept)
            assert inverse == {str(tag): [
                cut for cut in range(16) if follow(old, cut) in leaf[tags_key][str(tag)]
            ]}
            assert len(inverse[str(tag)]) == 8

    # Each letter swaps the two parity classes of the closed component.
    classes = ({4, 14}, {9, 10})
    for tag_class, opposite in (classes, classes[::-1]):
        for index in range(len(ROWS)):
            assert {transitions[tag][index] for tag in tag_class} <= opposite
    for _, leaf, _ in leaves:
        for field in ("tag_preimages", "mirror_tag_preimages"):
            cuts, = leaf[field].values()
            assert any(set(cuts) >= tag_class for tag_class in classes)

    worst_prefix, _, worst_bound = max(leaves, key=lambda entry: entry[2])
    worst_margin = ceil((worst_bound - T) * UNIT)
    assert worst_margin == -540
    at_upper = transport(T + F(worst_margin, UNIT), eta, F(R521_UPPER))
    return {
        "counts": dict(counts), "three_row_extensions_per_tag": 27, "nodes": records,
        "worst_prepended_rows": worst_prefix, "uniform_upper_excess_e65": worst_margin,
        "transported_upper_excess_at_R521_upper_e50": ceil((at_upper - T) * 10**50),
    }


def main():
    if not __debug__:
        raise SystemExit("Run the certificate with Python assertions enabled.")
    audit_grid()
    config = json.loads((HERE / "inputs.json").read_text())
    native = run_path(str(HERE.parent / "ch39-folded-pell-native-language.py"))
    with (HERE / "inlets.txt").open() as inlets:
        parent = replay(config, inlets, native)
    baseline = json.dumps(parent, indent=2) + "\n"
    digest = sha256(baseline.encode()).hexdigest()
    assert digest == config["report_sha256"]

    eta, upper = F(SEPARATOR), F(R521_UPPER)
    pin, prior_upper = map(F, parent["open_eta_bracket"])
    assert 1 - F(203233, 250000) <= ALPHA
    assert CEILING <= 1 - F(16257, 20000)
    assert ALPHA < pin < F(R521_LOWER) < eta < upper < prior_upper < CEILING
    assert I.make("5/6").hi <= R_WINDOW.lo <= R_WINDOW.hi <= I.make("6/5").lo
    follow, accept, transitions = (native[key] for key in ("follow", "ACCEPTING", "TRANSITIONS"))
    pure = rooted_witness("uninterrupted", SUFFIX, ((10, 9, "111"), (4, 14, "1112")),
                          83, follow)
    edited = rooted_witness("edited", "323" + BLOCK * 6 + SUFFIX,
                            ((10, 14, "1112"), (4, 9, "111")), 76, follow)
    report = {
        "threshold_squared": str(T),
        "interval_grid": GRID,
        "landed_cover_report_sha256": digest,
        "R521_open_eta_bracket": [R521_LOWER, R521_UPPER],
        "refined_tail_open_eta_bracket": [SEPARATOR, R521_UPPER],
        "refined_tail_bracket_width": decimal(upper - eta),
        "minimum_three": verify_minimum(parent),
        "rooted_witnesses": {"uninterrupted": pure, "edited": edited},
        "seven_block_exclusion": verify_seven(follow, accept, transitions, config["mirror"]),
        "R521_upper_direct_check": verify_upper(parent, follow, accept),
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
