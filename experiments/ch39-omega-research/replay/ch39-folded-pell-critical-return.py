"""Verify the critical period-class exclusion and weaker first-exit premises."""

from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent


def exclude_return(word, intervals, retention):
    pending = [(intervals["START"], 0)]
    counts = Counter()
    margins = {}
    while pending:
        box, depth = pending.pop()
        for _ in range(4):
            counts["block_maps"] += 1
            updated, reason = intervals["return_box"](word, box, retention, margins)
            if reason is not None:
                counts[reason] += 1
                break
            box = updated
        else:
            assert depth < 20, (word, box, retention)
            lo, hi = box[0]
            middle = (lo + hi) // 2
            assert lo < middle < hi
            pending.append((((lo, middle), *box[1:]), depth + 1))
            pending.append((((middle, hi), *box[1:]), depth + 1))
            counts["splits"] += 1
    assert counts["splits"] + 1 == sum(
        count for reason, count in counts.items() if reason not in {"splits", "block_maps"}
    )
    return {"word": word, "counts": dict(counts), "minimum_multiplier_gaps": margins}


def sharper_finite_crossing(period, native):
    reduced = run_path(str(HERE / "ch39-folded-pell-finite-threshold-witness.py"))
    language = run_path(str(HERE / "ch39-folded-pell-native-language.py"))
    word = "122333122211233211111233111111112111233333333213211111111111112333333332132"
    strengths = Fraction("0.187100940568263"), Fraction("0.187100940568264")
    threshold = Fraction(14, 5)
    seed = (Fraction(3, 4), Fraction(1), Fraction(0), Fraction(0))
    addresses = reduced["native_address_lift"](language, word)
    assert len(addresses["address_pairs"]) == len(word) == 75
    assert native["follow"](word) == 10 and native["follow"](word[:-3]) == 14
    assert addresses["doubled_final_frame"] in native["stabilizers"]
    seed_box = tuple((value, value) for value in seed)
    retention = (1 - strengths[1], 1 - strengths[0])
    derivative = period["derivative_rows"](word, seed_box, retention)[-1][-1]
    assert 0 < derivative[0] <= derivative[1]
    scale = 10**22
    labels = list(map(tuple, addresses["address_pairs"]))
    excesses = []
    for eta in strengths:
        point = reduced["point"]
        state = tuple(map(point, seed))
        for row in word:
            state = reduced["advance"](row, state, point(1 - eta), point(eta / (2 - eta)))
        score_squared = reduced["score_squared"](state)
        lo, hi = period["native_score_interval"](labels, 1 - eta, native)
        assert 0 < lo <= hi and score_squared.lo <= lo**2 <= hi**2 <= score_squared.hi
        lower, upper = (lo - threshold) * scale, (hi - threshold) * scale
        excesses.append([lower // 1, -((-upper) // 1)])
    assert excesses[0][0] > 0 > excesses[1][1]
    return {
        "eta": list(map(str, strengths)),
        "native_addresses": addresses,
        "score_excess_scale": scale,
        "score_excess_enclosures": excesses,
        "squared_score_decreases_on_crossing_interval": True,
    }


def main():
    cover = run_path(str(HERE / "ch39-folded-pell-period26-cover.py"))
    intervals = run_path(str(cover["INTERVAL"]))
    reachability = run_path(str(HERE / "ch39-folded-pell-period26-reachability.py"))
    period = run_path(str(HERE / "ch39-folded-pell-period26.py"))
    cases = reachability["reachability_certificates"](intervals, cover)
    first = cases[0]
    assert {case["word"] for case in cases} == cover["HIGH"]
    native = period["native_protocol"]()
    finite = period["stronger_finite_word"](first, native)
    eta_lo = Fraction(finite["eta_closed"][1])
    eta_hi = Fraction(467799, 2500000)
    assert eta_lo == Fraction("0.187100901") < eta_hi
    crossing = sharper_finite_crossing(period, native)
    sharper_eta_lo = Fraction(crossing["eta"][0])
    assert eta_lo < sharper_eta_lo < eta_hi
    closed_retention = (1 - eta_hi, 1 - sharper_eta_lo)
    grid_retention = (
        intervals["enclose"](closed_retention[0])[0],
        intervals["enclose"](closed_retention[1])[1],
    )
    excluded = [
        exclude_return(word, intervals, grid_retention) for word in sorted(cover["HIGH"])
    ]
    boxes = period["witness_bounds"](first, intervals["S"])
    assert Fraction(boxes["score_squared_excess"]) > Fraction(17, 10**6)
    assert Fraction(boxes["outward_face_gap"]) > 0
    assert Fraction(boxes["asymptotic_expansion_gap"]) > 0
    assert all(Fraction(gap) > 0 for gap in boxes["endpoint_drift_gaps"])
    assert boxes["inlet_ratio_enclosure_over_1e9"] == [990939232, 992928453]
    addressed = period["native_cutoffs"](first, intervals["S"], native)[0]
    assert addressed["dfa"] == 10 and addressed["infinite_accepted_gap"] == 26
    result = {
        "strict_critical_strength_bracket": [str(sharper_eta_lo), str(eta_hi)],
        "sharper_finite_crossing": crossing,
        "covered_retention_interval": [str(c) for c in closed_retention],
        "rounding_grid": intervals["S"],
        "critical_canonical_words_excluded": excluded,
        "critical_mirror_words_excluded": [
            row["word"].translate(cover["SWAP"]) for row in excluded
        ],
        "weaker_first_exit_premises": {
            "entry": first["finite_entry"],
            "block": first["word"],
            "retention": boxes["c"],
            "positive_outward_faces_and_opposite_endpoint_drifts": True,
            "uniform_squared_score_excess_gt": "17/1000000",
            "positive_asymptotic_expansion": True,
            "inlet_ratio_over_1e9": boxes["inlet_ratio_enclosure_over_1e9"],
            "native_entry_addresses": addressed["infinite_entry_address_pairs_zero_based"],
            "native_loop_addresses": addressed["infinite_cycle_address_pairs_zero_based"],
        },
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
