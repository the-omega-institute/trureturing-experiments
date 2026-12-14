#!/usr/bin/env python3
"""Replay the signed cover and both rooted censuses with standard-library Python."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from guide_trials import arithmetic, rounds, SCALE, trial
from native_census import (
    DEPTHS, EVEN, MIRROR, ODD, ROWS, TRANSITIONS,
    check_mirror, family, predecessors, preimages, score_rows, tagged,
)
from signed_budget import (
    BROAD, GRID, I, SWAP, T, UNIT, as_bounds, continuation_box, follow,
    matched, native_pauli, optimum_window, pair, ray_integral, scale,
)

HERE = Path(__file__).resolve().parent
REFERENCE = "311322311322311322311322312312312132132"
REFINED_SHA = "8f51c3b5a016d151cd4361b5fe523f8863144c236ca5c73fc0dace4ca82da333"
SIGNED_SHA = "73ad21016be548f8b6e139673e5030d0ab69094ebbc1b4377e42626ada9e97d1"
ROOTED_SHA = "a90d240813321b73d0d8f9670ddca5aa26bb252067c6e74b243cb84c70b6fcec"
INDEPENDENT_SHA = "f01d11f3152e1126583c7443c79e94ba4dac8e7fd930996f3e2d6f3cdb867447"


def verify_digest(payload, expected):
    actual = sha256(payload).hexdigest()
    assert actual == expected, (actual, expected)


def report_bytes(report, *, sort_keys=False):
    return (json.dumps(report, indent=2, sort_keys=sort_keys) + "\n").encode()


def strength(eta):
    return eta / (2 - eta)


def verify_length39(model, refined, pin, inputs):
    """Check every child of the landed 33-pair cover, including both tag maps."""
    for start, row in product(range(16), ROWS):
        successor = follow(row, start)
        assert successor == TRANSITIONS[start][int(row) - 1]
        assert (start in EVEN) != (successor in EVEN)
        assert MIRROR[successor] == tagged(row.translate(SWAP), MIRROR[start])
    parents = sorted(entry["word"] for entry in refined["survivors"])
    assert len(set(parents)) == 33 and all(len(word) == 38 for word in parents)
    inlets = inputs["length39_trial_inlets"]
    ledger, retained = [], {}
    for parent in parents:
        for row in ROWS:
            word = row + parent
            mirror = word.translate(SWAP)
            check_mirror(word)
            guide = trial(model, word, pin, inlets[word])
            assert guide == trial(model, mirror, pin, inlets[word])
            lower, upper = guide.pop("lower"), guide.pop("upper")
            transfer = model["local_error"](word, pin)
            excess = upper + transfer - T
            excluded = excess < 0
            ledger.append({
                "word": word, "cut_tags": sorted(preimages(word, 10)),
                "mirror_cut_tags": sorted(preimages(mirror, 4)), **guide,
                "guide_excess_e80": rounds(lower - T, upper - T),
                "transfer_upper_e80": (transfer * SCALE).__ceil__(),
                "upper_excess_e80": (excess * SCALE).__ceil__(),
                "status": "score_excluded" if excluded else "retained",
            })
            if excluded:
                assert ledger[-1]["upper_excess_e80"] < 0
            else:
                retained[word] = inlets[word]
    assert len(retained) == 15 and {row["word"] for row in ledger} == set(inlets)
    verify_digest(json.dumps(ledger, sort_keys=True).encode(),
                  inputs["length39_ledger_sha256"])

    period, tail = "113223", "12312312132132"
    guide_word = period * 38 + "323" + period * 6 + tail
    reflected = guide_word.translate(SWAP)
    assert follow("1112") == follow(period, 14) == 14 and follow(guide_word, 14) == 10
    assert follow("111") == follow(period.translate(SWAP), 9) == 9
    assert follow(reflected, 9) == 4
    witness = trial(model, guide_word, pin)
    centers = guide_word.count("3")
    error = 5 * Q(5, 8)**(len(guide_word) - centers) * Q(17, 40)**centers
    lower = ((witness["lower"] - error - T) * SCALE).__floor__()
    assert lower == inputs["length39_witness_lower_excess_e80"] > 0
    return retained


def signed_cuts(model, inlets, a, b, original_r524):
    c, e = I.make(1 - a), I.make(strength(a))
    results = []
    for word, inlet in sorted(inlets.items()):
        guide = trial(model, word, a, inlet)
        terminal = optimum_window(model, word, a, guide)
        cut, _, _ = matched(word, terminal, BROAD, c, e)
        budgets = {}
        pending = list(ROWS)
        while pending:
            older = pending.pop()
            endpoint = continuation_box(older, cut, c, e)
            delta = ray_integral(word, terminal, endpoint, c, e, 4)
            upper_delta = Q(delta.hi, GRID)
            assert abs(upper_delta) < Q("1e-20")
            excess = guide["upper"] / (1 - upper_delta) - T
            budgets[older] = {
                "reference_prepend": "",
                "reference_guide_max_excess_upper_e55": scale(guide["upper"] - T),
                "older_cut_state_e60": list(map(pair, endpoint)),
                "log_gain_e60": pair(delta),
                "upper_excess_e55": scale(excess),
            }
            if excess >= 0 and len(older) < 3:
                pending.extend(row + older for row in ROWS)
        results.append({
            "word": word, "tag": 10, "mirror": word.translate(SWAP), "mirror_tag": 4,
            "optimizer_window_e60": pair(terminal), "cut_ratio_e60": pair(cut),
            "pure_guide_trial_excess_lower_e55": ((guide["lower"] - T) * UNIT).__floor__(),
            "pure_guide_max_excess_upper_e55": scale(guide["upper"] - T),
            "older_rows": budgets,
        })
    report = {
        "strength_interval": [str(a), str(b)], "older_length": 3,
        "rebase_each_split": False, "unit": "1e-55 for squared excess; 1e-60 for boxes and log gains",
        "segments": 4, "original_r524_envelopes": original_r524,
        "results": results, "native_residual": {},
    }
    verify_digest(report_bytes(report), SIGNED_SHA)
    return results


def partition(cuts):
    """Recompose the signed upper bounds from rounded inputs as in R526."""
    leaves, exclusions, original_leaves = {}, set(), []
    first_survivors = set()
    for entry in cuts:
        word = entry["word"]
        budgets = {}
        for older, row in entry["older_rows"].items():
            upper = T + Q(entry["pure_guide_max_excess_upper_e55"], UNIT)
            log_gain = Q(row["log_gain_e60"][1], GRID)
            recomposed = scale(upper / (1 - log_gain) - T)
            original = row["upper_excess_e55"]
            assert 0 <= recomposed - original <= 2
            assert (recomposed < 0) == (original < 0)
            budgets[older] = recomposed
        visited = set()
        for older in predecessors(3):
            for n in range(1, 4):
                part = older[-n:]
                visited.add(part)
                if budgets[part] < 0:
                    exclusions.add(part + word)
                    break
                if n == 1:
                    first_survivors.add(part + word)
            else:
                leaves[older + word] = budgets[older]
                original_leaves.append((word, older, entry["older_rows"][older]["upper_excess_e55"]))
        assert visited == budgets.keys()

    suffix = "2" + REFERENCE
    assert first_survivors == {"1" + REFERENCE, suffix}
    assert sum(len(entry["older_rows"]) for entry in cuts) == 63
    assert len(exclusions) == 48 and sum(len(word) == 40 for word in exclusions) == 43
    assert {word[:-39] for word in exclusions if word.endswith("1" + REFERENCE)} == {
        "11", "31", "121", "221", "321",
    }
    assert set(leaves) == {older + suffix for older in predecessors(2)}
    for entry in cuts:
        for older in predecessors(3):
            assert sum((older + entry["word"]).endswith(leaf)
                       for leaf in exclusions | leaves.keys()) == 1
    assert preimages(suffix, 10) == ODD
    assert preimages(suffix.translate(SWAP), 4) == EVEN
    return suffix, leaves, sorted(original_leaves)


def rooted_original(cuts, a, b):
    """Use the original traversal and Pauli enclosure to regenerate the R525 ledger."""
    retention = I.make(1 - b, 1 - a)
    rooted = {}
    for depth in DEPTHS:
        records = []
        for entry in cuts:
            word = entry["word"]
            pending = [""]
            while pending:
                older = pending.pop()
                cut = entry["older_rows"].get(older)
                if cut and cut["upper_excess_e55"] < 0:
                    continue
                if len(older) < depth - 39:
                    pending.extend(row + older for row in ROWS)
                    continue
                for candidate, tag in ((older + word, 10),
                                       (older.translate(SWAP) + entry["mirror"], 4)):
                    if follow(candidate) == tag:
                        ratio, score = native_pauli(candidate, retention)
                        lo, hi = as_bounds(score)
                        assert hi < T
                        records.append({
                            "word": candidate, "tag": tag, "native_ratio_e60": pair(ratio),
                            "native_excess_e55": [((lo - T)*UNIT).__floor__(), scale(hi - T)],
                        })
        assert len(records) == 3**(depth - 40)
        rooted[str(depth)] = records
    return rooted


def verify_scalars(model, inlets, a, b, max_excess):
    assert max_excess == Q("1.03361265e-47")
    separator = a + Q("6e-48")
    multiplier = Q(2, 5) * (strength(separator) - strength(a))
    assert separator < b and (T + max_excess) / (1 + multiplier) < T
    assert Q(20, 3) * max_excess / T < Q("3e-24")**2

    guide = trial(model, REFERENCE, a, inlets[REFERENCE])
    error = model["local_error"](REFERENCE, a)
    loss = (guide["upper"] - guide["lower"] + 2*error) / (guide["lower"] - 2*error)
    assert Q(20, 3) * loss < Q("9.2e-22")**2
    assert Q(10, 3) * Q(guide["slope_abs_upper_e80"], SCALE) < Q("1e-25")
    assert Q("9.2e-22") + Q("1e-25") + Q("3e-24") < Q("1e-21")
    return separator, guide["ratio_e80"], error


def verify_censuses(cuts, suffix, leaves, original_leaves, a, b,
                    separator, ratio, error, sources):
    rooted = rooted_original(cuts, a, b)
    maximum = max(upper for _, _, upper in original_leaves)
    endpoint = {
        "remaining_length42_canonical_predecessors_before_reference": original_leaves,
        "remaining_score_excess_upper_e55": maximum,
        "conditional_eta_separator": str(separator),
        "matched_curvature_center_ratio_e80": ratio,
        "local_error_at_reference": str(error),
        "rooted_score_summary": {
            depth: {"count": len(rows),
                    "max_upper": max(rows, key=lambda row: row["native_excess_e55"][1])}
            for depth, rows in rooted.items()
        },
        "rooted_scores": rooted,
    }
    verify_digest(report_bytes(endpoint), ROOTED_SHA)

    independent = {}
    for depth in DEPTHS:
        rows = list(family((suffix,), depth))
        assert len(rows) == 3**(depth - 40)
        assert {tag for _, tag in rows} == {10 if depth % 2 else 4}
        original = rooted[str(depth)]
        old = {(row["word"], row["tag"]): row["native_excess_e55"] for row in original}
        assert set(old) == set(family(leaves, depth)) == set(rows)
        assert len(old) == len(original)
        summary = score_rows(rows, a, b, old)
        assert summary["upper_witness"] == endpoint["rooted_score_summary"][str(depth)]["max_upper"]["word"]
        independent[str(depth)] = summary

    count = sum(row["count"] for row in independent.values())
    assert count == (3**10 - 3**4) // 2 == 29484
    report = {
        "grid": "2^256", "reporting_unit": "1e-55", "eta_closed": [str(a), str(b)],
        "canonical_suffix_and_tag": [suffix, 10],
        "mirror_suffix_and_tag": [suffix.translate(SWAP), 4],
        "by_depth": independent, "total": count,
        "signed_length42_upper_excess_e55": leaves,
        "conditional_separator": str(separator), "sources": sources,
    }
    payload = report_bytes(report, sort_keys=True)
    verify_digest(payload, INDEPENDENT_SHA)
    return payload.decode()


def main():
    if not __debug__:
        raise RuntimeError("Run the replay with Python assertions enabled.")
    inputs = json.loads((HERE / "inputs.json").read_bytes())
    anchor = (HERE / "refined-3783.json").read_bytes()
    verify_digest(anchor, REFINED_SHA)
    refined = json.loads(anchor)
    a, b = map(Q, refined["open_eta_bracket"])
    pin = Q(inputs["length39_pin"])
    assert Q(46767, 250000) <= a < pin < b <= Q(3743, 20000)

    model = arithmetic()
    inlets = verify_length39(model, refined, pin, inputs)
    cuts = signed_cuts(model, inlets, a, b, inputs["original_r524_envelopes"])
    suffix, leaves, original_leaves = partition(cuts)
    separator, ratio, error = verify_scalars(model, inlets, a, b, Q(max(leaves.values()), UNIT))
    return verify_censuses(cuts, suffix, leaves, original_leaves, a, b,
                           separator, ratio, error, inputs["native_full_sources"])


if __name__ == "__main__":
    print(main(), end="")
