"""Reproduce the pinned baselines and check the reusable experiment checker."""

import argparse
from fractions import Fraction as Q
from functools import cache
from itertools import product
import json
from pathlib import Path
import subprocess
import sys

from checker import (
    CAP, CHAPTER, DISPATCH, GRID, LATTICE, MODEL, MULTIPLE, MULTIPLE_JSON,
    PACKAGE, PARENTS, PARENTS_JSON, SINGLE, SINGLE_JSON, SUFFIX, SUPPORT, SYMBOLS,
    TARGET, charged_floor, check_case, digest, load_sources, pinned, proxy_bounds,
    r261_capacities, require, row_tree, score_upper, strict_json,
)


def replay_landed(paths, pins):
    commands = (
        (SINGLE_JSON, SINGLE + ".py", CHAPTER, MODEL, DISPATCH, SUPPORT, GRID),
        (MULTIPLE_JSON, MULTIPLE + ".py", SINGLE_JSON, MODEL, DISPATCH),
        (PARENTS_JSON, PARENTS + ".py", MULTIPLE + ".py", SINGLE_JSON, MODEL, DISPATCH),
    )
    for output, *inputs in commands:
        data = subprocess.check_output([sys.executable, "-IB", *(str(paths[name]) for name in inputs)])
        pinned(data, pins["accepted_replay_sha256"][output], output)
        require(data == paths[output].read_bytes(), f"Landed replay differs for {output}")
    return [command[0] for command in commands]


def dispatch_leaves(path):
    leaves, dispatch = {}, {}
    for line in path.read_text().splitlines():
        kind, index, *values = line.split()
        if kind == "leaf":
            leaves[index] = tuple(Q(int(value), 10**24) for value in values)
        elif kind == "dispatch":
            dispatch[index] = values
    return {j + k: leaves[dispatch[j][int(k)]] for j, k in product(SYMBOLS, repeat=2)}


def verify_fold(model, old, dispatch, corrected):
    capacities, forward_words = r261_capacities(model)
    prior = old["profile"]
    require(capacities == tuple(map(Q, prior["forward_maximum_mass_by_count"])), "R262 capacities differ")
    require(forward_words == tuple(prior["full_forward_cylinders"]), "R262 ranking differs")
    proxy = proxy_bounds(model, old["clock_and_fold"]["proxy_horizon"])
    proxy_baseline = {k: Q(v) if isinstance(v, str) else v for k, v in old["proxy"].items()}
    require(all(proxy[key] == expected for key, expected in proxy_baseline.items()), "Score proxy differs")
    require(proxy["paid_records"] == corrected["clock"]["replacement paid records"], "Proxy length differs")
    require(proxy["reverse_credit_multiplier"] == Q(corrected["score"]["gamma"]), "Weighted credit differs")
    require(model.pooled_signal_ratio == Q(corrected["fold"]["pooled_to_forward_signal_weight"]),
            "Pooled signal ratio differs")
    depth = old["clock_and_fold"]["reverse_depth"]
    atom = model.peak**depth
    require(atom == Q(prior["fixed_reverse_mass_per_cylinder"]), "R262 reverse atom differs")
    credit = proxy["reverse_credit_multiplier"]

    def floor(mass, count, multiplier=credit):
        return charged_floor(model, model.f * (mass - multiplier * count * atom))

    for multiplier, expected in ((credit, corrected["minimum_reverse"]["last_excluded_optional_cap_by_count"]),
                                 (Q(1), prior["signed_mass_last_excluded_count_by_m"])):
        cutoffs = [max((k for k, mass in enumerate(capacities) if floor(mass, m, multiplier) > TARGET),
                       default=-1) for m in range(2**depth + 1)]
        require(cutoffs == expected, "Fold cutoff differs")
    ideal = 1 + model.pooled_signal_ratio * model.w
    require(ideal == Q(corrected["score"]["ideal_gamma"]), "Ideal proxy credit differs")
    for method, multiplier in (("count", credit), ("ideal_replacement_count", ideal)):
        first = next(m for m in range(2**depth + 1) if floor(capacities[-1], m, multiplier) > TARGET)
        require(first == corrected["minimum_reverse"][method] == 8, "Full-profile cutoff differs")
    for key, witness in corrected["full_profile"].items():
        m = int(key)
        require(floor(capacities[-1], m) == Q(witness["charged_miss_floor"]), "Charged miss floor differs")
        require(floor(capacities[-1], m, ideal) == Q(witness["ideal_proxy_charged_miss_floor"]),
                "Ideal charged miss floor differs")

    forward = dict.fromkeys(forward_words, Q(1))
    null_mass = row_tree(forward, model.null, model.denominator)
    require(null_mass == Q(prior["full_forward_null_mass"]), "R262 exact forward null mass differs")
    require(row_tree(forward, model.signal, model.denominator, min) == 0,
            "R262 forward signal minimum differs")
    require(row_tree(forward, model.signal, model.denominator) ==
            row_tree(forward, model.outer, model.denominator) == capacities[-1],
            "R262 full forward signal maximum differs")
    cover = {word[:6] + "".join(tail) for word in forward_words
             for tail in product(SYMBOLS, repeat=max(0, 6 - len(word)))}
    require(len(cover) == prior["full_forward_six_record_cover"], "R262 depth-six cover differs")

    def root(endpoint, bank, u, v):
        risks = {word: interval[endpoint] for word, interval in dispatch.items()}
        risks.update({"72": u, "83": v})
        return model.charge + (1 - model.charge) * row_tree(risks, bank, model.denominator)

    for witness in prior["witnesses"]:
        m = witness["reverse_count"]
        eta = m * atom
        reverse = dict.fromkeys(witness["reverse_cylinders"], Q(1))
        require(len(reverse) == m and all(row_tree(reverse, bank, model.denominator, extreme) == eta
                for bank in (model.null, model.signal, model.outer) for extreme in (min, max)),
                f"R262 reverse witness mass differs at m={m}")
        size = [root(i, model.null, null_mass, eta) for i in (0, 1)]
        miss = [root(i, bank, Q(1), 1 - eta) for i, bank in ((2, model.signal), (3, model.outer))]
        signed = min(model.c * (null_mass - eta), model.f * (capacities[-1] - eta))
        require(size == list(map(Q, witness["size_interval"])) and size[-1] < TARGET,
                f"R262 witness size differs at m={m}")
        require(miss == list(map(Q, witness["miss_interval"])) and miss[0] > TARGET,
                f"R262 witness miss differs at m={m}")
        require(signed == Q(witness["prior_exact_weighted_signed_maximum"]) > model.delta,
                f"R262 witness signed maximum differs at m={m}")
        result = check_case({"forward": {"kind": "r261_pooled", "optional_cap": 77},
                             "reverse": list(reverse)}, model)
        require(result["charged_miss_floor_given_size_cap"] == floor(capacities[-1], m),
                f"Charged floor differs at m={m}")
    return {"capacity_entries": len(capacities), "cutoff_entries_per_method": 2**depth + 1,
            "witness_reverse_counts": [6, 7, 12], "full_profile_reverse_counts": [6, 7, 8, 12],
            "first_strict_exclusion": 8, "ideal_first_strict_exclusion": 8}


def verify_lattice(model):
    checked = 0
    for bank, miss in ((model.null, False), (model.outer, True)):
        den = model.denominator

        @cache
        def exact(steps, threshold):
            if steps == 0:
                return Q(threshold > 0 if miss else threshold <= 0)
            return max((row[0] * exact(steps - 1, threshold - 1)
                        + sum(row[2:]) * exact(steps - 1, threshold)
                        + row[1] * exact(steps - 1, threshold + 1)) / den for row in bank)

        for steps in range(5):
            directed = score_upper(bank, den, steps, miss)
            for threshold, upper in enumerate(directed, start=-steps):
                upper = Q(upper, LATTICE)
                require(exact(steps, threshold) <= upper <= exact(steps, threshold) + Q(steps, LATTICE),
                        f"Directed rounding failed at steps={steps}, threshold={threshold}, miss={miss}")
                checked += 1
    return checked


def verify_cases(model, parents):
    cases = strict_json((PACKAGE / "cases.json").read_bytes())
    reports = {name: check_case(case, model) for name, case in cases.items()}
    actual = reports["accepted_mixed_complete_parents"]
    expected = parents["mixed_depth_complete_parents"]
    for field, key in (("forward_signal_mass_upper", "signal_mass"), ("forward_null_mass_upper", "null_mass"),
                       ("charged_miss_floor_given_size_cap", "charged_miss_floor_from_fold")):
        require(actual[field] == Q(expected[key]), f"#3447 complete-parent baseline differs for {field}")
    exact_forward = check_case({"forward": {"kind": "cylinders", "words": expected["prefixes"]},
                                "reverse": []}, model)
    require(exact_forward == actual, "Explicit and complete parent cylinders disagree")
    for k in (5, 6):
        spec = parents["profile_one_complete_and_one_capped_parent"][str(k)]["attaining_example"]
        actual = check_case({"forward": {"kind": "cylinders", "words": spec["prefixes"]},
                             "reverse": []}, model)
        require(actual["charged_miss_floor_given_size_cap"] == Q(spec["charged_miss_floor_from_fold"])
                and actual["strictly_excluded"] == (k == 5), f"#3447 explicit case differs at k={k}")

    below = reports["mixed_depth_reverse"]
    above = reports["mixed_depth_reverse_excluded"]
    require(below["required_reverse_mass"] == model.peak**6 + model.peak**7
            and above["required_reverse_mass"] == model.peak**6 + 3 * model.peak**7
            and below["charged_attempts_through_proxy_at_deepest_cylinder"]
            == above["charged_attempts_through_proxy_at_deepest_cylinder"] == CAP
            and not below["strictly_excluded"] and above["strictly_excluded"],
            "Mixed-depth floor or paid clock differs")
    tight = check_case({"forward": {"kind": "cylinders", "words": ["1"]},
                        "reverse": ["7" * SUFFIX]}, model)
    require(tight["proxy"]["paid_records"] == 0
            and tight["charged_attempts_through_proxy_at_deepest_cylinder"] == CAP,
            "Full-length reverse cylinder did not leave a zero-record proxy")

    baseline = cases["r262_full_profile_m7"]
    invalid = {
        "duplicate_reverse": {**baseline, "reverse": ["77", "77"]},
        "overlapping_reverse": {**baseline, "reverse": ["77", "778"]},
        "nonconstant_mass_digit": {**baseline, "reverse": ["75"]},
        "empty_reverse_word": {**baseline, "reverse": [""]},
        "over_cap_proxy": {**baseline, "proxy_paid_records": 1285},
        "extra_release": {**baseline, "release_mask": ["51", "72", "83", "61"]},
        "adaptive_proxy": {**baseline, "proxy_paid_records": {"77": 1284}},
        "invalid_pooled_cap": {**baseline, "forward": {"kind": "r261_pooled", "optional_cap": 78}},
        "overlapping_forward": {**baseline, "forward": {"kind": "cylinders", "words": ["17", "177"]}},
        "over_cap_parent": {**baseline, "forward": {"kind": "parent_caps",
                           "parents": [{"word": "1", "extra_records": SUFFIX, "cap": 1}]}},
    }
    for label, spec in invalid.items():
        try:
            check_case(spec, model)
        except ValueError:
            continue
        raise ValueError(f"Out-of-scope or invalid case accepted: {label}")
    for raw, label in ((b'{"x":1,"x":2}', "duplicate_json"), (b'{"x":NaN}', "nonfinite_json")):
        try:
            strict_json(raw)
        except ValueError:
            continue
        raise ValueError(f"Invalid JSON accepted: {label}")
    return {"accepted_3447_examples": 3, "mixed_depth_reverse_examples": 2,
            "zero_record_proxy_at_cap": True, "rejected_case_examples": list(invalid),
            "rejected_json_examples": ["duplicate_json", "nonfinite_json"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture-dir", type=Path, required=True, help="outputs from the accepted baseline replay")
    args = parser.parse_args()
    model, pins, paths, old, parents = load_sources(args.capture_dir)
    corrected = strict_json((PACKAGE / "baselines" / "unequal-weights.json").read_bytes())
    report = {"accepted_replayed": replay_landed(paths, pins),
              "accepted_replay_sha256": {key: digest(paths[key].read_bytes())
                                          for key in (SINGLE_JSON, MULTIPLE_JSON, PARENTS_JSON)},
              "weighted_fold_matched": verify_fold(model, old, dispatch_leaves(paths[DISPATCH]), corrected),
              "shallow_exact_directed_cells": verify_lattice(model),
              "checker_cases": verify_cases(model, parents)}
    print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
