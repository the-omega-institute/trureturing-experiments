#!/usr/bin/env python3
"""Replay the frozen Gram-window ranks using only finite sums and ball bounds."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from math import factorial
import os
from pathlib import Path
from subprocess import check_output

import flint
from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
REPLAY = "experiments/ch39-omega-research/replay"
FREEZE = "5dbf91f0ee138d12579682dc3aa74ed8686e006c"
PRIOR = "c532db6dc8cdab197f529a5371dfa4c83b9c6ef1"
STEM = "ch39-ranked-saddle-16777217-enriched-forecast"
KERNEL = "ch39-finite-dirichlet-8388609-block.py"
PINS = {
    STEM + ".json": (FREEZE, "115f584eff385af681a993bcc49f6f56c5fbf323b12dc251b035f4587c8205ff"),
    STEM + ".py": (FREEZE, "e61825b519d68448412cafabc9fb6750d9c61e44c7290f3593a45f7a6a9299a0"),
    KERNEL: (PRIOR, "d91db87d81a13b80087d428f4a8ea4d30dd36acbe9eab897a21ad6b5bfec5a8c"),
}
PRIORITY = ("center/16804066", "control/16788838", "control/16790725", "center/16802803")
EM_ORDER, MOMENT_DEGREE = 64, 15
GUARD_BITS, ROOT_RADIUS_BITS = 64, 18
COARSE = "word_2^-7"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def load_sources():
    blobs = {}
    for name, (commit, digest) in PINS.items():
        data = check_output(["git", "show", f"{commit}:{REPLAY}/{name}"], cwd=HERE,
                            env={**os.environ, "GIT_NO_LAZY_FETCH": "1"})
        require(sha256(data).hexdigest() == digest, f"SHA-256 mismatch: {name}")
        blobs[name] = data
    numeric = {"__name__": "_finite_dirichlet_8388609"}
    exec(compile(blobs[KERNEL], KERNEL, "exec"), numeric)
    numeric.update(EM_ORDER=EM_ORDER, MOMENT_DEGREE=MOMENT_DEGREE)
    forecast = json.loads(blobs[STEM + ".json"])
    require(forecast["format"] == STEM + "/v1" and forecast["stage"] == "forecast",
            "wrong forecast format")
    return forecast, numeric


def window_evaluator(low, high, numbers, pi, numeric):
    # Same finite EM identity and local moments as the pinned class. Replace
    # its setup to use K near 4/3 of the EM transition t/(2*pi).
    cls = numeric["FiniteSum"]
    finite = cls.__new__(cls)
    finite.center = (low + high) / 2
    ceiling = (2 * high / (3 * pi)).ceil().unique_fmpz()
    require(ceiling is not None, "ambiguous EM cutoff")
    finite.cutoff = int(ceiling)
    root_k = arb(finite.cutoff).sqrt()
    finite.log_n = arb(finite.cutoff).log()
    finite.at_center = acb(0, -finite.center * finite.log_n).exp() / root_k
    finite.corrections = [
        arb(numbers[k] / (factorial(k) * finite.cutoff ** (k - 1)))
        for k in range(2, 2 * EM_ORDER + 1, 2)
    ]
    order = 2 * EM_ORDER
    rising_abs = arb(1)
    for j in range(order):
        rising_abs *= abs(acb(2 + j, high))
    em_error = (4 * rising_abs * root_k /
                (finite.cutoff ** order * (2 * pi) ** order * (arb(order) - arb(1) / 2)))
    offset = arb(9).log() - arb(8).log()
    max_shift = abs(acb(arb(3) / 2, (high - low) / 2))
    degree = MOMENT_DEGREE + 1
    moment_error = 2 * root_k * (offset * max_shift) ** degree / factorial(degree)
    radius = (em_error + moment_error).upper()
    finite.error = acb(arb(0, radius), arb(0, radius))
    finite.blocks = finite.build_moments()
    enclosure = numeric["enclosure"]
    return finite, {
        "cutoff": finite.cutoff, "direct_terms": finite.cutoff - 1, "blocks": len(finite.blocks),
        "em_error_upper_e24": enclosure(em_error, 10**24)[1],
        "moment_error_upper_e24": enclosure(moment_error, 10**24)[1],
    }


def frozen_assignment(window, index, offset):
    for cell in window["cells"]:
        state = cell["rank_state"]
        if state is None:
            break
        before, after = state["before"] + offset, state["after"] + offset
        if before < index <= after:
            ordinal = index - before
            root = cell["roots"][ordinal - 1]
            return {**{k: v for k, v in root.items() if k.startswith("word_")},
                    "gram_left_index": cell["gram_left_index"], "root_ordinal_in_cell": ordinal}
    first_break = window["first_break"]
    reason = "cumulative_rank_unresolved" if first_break else "rank_beyond_upper_padding"
    result = {COARSE: None, COARSE + "_reason": reason,
              "word_2^-40": None, "word_2^-40_reason": reason}
    if first_break:
        result["first_break"] = {**first_break, "after_nominal_rank":
                                first_break["after_nominal_rank"] + offset}
    return result


def frozen_geometry(key, window):
    kind, label = key.split("/")
    lo_offset, hi_offset = {"center": (-10, 8), "control": (-5, 3)}[kind]
    lower, upper = int(label) + lo_offset, int(label) + hi_offset
    require((window["lower_gram_index"], window["upper_gram_index"]) == (lower, upper),
            f"{key}: wrong padding")
    require(window["nominal_count_at_lower_gram"] == lower + 1, f"{key}: wrong nominal anchor")
    require(len(window["cells"]) == upper - lower, f"{key}: incomplete cell range")
    guards, roots = [], []
    count, first_break = lower + 1, None
    for j, cell in enumerate(window["cells"], lower):
        require((cell["gram_left_index"], cell["gram_right_index"]) == (j, j + 1),
                f"{key}: unordered cell {j}")
        left, right = cell["gram_guards_ticks_2^-64"]
        require(left[0] < left[1] < right[0] < right[1], f"{key}: unordered guards")
        require(not guards or guards[-1] == left, f"{key}: discontinuous guards")
        if not guards:
            guards.append(left)
        guards.append(right)
        size = cell["root_count"]
        if size is None and first_break is None:
            first_break = {"gram_left_index": j, "after_nominal_rank": count, "issues": cell["issues"]}
        if first_break is not None:
            require(cell["rank_state"] is None, f"{key}: ranks beyond first break")
            continue
        require(size == len(cell["roots"]) and
                cell["rank_state"] == {"before": count, "after": count + size},
                f"{key}: invalid cumulative ranks at {j}")
        for ordinal, root in enumerate(cell["roots"], 1):
            a, b = root["bracket_ticks_2^-64"]
            require(left[1] < a < b < right[0], f"{key}: root outside cell {j}:{ordinal}")
            require(not roots or roots[-1][3]["bracket_ticks_2^-64"][1] < a,
                    f"{key}: unordered frozen roots")
            roots.append((j, ordinal, (left[1], right[0]), root))
        count += size
    require(first_break == window["first_break"], f"{key}: invalid first break")
    require(window["nominal_count_at_upper_gram"] == (None if first_break else count),
            f"{key}: wrong upper nominal count")
    return guards, roots


def sign_brackets(roots, finite, numbers, pi, numeric):
    brackets = []
    half_cell = 1 << (GUARD_BITS - 8)
    radius = 1 << (GUARD_BITS - ROOT_RADIUS_BITS)
    for j, ordinal, (inner_lo, inner_hi), root in roots:
        a, b = root["bracket_ticks_2^-64"]
        word = root["word_2^-40"]
        middle = (a + b) // 2 if word is None else word << (GUARD_BITS - 40)
        lo, hi = middle - radius, middle + radius
        identity = {"gram_left_index": j, "root_ordinal_in_cell": ordinal}
        if not inner_lo < lo < a < b < hi < inner_hi or (
            brackets and brackets[-1]["actual_bracket_ticks_2^-64"][1] >= lo
        ):
            return brackets, {**identity, "reason": "sign_bracket_geometry"}
        values = [finite.hardy(numeric["dyadic"](tick, GUARD_BITS), numbers, pi)
                  for tick in (lo, hi)]
        signs = [numeric["sign"](value) for value in values]
        bounds = [numeric["enclosure"](value, 10**15) for value in values]
        if signs[0] * signs[1] != -1:
            return brackets, {**identity, "reason": "strict_sign_change_not_proved",
                              "signs": signs, "Z_e15": bounds}
        coarse_word = (lo + half_cell) // (2 * half_cell)
        center = 2 * half_cell * coarse_word
        margin = min(lo - (center - half_cell), center + half_cell - hi)
        brackets.append({
            **identity, "frozen_bracket_ticks_2^-64": [a, b], "frozen_word_2^-40": word,
            "actual_bracket_ticks_2^-64": [lo, hi], "signs": signs, "Z_e15": bounds,
            "actual_word_2^-7": coarse_word if margin > 0 else None,
            "rounding_margin_ticks_2^-64": margin,
        })
    return brackets, None


def certify_window(key, window, numbers, pi, numeric):
    guards, roots = frozen_geometry(key, window)
    theta, dyadic = numeric["theta"], numeric["dyadic"]
    low, high = dyadic(guards[0][0], GUARD_BITS), dyadic(guards[-1][1], GUARD_BITS)
    require(theta(low, numbers, pi) > theta(low - 1, numbers, pi), "Gram branch not increasing")
    first_gram = window["lower_gram_index"]
    for j, (a, b) in enumerate(guards, first_gram):
        require(theta(dyadic(a, GUARD_BITS), numbers, pi) < j * pi <
                theta(dyadic(b, GUARD_BITS), numbers, pi), f"invalid Gram guard {j}")
    finite, resources = window_evaluator(low, high, numbers, pi, numeric)
    lower = numeric["certify_cut"](finite, guards[0], numbers, pi)
    upper = numeric["certify_cut"](finite, guards[-1], numbers, pi)
    brackets, failure = sign_brackets(roots, finite, numbers, pi, numeric)
    difference = upper["count"] - lower["count"]
    saturated = failure is None and difference == len(brackets)
    if saturated:
        for absolute_index, bracket in enumerate(brackets, lower["count"] + 1):
            bracket["absolute_index"] = absolute_index
    nominal = window["nominal_count_at_lower_gram"]
    return {
        "lower_gram_index": first_gram, "upper_gram_index": window["upper_gram_index"],
        "nominal_count": nominal, "offset": lower["count"] - nominal,
        "lower_cut": lower, "upper_cut": upper, "finite_sum": resources,
        "count_difference": difference, "root_brackets": brackets,
        "sign_bracket_failure": failure, "window_saturated": saturated,
        "gram_guards_certified": len(guards), "frozen_prefix_roots": len(roots),
    }


def score_rows(forecast, windows):
    rows = []
    for row in forecast["rows"]:
        key, n = row["window"], row["n"]
        if key not in windows:
            continue
        proof, window = windows[key], forecast["windows"][key]
        original = frozen_assignment(window, n, 0)
        require(original == {k: v for k, v in row["corrected"].items() if k != "turn_ticks_2^-32"},
                f"frozen row does not replay at {n}")
        revised = frozen_assignment(window, n, proof["offset"])
        actual = next((b for b in proof["root_brackets"] if b.get("absolute_index") == n), None)
        actual_word = None if actual is None else actual["actual_word_2^-7"]
        old_match = None if actual_word is None or original[COARSE] is None else original[COARSE] == actual_word
        new_match = None if actual_word is None or revised[COARSE] is None else revised[COARSE] == actual_word
        rows.append({
            "n": n, "window": key, "original_assignment": original, "anchor_only_assignment": revised,
            "nominal_rank_used_after_reanchor": n - proof["offset"],
            "actual_word_2^-7": actual_word, "original_match": old_match, "anchor_only_match": new_match,
            "repaired": None if old_match is None or new_match is None else not old_match and new_match,
        })
    return rows


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--priority", action="store_true", help="verify only the four priority windows")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 128, 1
    forecast, numeric = load_sources()
    require(len(forecast["windows"]) == 16 and len(forecast["rows"]) == 24 and
            len({row["n"] for row in forecast["rows"]}) == 24, "wrong frozen sample size")
    keys = PRIORITY if args.priority else (*PRIORITY, *sorted(forecast["windows"].keys() - set(PRIORITY)))
    pi = arb.pi()
    numbers = numeric["bernoulli_numbers"](2 * EM_ORDER)
    windows = {key: certify_window(key, forecast["windows"][key], numbers, pi, numeric) for key in keys}
    rows = score_rows(forecast, windows)
    report = {
        "sources": {name: {"commit": commit, "sha256": digest} for name, (commit, digest) in PINS.items()},
        "requested_windows": list(keys), "lower_anchors_certified": len(windows), "windows": windows,
        "parameters": {"arb_bits": ctx.prec, "threads": ctx.threads, "em_order": EM_ORDER,
                       "moment_degree": MOMENT_DEGREE, "root_radius_bits": ROOT_RADIUS_BITS,
                       "python_flint": flint.__version__, "flint": flint.__FLINT_VERSION__},
        "rows": rows, "independent_words": sum(r["actual_word_2^-7"] is not None for r in rows),
        "original_matches": sum(r["original_match"] is True for r in rows),
        "anchor_only_matches": sum(r["anchor_only_match"] is True for r in rows),
        "repaired_indices": [r["n"] for r in rows if r["repaired"] is True],
    }
    print(json.dumps(report, sort_keys=True, separators=(",", ":"), allow_nan=False))
    return int(not all(w["window_saturated"] for w in windows.values()) or
               any(row["actual_word_2^-7"] is None for row in rows))


if __name__ == "__main__":
    raise SystemExit(main())
