#!/usr/bin/env python3
"""Certify the frozen 80-cell block by finite Euler–Maclaurin enclosures."""
import hashlib
import json
from collections import Counter
from math import comb, factorial
from pathlib import Path

from flint import acb, arb, ctx, fmpq

FORECAST = "ch39-ranked-saddle-8388609-forecast.json"
FORECAST_COMMIT = "c6a154dc0e811cb96ff833e53374ec6ee3d9639b"
FORECAST_SHA256 = "ad9ff650b5402ec2d5ef581cb036dd3b4bc13a0fcf12c2138d7ed18a6a6dbdac"
METHOD_COMMIT = "96b9379aba5bda8223d5ba867742676bfbe84eb7"
METHOD_SHA256 = "9b399338658c1347e560eaa5d153dbc228f433443c85499694596a50bd944e20"
FIRST_GRAM, LAST_GRAM = 8388600, 8388680
WORD_BITS, GUARD_BITS, COARSE_BITS = 40, 64, 7
EM_ORDER, STIRLING_ORDER, MOMENT_DEGREE = 32, 4, 32
BLOCK_NUMERATOR, BLOCK_DENOMINATOR = 9, 8
MAX_DEPTH = 48
# Start at 2^-20. If it works, halve uniformly until the first failure or cap.
# Otherwise double uniformly to the wider cap. Never retune an individual window.
START_BITS, TIGHTEST_BITS, WIDEST_BITS = 20, 28, 17


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def dyadic(numerator, bits):
    return arb(numerator) / (1 << bits)


def enclosure(value, scale):
    value *= scale
    return [
        int(value.lower().floor().unique_fmpz()),
        int(value.upper().ceil().unique_fmpz()),
    ]


def sign(value):
    if value > 0:
        return 1
    if value < 0:
        return -1
    return 0


def bernoulli_numbers(order):
    numbers = [fmpq(1)]
    for n in range(1, order + 1):
        numbers.append(-sum(comb(n + 1, k) * b for k, b in enumerate(numbers)) / (n + 1))
    return numbers


def theta(t, numbers, pi):
    y = t / 2
    z = acb(arb(1) / 4, y)
    value = (z - arb(1) / 2) * z.log() - z
    for k in range(1, STIRLING_ORDER + 1):
        value += arb(numbers[2 * k] / (2 * k * (2 * k - 1))) / z ** (2 * k - 1)
    order = 2 * STIRLING_ORDER
    error = abs(arb(numbers[order])) * y ** (1 - order) / (order - 1)
    return value.imag - y * pi.log() + arb(0, error.upper())


def inside_word(lo, hi, word, bits, word_bits):
    """Test the full closed input interval against the open nearest-rounding cell."""
    half_width = 1 << (bits - word_bits - 1)
    center = 2 * half_width * word
    return center - half_width < lo <= hi < center + half_width


def load_forecast():
    data = Path(__file__).with_name(FORECAST).read_bytes()
    require(hashlib.sha256(data).hexdigest() == FORECAST_SHA256, "forecast SHA-256 mismatch")
    forecast = json.loads(data)
    require(forecast["rank_first_break"] is None, "forecast ranks are discontinuous")
    cells = forecast["cells"]
    require(len(cells) == LAST_GRAM - FIRST_GRAM, "unexpected number of forecast cells")
    guards, roots = [], []
    for j, cell in enumerate(cells, FIRST_GRAM):
        left, right = cell["gram_guards_ticks_2^-64"]
        require(cell["gram_left_index"] == j and cell["gram_right_index"] == j + 1,
                f"unexpected Gram indices at {j}")
        require(left[0] < left[1] < right[0] < right[1], f"unordered Gram guards at {j}")
        require(not guards or guards[-1] == left, f"guard discontinuity at {j}")
        if not guards:
            guards.append(left)
        guards.append(right)
        require(cell["root_count"] == len(cell["roots"]), f"root list mismatch at {j}")
        for ordinal, root in enumerate(cell["roots"], 1):
            lo, hi = root["bracket_ticks_2^-64"]
            center = root["word_2^-40"]
            require(left[1] < lo < hi < right[0], f"forecast root outside cell {j}:{ordinal}")
            require(not roots or roots[-1][3][1] < lo, f"forecast roots overlap at {j}:{ordinal}")
            require(inside_word(lo, hi, center, GUARD_BITS, WORD_BITS),
                    f"forecast root does not round to its center at {j}:{ordinal}")
            roots.append((j, ordinal, center, (lo, hi), root["word_2^-7"]))
    target = {row["n"]: row["predictions"]["ranked"] for row in forecast["rows"]}
    require(list(target) == list(range(8388609, 8388673)), "unexpected target ranks")
    require(len(roots) == 81, "unexpected number of forecast roots")
    return guards, roots, target, forecast["anchor"]["nominal_count"]


class FiniteSum:
    """Enclose the shared direct sum and EM tail in the certified rectangle."""

    def __init__(self, low, high, numbers, pi):
        self.center = (low + high) / 2
        cutoff = (self.center / pi).ceil().unique_fmpz()
        require(cutoff is not None, "cannot select a common EM cutoff")
        self.cutoff = int(cutoff)
        require((self.cutoff - 1) * pi < self.center < self.cutoff * pi,
                "cutoff ceiling is ambiguous")
        n_ball = arb(self.cutoff)
        root_n = n_ball.sqrt()
        self.log_n = n_ball.log()
        self.at_center = acb(0, -self.center * self.log_n).exp() / root_n
        self.corrections = [
            arb(numbers[k] / (factorial(k) * self.cutoff ** (k - 1)))
            for k in range(2, 2 * EM_ORDER + 1, 2)
        ]
        order = 2 * EM_ORDER
        rising_abs = arb(1)
        for j in range(order):
            rising_abs *= abs(acb(2 + j, high))
        self.em_error = (
            4 * rising_abs * root_n
            / (self.cutoff ** order * (2 * pi) ** order * (arb(order) - arb(1) / 2))
        )
        offset = arb(BLOCK_NUMERATOR).log() - arb(BLOCK_DENOMINATOR).log()
        max_shift = abs(acb(arb(3) / 2, (high - low) / 2))
        degree = MOMENT_DEGREE + 1
        self.moment_error = 2 * root_n * (offset * max_shift) ** degree / factorial(degree)
        radius = (self.em_error + self.moment_error).upper()
        self.error = acb(arb(0, radius), arb(0, radius))
        self.blocks = self.build_moments()

    def build_moments(self):
        blocks = []
        factorials = [factorial(j) for j in range(MOMENT_DEGREE + 1)]
        start = 1
        while start < self.cutoff:
            log_start = arb(start).log()
            last = min(BLOCK_NUMERATOR * start // BLOCK_DENOMINATOR, self.cutoff - 1)
            moments = [acb(0) for _ in factorials]
            for n in range(start, last + 1):
                n_ball = arb(n)
                log_n = n_ball.log()
                term = acb(0, -self.center * log_n).exp() / n_ball.sqrt()
                moments[0] += term
                offset = log_start - log_n
                for j in range(1, len(moments)):
                    term *= offset
                    moments[j] += term
            blocks.append((log_start, [v / f for v, f in zip(reversed(moments),
                                                           reversed(factorials))]))
            start = last + 1
        return blocks

    def evaluate(self, w, t):
        shift = acb(w, t - self.center)
        total = acb(0)
        for log_start, coefficients in self.blocks:
            polynomial = coefficients[0]
            for value in coefficients[1:]:
                polynomial = polynomial * shift + value
            total += (-shift * log_start).exp() * polynomial

        s = acb(w + arb(1) / 2, t)
        tail = self.cutoff / (s - 1) + arb(1) / 2
        rising = s
        for k, coefficient in enumerate(self.corrections, 1):
            tail += coefficient * rising
            if k < EM_ORDER:
                rising *= (s + 2 * k - 1) * (s + 2 * k)
        return total + self.at_center * (-shift * self.log_n).exp() * tail + self.error

    def hardy(self, t, numbers, pi):
        value = acb(0, theta(t, numbers, pi)).exp() * self.evaluate(arb(0), t)
        require(value.imag.contains(0), "Hardy enclosure misses the real axis")
        return value.real


def certify_cut(finite, guard, numbers, pi):
    low, high = [dyadic(tick, GUARD_BITS) for tick in guard]
    tube = low.union(high)
    t = (low + high) / 2
    half, two = arb(0), arb(3) / 2
    at_half, at_two = finite.evaluate(half, t), finite.evaluate(two, t)
    require(at_two.real > 0, "cut starts outside the right half-plane")

    def visit(lo, hi, at_lo, at_hi, depth):
        rotation = at_hi.mid().conjugate()
        projection = (finite.evaluate(lo.union(hi), tube) * rotation).real
        if projection > 0:
            left, right = at_lo * rotation, at_hi * rotation
            require(left.real > 0 and right.real > 0, "rotated cut endpoints are ambiguous")
            return left.arg() - right.arg(), 1, depth, (projection / abs(rotation)).lower()

        require(depth < MAX_DEPTH, f"outer guard {guard} unresolved at horizontal {lo}..{hi}")
        mid = (lo + hi) / 2
        at_mid = finite.evaluate(mid, t)
        a, n, d, m = visit(mid, hi, at_mid, at_hi, depth + 1)
        b, p, e, r = visit(lo, mid, at_lo, at_mid, depth + 1)
        return a + b, n + p, max(d, e), min(m, r)

    increment, segments, depth, modulus = visit(half, two, at_half, at_two, 0)
    argument = at_two.arg() + increment
    count_ball = 1 + (theta(t, numbers, pi) + argument) / pi
    integer = count_ball.unique_fmpz()
    require(integer is not None, f"count enclosure at outer guard {guard} is ambiguous")
    return {
        "cut_tick_2^-65": sum(guard),
        "zero_free_guard_ticks_2^-64": guard,
        "count": int(integer),
        "count_e12": enclosure(count_ball, 10**12),
        "argument_e12": enclosure(argument, 10**12),
        "guard_modulus_lower_e12": enclosure(modulus, 10**12)[0],
        "segments": segments,
        "max_depth": depth,
    }


def evaluate_windows(bits, finite, guards, roots, numbers, pi):
    radius = 1 << (WORD_BITS - bits)
    shift = GUARD_BITS - WORD_BITS
    windows, failures = [], []
    for j, ordinal, center, forecast_bracket, _ in roots:
        lo, hi = center - radius, center + radius
        left, right = guards[j - FIRST_GRAM:j - FIRST_GRAM + 2]
        lo_tick, hi_tick = lo << shift, hi << shift
        window = {
            "gram_left_index": j, "ordinal_in_cell": ordinal, "center_word_2^-40": center,
            "bracket_words_2^-40": [lo, hi],
            "cell_clearance_ticks_2^-64": min(lo_tick - left[1], right[0] - hi_tick),
        }
        reason = None
        if window["cell_clearance_ticks_2^-64"] <= 0:
            reason = "crosses_gram_guard"
        elif not lo_tick < forecast_bracket[0] < forecast_bracket[1] < hi_tick:
            reason = "does_not_cover_forecast_bracket"
        elif windows and windows[-1]["bracket_words_2^-40"][1] >= lo:
            reason = "windows_overlap"
        else:
            zl = finite.hardy(dyadic(lo, WORD_BITS), numbers, pi)
            zh = finite.hardy(dyadic(hi, WORD_BITS), numbers, pi)
            signs = [sign(zl), sign(zh)]
            window["signs"] = signs
            window["hardy_e15"] = [enclosure(zl, 10**15), enclosure(zh, 10**15)]
            if 0 in signs:
                reason = "hardy_sign_unresolved"
            elif signs[0] == signs[1]:
                reason = "same_strict_hardy_sign"
        if reason:
            failures.append(window | {"reason": reason})
        windows.append(window)
    return windows, {"radius_bits": bits, "passed": len(roots) - len(failures),
                     "failures": failures}


def common_windows(finite, guards, roots, numbers, pi):
    trials = []

    def trial(bits):
        windows, report = evaluate_windows(bits, finite, guards, roots, numbers, pi)
        trials.append(report)
        return None if report["failures"] else (bits, windows)

    selected = trial(START_BITS)
    if selected is None:
        for bits in range(START_BITS - 1, WIDEST_BITS - 1, -1):
            selected = trial(bits)
            if selected is not None:
                break
    else:
        for bits in range(START_BITS + 1, TIGHTEST_BITS + 1):
            candidate = trial(bits)
            if candidate is None:
                break
            selected = candidate
    return selected, trials


def main():
    ctx.prec, ctx.threads = 128, 1
    pi = arb.pi()
    numbers = bernoulli_numbers(2 * EM_ORDER)
    guards, roots, target, nominal_anchor = load_forecast()
    low = dyadic(guards[0][0], GUARD_BITS)
    high = dyadic(guards[-1][1], GUARD_BITS)
    # theta is strictly convex for t>0 by the real digamma series.
    require(theta(low, numbers, pi) > theta(low - 1, numbers, pi), "Gram branch not increasing")
    for j, guard in enumerate(guards, FIRST_GRAM):
        a, b = [dyadic(tick, GUARD_BITS) for tick in guard]
        require(theta(a, numbers, pi) < j * pi < theta(b, numbers, pi),
                f"Gram guard does not enclose G_{j}")

    finite = FiniteSum(low, high, numbers, pi)
    cuts = [certify_cut(finite, guard, numbers, pi) for guard in (guards[0], guards[-1])]
    count_difference = cuts[1]["count"] - cuts[0]["count"]
    selected, trials = common_windows(finite, guards, roots, numbers, pi)
    report = {
        "forecast": {"commit": FORECAST_COMMIT, "sha256": FORECAST_SHA256},
        "em_method": {"commit": METHOD_COMMIT, "source_sha256": METHOD_SHA256},
        "finite_sum": {"cutoff": finite.cutoff, "direct_terms": finite.cutoff - 1,
                       "blocks": len(finite.blocks), "precision_bits": ctx.prec,
                       "em_order": EM_ORDER, "moment_degree": MOMENT_DEGREE,
                       "em_error_upper_e24": enclosure(finite.em_error, 10**24)[1],
                       "moment_error_upper_e24": enclosure(finite.moment_error, 10**24)[1]},
        "outer_cuts": cuts, "count_difference": count_difference,
        "nominal_anchor": nominal_anchor, "gram_guards_certified": len(guards),
        "trials": trials,
    }
    if selected is None or count_difference != len(roots):
        report["rank_abstention"] = ("no_uniform_sign_brackets" if selected is None
                                     else "count_difference_does_not_saturate")
        print(json.dumps(report, sort_keys=True, separators=(",", ":")))
        return 1

    bits, windows = selected
    verified_words, word_abstentions = [], []
    for index, (root, window) in enumerate(zip(roots, windows), cuts[0]["count"] + 1):
        j, ordinal, center, _, coarse = root
        window["absolute_index"] = index
        if index in target:
            row = target[index]
            expected = (row["gram_left_index"], row["root_ordinal_in_cell"],
                        row["word_2^-40"], row["word_2^-7"])
            lo, hi = window["bracket_words_2^-40"]
            if expected != (j, ordinal, center, coarse):
                word_abstentions.append({"index": index, "reason": "forecast_rank_mismatch"})
            elif not inside_word(lo, hi, coarse, WORD_BITS, COARSE_BITS):
                word_abstentions.append({"index": index, "reason": "bracket_crosses_rounding_cell",
                                         "bracket_words_2^-40": [lo, hi], "word_2^-7": coarse})
            else:
                window["word_2^-7"] = coarse
                verified_words.append(index)
    for index in sorted(target.keys() - {w["absolute_index"] for w in windows}):
        word_abstentions.append({"index": index, "reason": "outside_certified_rank_range"})

    per_cell = Counter(w["gram_left_index"] for w in windows)
    report.update({
        "uniform_radius_bits": bits,
        "absolute_indices": [windows[0]["absolute_index"], windows[-1]["absolute_index"]],
        "gram_cell_counts": [per_cell[j] for j in range(FIRST_GRAM, LAST_GRAM)],
        "target_words_verified": len(verified_words),
        "target_word_abstentions": word_abstentions,
        "windows": windows,
    })
    # A nested window with the same strict sign has no zero, since the sole
    # zero in the selected enclosing window is simple and changes sign.
    for trial in trials:
        if trial["radius_bits"] == bits + 1 and any(
            f["reason"] == "same_strict_hardy_sign" for f in trial["failures"]
        ):
            report["max_displacement_strict_lower_bits"] = trial["radius_bits"]
    print(json.dumps(report, sort_keys=True, separators=(",", ":")))
    return bool(word_abstentions)


if __name__ == "__main__":
    raise SystemExit(main())
