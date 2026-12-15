"""Bound every equal-terminal-ratio comparison through the fixed 768 rows."""
import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
INPUTS = ROOT / "inputs"
ARCHIVE = json.loads((INPUTS / "through768-guards.json").read_text())
SCOPE = json.loads((INPUTS / "r643-scope.json").read_text())
GRID_CODE = run_path(str(INPUTS / "r643-fixed-grid.py"))
D = GRID_CODE["GRID"]
I = GRID_CODE["Interval"]
ceil_div = GRID_CODE["ceil_div"]
ONE = GRID_CODE["ONE"]
TWO = GRID_CODE["TWO"]
PHYSICAL = GRID_CODE["PHYSICAL"]
advance = GRID_CODE["advance"]
ZERO = I(0, 0)
TEN = I(10 * D, 10 * D)
Q_MATCH = Q(3, 10)
TARGET = Q(196, 25)


def enclosure(edges):
    return I.enclose(*map(Q, edges))


def magnitude(span):
    return max(abs(span.lo), abs(span.hi))


def add(entries):
    return sum(entries, ZERO)


def gain_box(row, shape, c, e):
    if row == "3":
        return c
    signed_h = shape[2] if row == "1" else -shape[2]
    return (ONE + e * signed_h) / (ONE - e)


def path_boxes(word, terminal, c, e, passes):
    # Reverse the ratio using gain ranges and intersect with forward images.
    gains = [gain_box(row, PHYSICAL, c, e) for row in word]
    ratios = [terminal]
    for gain in reversed(gains):
        ratios.append(ratios[-1] / gain)
    boxes = [(ratio, *PHYSICAL) for ratio in reversed(ratios)]
    for _ in range(passes):
        for cut, row in reversed(list(enumerate(word))):
            ratio, *shape = boxes[cut]
            required = boxes[cut + 1][0] / gain_box(row, shape, c, e)
            boxes[cut] = (ratio.meet(required), *shape)
        for cut, row in enumerate(word):
            image = advance(boxes[cut], row, c, e)
            boxes[cut + 1] = tuple(old.meet(new) for old, new in zip(boxes[cut + 1], image, strict=True))
    return boxes


def partials(chart, row, c, e):
    # Analytic derivatives in (x,p,t,h), x = log R and p = s squared.
    ratio, p, t, h = chart
    low, high = ratio.lo**2, ratio.hi**2
    weight = I(low * D // (D**2 + low), ceil_div(high * D, D**2 + high))
    weight_x = TWO * weight * (ONE - weight)
    if row == "3":
        a, d, j, g = ONE, c, t, h
        da_t, dd_t, dd_h, dj_t, dg_h, increment_h = ZERO, ZERO, ZERO, ONE, ONE, ZERO
        sign = ONE
    else:
        sign = ONE if row == "1" else -ONE
        side = sign * h
        den_t, den_h = ONE + e * t, ONE + e * side
        a, d = (ONE - e) / den_t, den_h / den_t
        j, g = (e + t) / den_t, (e + side) / den_h
        da_t, dd_t, dd_h = -a * e / den_t, -d * e / den_t, sign * e / den_t
        dj_t = (ONE - e.square()) / den_t.square()
        dg_h = sign * (ONE - e.square()) / den_h.square()
        increment_h = sign * e / den_h
    d2, a2 = d.square(), a.square()
    rem = ONE - p
    y = rem * weight * d2
    z = rem * GRID_CODE["blend"](a2, d2, weight)
    dz = (
        rem * weight_x * (d2 - a2),
        -GRID_CODE["blend"](a2, d2, weight),
        TWO * rem * ((ONE - weight) * a * da_t + weight * d * dd_t),
        TWO * rem * weight * d * dd_h,
    )
    dy = (rem * weight_x * d2, -weight * d2,
          TWO * rem * weight * d * dd_t, TWO * rem * weight * d * dd_h)
    den = ONE + z
    next_t = (j.square() + g.square() * y) / den
    residual_factor = -I(4 * D, 4 * D) * (ONE - z) / (den.square() * den)
    trace_forcing = (ZERO, ZERO, TWO * j * dj_t, TWO * g * dg_h * y)
    dp = [residual_factor * entry for entry in dz]
    dt = [(extra + g.square() * py - next_t * pz) / den
          for extra, py, pz in zip(trace_forcing, dy, dz, strict=True)]
    dh = (ZERO, ZERO, sign * dj_t * g, sign * j * dg_h)
    return [dp, dt, dh], [ZERO, ZERO, increment_h]


def covector(boxes, word, c, e):
    _, p, t, _ = boxes[-1]
    gradient = [-ONE / (ONE - p), -TWO / (ONE + t), ZERO]
    pullback = [ZERO] * 3
    exponent = 0
    smallest_divisor = D
    trace = []
    for cut, row in reversed(list(enumerate(word))):
        dp, increment = partials(boxes[cut], row, c, e)
        by_ratio = [entry[0] for entry in dp]
        by_shape = [entry[1:] for entry in dp]
        divisor = ONE - add(k * b for k, b in zip(pullback, by_ratio, strict=True))
        assert divisor.lo > 0
        smallest_divisor = min(smallest_divisor, divisor.lo)
        pullback = [
            (add(k * j for k, j in zip(pullback, column, strict=True)) - dx) / divisor
            for column, dx in zip(zip(*by_shape, strict=True), increment, strict=True)
        ]
        transferred = [
            [base + b * k for base, k in zip(line, pullback, strict=True)]
            for line, b in zip(by_shape, by_ratio, strict=True)
        ]
        gradient = [
            add(g * j for g, j in zip(gradient, column, strict=True))
            for column in zip(*transferred, strict=True)
        ]
        scale_count = 0
        while 0 < max(map(magnitude, gradient)) < D // 10:
            gradient = [entry * TEN for entry in gradient]
            exponent += 1
            scale_count += 1
        assert max(map(magnitude, gradient)) >= D // 10
        trace.append({
            "cut": cut, "row": row, "divisor": divisor, "scale_steps": scale_count,
            "running_exponent": exponent, "matched_log_score_covector": gradient,
        })
    return gradient, exponent, smallest_divisor, trace


def follow(word, tag, transitions):
    for row in word:
        tag = transitions[tag][int(row) - 1]
    return tag


def main():
    assert SCOPE["scope"]["seed"] == [2, 1, 1, -2]
    assert SCOPE["scope"]["root_chart"] == ["3/4", "0", "0", "0"]
    assert SCOPE["scope"]["reader"] == "ZZ+ZX+XZ-XX"
    assert SCOPE["scope"]["retention"] == "one common c=1-eta for every row"
    assert SCOPE["scope"]["equality_retained"]
    assert Q(SCOPE["weak_hit_squared_threshold"]) == TARGET
    assert ARCHIVE["eta_closed"] == SCOPE["eta_closed"]
    assert ARCHIVE["terminal_ratio_closed"] == SCOPE["terminal_ratio_closed"]
    a, b = map(Q, SCOPE["eta_closed"])
    c = enclosure((1 - b, 1 - a))
    e = enclosure((a / (2 - a), b / (2 - b)))
    terminal = enclosure(ARCHIVE["terminal_ratio_closed"])
    word = ARCHIVE["suffix"]
    cut_depth = SCOPE["first_open_nonempty_depth"]
    assert cut_depth == SCOPE["last_contiguous_excluded_nonempty_depth"] + 1 == 804
    assert len(word) == 768 and set(word) == set("123")
    transitions = run_path(str(INPUTS / "native-language.py"))["TRANSITIONS"]
    exchange = str.maketrans("12", "21")
    u, b_word = "132231", "13223231"
    short = b_word + u * 3
    period = b_word + u * 4 + ("13" + u * 4) * 3 + short * 2
    assert len(period) == 162 and word.startswith(period[90:] + period + period + short)
    ending = word[len(period[90:]) + len(period):]
    assert len(ending) == 534
    assert follow("31", 0, transitions) == 0
    for connector, block, final, tag in (
        ("11", period, ending, 4),
        ("112", period.translate(exchange), ending.translate(exchange), 10),
    ):
        assert follow(connector, 0, transitions) == follow(block, tag, transitions) == follow(final, tag, transitions) == tag
    conjugacy = {0: 2}
    pending = [0]
    for tag in pending:
        for row in (1, 2, 3):
            successor = transitions[tag][row - 1]
            mirror = transitions[conjugacy[tag]][int(str(row).translate(exchange)) - 1]
            if successor not in conjugacy:
                conjugacy[successor] = mirror
                pending.append(successor)
            assert conjugacy[successor] == mirror
    assert len(conjugacy) == 16 and all(conjugacy[conjugacy[tag]] == tag for tag in conjugacy)
    assert conjugacy[4] == 10
    boxes = path_boxes(word, terminal, c, e, ARCHIVE["passes"])
    gradient, exponent, smallest_divisor, trace = covector(boxes, word, c, e)
    inlet_norm = Q(sum(map(magnitude, gradient)), D * 10**exponent)
    log_bound_768 = inlet_norm / 16
    log_bound_804 = log_bound_768 * Q_MATCH**(cut_depth - len(word))
    # The fixed suffix starts at phase 90, so its preceding period also
    # starts at phase 90 in the admitted left-infinite itinerary.
    context = period[90:] + period[:90]
    assert (period * 3 + ending).endswith(context + word)
    profile_inlet = path_boxes(context + word, terminal, c, e, ARCHIVE["passes"])[len(context)]
    assert gradient[0].hi < 0
    low_inlet = (ZERO, ZERO, ZERO)
    high_inlet = (I(D // 16, D // 16), ZERO, ZERO)
    low_comparison = add(g * (v - p) for g, v, p in zip(gradient, low_inlet, profile_inlet[1:], strict=True))
    high_comparison = add(g * (v - p) for g, v, p in zip(gradient, high_inlet, profile_inlet[1:], strict=True))
    assert low_comparison.lo > 0 > high_comparison.hi
    # R524 bounds the square of the moving terminal-phase correction by C_n.
    # Its adjacent ratio is below one for n >= 20. At n >= 804 its
    # square root is less than 1e-6, giving f_e + correction < -0.399999.
    native_motion = Q(21, 10) * cut_depth * Q(1001, 1000)**(cut_depth - 1)
    native_motion_sq = Q(3, 2) * 5 * Q(5, 8)**cut_depth * native_motion**2 / TARGET
    assert Q(5, 8) * Q(1001, 1000)**2 * Q(21, 20)**2 < 1
    assert native_motion_sq < Q(1, 10**12)
    derivative_e = Q(2, 5) - Q(1, 10**6)
    derivative_eta = derivative_e * 2 / (2 - a)**2
    gap = log_bound_804 / derivative_eta
    score_bound = log_bound_804 * 8
    phase_squared = Q(20, 3) * log_bound_804
    output = {
        "fixed_suffix": {"word": word, "sha256_ascii": hashlib.sha256(word.encode()).hexdigest(),
                         "counts": dict(Counter(word)), "mirror": word.translate(exchange),
                         "admitted_comparator_period": period, "admitted_comparator_ending": ending,
                         "comparator_preceding_rows": context},
        "eta_closed": list(map(str, (a, b))),
        "terminal_ratio_closed": ARCHIVE["terminal_ratio_closed"],
        "decimal_grid": D,
        "passes": ARCHIVE["passes"],
        "box_at_suffix_inlet": boxes[0],
        "smallest_matched_divisor_lower_numerator": smallest_divisor,
        "covector_decimal_rescalings": exponent,
        "covector_denom": 10**exponent * D,
        "covector_inlet_integer_intervals": gradient,
        "dfa_row_exchange": conjugacy,
        "comparator_suffix_inlet_box": profile_inlet,
        "pure_inlet_minus_comparator_log_score": [str(Q(endpoint, D * 10**exponent))
                                                  for endpoint in low_comparison],
        "high_p_inlet_minus_comparator_log_score": [str(Q(endpoint, D * 10**exponent))
                                                    for endpoint in high_comparison],
        "log_bound_768": str(log_bound_768),
        "log_bound_804": str(log_bound_804),
        "score_excess_upper_at_tau": str(score_bound),
        "phase_squared_radius_at_tau": str(phase_squared),
        "derivative_magnitude_lower_e": str(derivative_e),
        "derivative_magnitude_lower_eta": str(derivative_eta),
        "global_gap_upper": str(gap),
        "first_open_nonempty_depth": cut_depth,
        "all_path_boxes": boxes,
        "reverse_covector_trace": trace,
    }
    print(json.dumps(output, sort_keys=True))


if __name__ == "__main__":
    main()
