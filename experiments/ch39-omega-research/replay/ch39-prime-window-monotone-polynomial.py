"""Replay the polynomial certificate using exact rational arithmetic."""

import json
from fractions import Fraction as Q
from math import floor, prod


HEIGHT_ORIGIN = 58850
COUNT_ORIGIN = 76288
GUARD_STEP = Q(1, 2**20)
AFFINE_SOURCE = "0013ac4c673b3fa3d13a39bfc1366393a6e9649d"
ZERO_SOURCE = "6ddb21eb0bb69329fb8546ce7f43e2043c868302"

# Absolute heights and counts from the twelve-guard finite-prime certificate.
GUARDS = (
    ("58850-2^-20", HEIGHT_ORIGIN - GUARD_STEP, 76288),
    ("58850+2^-20", HEIGHT_ORIGIN + GUARD_STEP, 76288),
    ("e1-", Q(7898843997425, 2**27), 76289),
    ("e1+", Q(7898843997937, 2**27), 76289),
    ("e2-", Q(15797746643271, 2**28), 76289),
    ("e2+", Q(15797746643783, 2**28), 76289),
    ("e3-", Q(31595677209597, 2**29), 76290),
    ("e3+", Q(31595677211645, 2**29), 76290),
    ("e4-", Q(63191588501641, 2**30), 76291),
    ("e4+", Q(63191588501769, 2**30), 76291),
    ("58854-2^-20", HEIGHT_ORIGIN + 4 - GUARD_STEP, 76294),
    ("58854+2^-20", HEIGHT_ORIGIN + 4 + GUARD_STEP, 76294),
)

# Open Hardy-Z sign brackets (q, q+1)/10^14 in shifted height.
ZERO_SCALE = 10**14
ZERO_CODES = (
    47969801169116,
    142641030743808,
    168439274922311,
    265445388209545,
    323169469232742,
    368133189937201,
)
CROSSING_SCALE = 10**12
HALF = Q(1, 2)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def polynomial(x):
    return Q(1, 40) * (-14 + x * (20 + x * (40 - 7 * x)))


def derivative(x):
    return Q(1, 40) * (20 + x * (80 - 21 * x))


def reader(x):
    return COUNT_ORIGIN + floor(polynomial(x) + HALF)


def quadratic_exclusion(guards):
    """Bound a quadratic at e4- from its values at the other three nodes."""
    left, middle, target, right = (guards[i][1] for i in (0, 5, 8, 11))
    nodes = (left, middle, right)
    require(left < middle < target < right, "quadratic node order")
    weights = tuple(
        prod((target - other) / (node - other) for other in nodes if other != node)
        for node in nodes
    )
    w_left, w_middle, w_right = weights
    require(w_left < 0 < w_middle and w_right > 0, "interpolation weight signs")
    for degree in range(3):
        require(sum(weight * node**degree for weight, node in zip(weights, nodes))
                == target**degree, f"failed degree-{degree} interpolation")
    cap = -HALF * w_left + Q(3, 2) * w_middle + Q(13, 2) * w_right
    require(-w_left < Q(53, 200) and w_right < Q(11, 125),
            "small rational bounds on interpolation weights")
    require(cap == Q(3, 2) - 2 * w_left + 5 * w_right
            and cap < Q(247, 100) < Q(5, 2), "quadratic exclusion gap")
    return {"nodes_shifted": list(map(str, (left, middle, target, right))),
            "weights": list(map(str, weights)), "strict_upper_at_e4_minus": str(cap),
            "required_lower_at_e4_minus": "5/2"}


def guard_certificate(guards):
    rows = []
    margins = []
    for label, x, count in guards:
        residual = polynomial(x) - (count - COUNT_ORIGIN)
        margin = HALF - abs(residual)
        require(margin > Q(49, 1000) and reader(x) == count, f"guard {label}")
        code = floor(10**6 * margin)
        require(Q(code, 10**6) < margin < Q(code + 1, 10**6), f"margin for {label}")
        rows.append({"guard": label, "x": str(x), "count": count,
                     "residual": str(residual), "strict_margin": str(margin),
                     "open_margin_bracket_units_1e-6": [code, code + 1]})
        margins.append(margin)
    require(all(guards[i][2] == guards[i + 1][2] for i in range(0, len(guards), 2)),
            "counts must agree across each guard pair")
    require([reader(guards[i][1]) - reader(guards[j][1]) for i, j in ((4, 3), (8, 7))]
            == [0, 1], "closed-window counts")
    return rows, min(margins)


def crossing_bracket(j):
    """Isolate the j-th clock jump on a grid with spacing 10^-12."""
    threshold = j - HALF
    lo, hi = 0, 4 * CROSSING_SCALE
    require(polynomial(Q(0)) < threshold < polynomial(Q(4)), f"jump {j} outside")
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if polynomial(Q(mid, CROSSING_SCALE)) < threshold:
            lo = mid
        else:
            hi = mid
    left, right = Q(lo, CROSSING_SCALE), Q(hi, CROSSING_SCALE)
    require(polynomial(left) < threshold < polynomial(right), f"jump {j} bracket")
    require(reader(left) == COUNT_ORIGIN + j - 1 and reader(right) == COUNT_ORIGIN + j,
            f"jump {j} counts")
    return left, right


def misread_intervals(zeros, crossings):
    # At either type of jump the current count includes the new zero index.
    events = [(f"g{j}", bounds, 1, 0) for j, bounds in enumerate(zeros, 1)]
    events += [(f"r{j}", bounds, 0, 1) for j, bounds in enumerate(crossings, 1)]
    events.sort(key=lambda event: event[1][0])
    events = [("0", (Q(0), Q(0)), 0, 0), *events, ("4", (Q(4), Q(4)), 0, 0)]
    actual = estimated = COUNT_ORIGIN
    mistakes = []
    at_zeros = []
    for current, following in zip(events, events[1:]):
        label, bounds, actual_jump, estimated_jump = current
        next_label, next_bounds, _, _ = following
        require(bounds[1] < next_bounds[0], f"overlapping jumps {label} and {next_label}")
        actual += actual_jump
        estimated += estimated_jump
        if actual_jump:
            at_zeros.append({"zero": label, "actual": actual, "read": estimated})
        if actual != estimated:
            mistakes.append({"interval": f"[{label},{next_label})",
                             "actual": actual, "read": estimated,
                             "signed_error": estimated - actual})
    require(actual == estimated == COUNT_ORIGIN + 6 == reader(Q(4)), "final count")
    return mistakes, at_zeros


def main():
    guards = [(label, t - HEIGHT_ORIGIN, count) for label, t, count in GUARDS]
    require(len(guards) == 12 and [x for _, x, _ in guards] ==
            sorted({x for _, x, _ in guards}), "guard order")
    # The derivative is concave. Its endpoint minimum bounds it on the
    # extended segment, which contains the original closed segment.
    left, right = guards[0][1], guards[-1][1]
    require(left == -GUARD_STEP and right == 4 + GUARD_STEP, "segment endpoints")
    slope_floor = min(derivative(left), derivative(right))
    require(slope_floor > Q(9, 100), "derivative lower bound")
    obstruction = quadratic_exclusion(guards)
    guard_rows, min_margin = guard_certificate(guards)
    zeros = [(Q(code, ZERO_SCALE), Q(code + 1, ZERO_SCALE)) for code in ZERO_CODES]
    crossings = [crossing_bracket(j) for j in range(1, 7)]
    require(reader(Q(0)) == COUNT_ORIGIN, "initial clock count")
    mistakes, at_zeros = misread_intervals(zeros, crossings)

    left_example, right_example = Q(254, 100), Q(265, 100)
    require(crossings[4][1] < left_example < right_example < zeros[3][0],
            "positive-length two-count error interval")
    require(reader(left_example) == reader(right_example) == 76293,
            "wrong count on the two-count interval")
    require(zeros[2][1] < left_example and right_example < zeros[3][0],
            "true count on the two-count interval")
    print(json.dumps({
        "source_commits": [AFFINE_SOURCE, ZERO_SOURCE],
        "height_origin": HEIGHT_ORIGIN, "count_origin": COUNT_ORIGIN,
        "minimum_degree": 3, "ascending_coefficients": ["-7/20", "1/2", "1", "-7/40"],
        "derivative_lower_bound_extended": str(slope_floor),
        "quadratic_exclusion": obstruction,
        "guard_rows": guard_rows, "min_guard_margin": str(min_margin),
        "closed_window_counts": [0, 1],
        "zero_and_crossing_open_brackets": [
            {"number": COUNT_ORIGIN + j, "g_shifted": list(map(str, g)),
             "r_shifted": list(map(str, r))}
            for j, (g, r) in enumerate(zip(zeros, crossings), 1)
        ],
        "at_real_zeros": at_zeros,
        "all_misread_intervals": mistakes,
        "two_count_error_example": {"closed_shifted_interval": [str(left_example),
                                                                str(right_example)],
                                    "length": str(right_example - left_example),
                                    "actual": 76291, "read": 76293},
    }, indent=2))


if __name__ == "__main__":
    main()
