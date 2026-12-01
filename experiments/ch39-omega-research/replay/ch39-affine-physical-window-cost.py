"""Certify the six-height minimax costs for the two published closed windows."""

import json
from fractions import Fraction as Q

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx


LEFT, RIGHT = Q(58850), Q(58854)
FIRST_INDEX = 76289
GUARD = Q(1, 2**20)
ROUNDING_BITS = 16

# Strict physical boundary brackets from dd65d398, reused in 81a588da.
ENDPOINTS = (
    (Q(7898843997425, 2**27), Q(7898843997937, 2**27)),
    (Q(15797746643271, 2**28), Q(15797746643783, 2**28)),
    (Q(31595677209597, 2**29), Q(31595677211645, 2**29)),
    (Q(63191588501641, 2**30), Q(63191588501769, 2**30)),
)

# Candidate intervals. The Hardy signs and total count certify their labels.
ZERO_NUMERATORS = (
    64706786728159275,
    64707827649336607,
    64708111304031112,
    64709177897526359,
    64709812580509235,
    64710306961846662,
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def to_arb(value):
    return arb(value.numerator) / value.denominator


def hardy_z(height, log_pi):
    t = to_arb(height)
    theta = acb(arb(1) / 4, t / 2).lgamma().imag - (t / 2) * log_pi
    return (acb(0, theta).exp() * acb(arb(1) / 2, t).zeta()).real


def certify_heights():
    guards_and_endpoints = (
        (LEFT - GUARD, LEFT + GUARD), *ENDPOINTS, (RIGHT - GUARD, RIGHT + GUARD)
    )
    # Independent Arb count checks against the published finite prime-phase counts.
    expected_counts = (76288, 76289, 76289, 76290, 76291, 76294)
    counts = []
    for bracket, expected in zip(guards_and_endpoints, expected_counts, strict=True):
        pair = [to_arb(height).zeta_nzeros() for height in bracket]
        require(pair == [expected, expected], f"counts at {bracket}: {pair}, expected {expected}")
        counts.append([int(value.unique_fmpz()) for value in pair])

    zeros = [(Q(k, 2**40), Q(k + 1, 2**40)) for k in ZERO_NUMERATORS]
    e1, e2, e3, e4 = ENDPOINTS
    g1, g2, g3, g4, g5, g6 = zeros
    ordered = (g1, e1, e2, g2, e3, g3, e4, g4, g5, g6)
    require(LEFT < ordered[0][0] and ordered[-1][1] < RIGHT, "outside [58850,58854]")
    for first, second in zip(ordered, ordered[1:]):
        require(first[1] < second[0], f"overlapping brackets {first} and {second}")
    require(counts[-1][0] - counts[0][1] == len(zeros), "wrong total count")

    log_pi = arb.pi().log()
    rows = []
    for index, bracket in enumerate(zeros, start=FIRST_INDEX):
        z_lo, z_hi = (hardy_z(height, log_pi) for height in bracket)
        require(
            (z_lo < 0 and z_hi > 0) or (z_lo > 0 and z_hi < 0),
            f"Hardy Z signs unresolved for {index}: {z_lo}, {z_hi}",
        )
        rows.append({
            "index": index,
            "height_bracket": list(map(str, bracket)),
            "hardy_Z_at_bracket_ends": [z_lo.str(16), z_hi.str(16)],
        })
    return zeros, rows, counts


def linear(*terms):
    """Enclose a linear combination of rational intervals."""
    scaled = [sorted((coefficient * lo, coefficient * hi)) for coefficient, (lo, hi) in terms]
    return sum(lo for lo, _ in scaled), sum(hi for _, hi in scaled)


def points(x, y):
    return [linear((j - 2, x), (3 - j, y)) for j in range(8)]


def error_bounds(prediction, target):
    lo, hi = linear((1, prediction), (-1, target))
    return max(0, lo, -hi), max(abs(lo), abs(hi))


def certify_other_errors(predictions, zeros, active, bound):
    for j, (prediction, target) in enumerate(zip(predictions[1:7], zeros, strict=True), start=1):
        if j != active:
            require(error_bounds(prediction, target)[1] < bound, f"inactive error {j} too large")


def certify_anchors(predictions):
    p0, p1, p6, p7 = (predictions[j] for j in (0, 1, 6, 7))
    require(p0[1] <= LEFT < p1[0], "left count anchor fails")
    require(p6[1] <= RIGHT < p7[0], "right count anchor fails")


def window_labels(predictions, left_endpoint, right_endpoint):
    found = []
    for index, height in enumerate(predictions, start=FIRST_INDEX):
        if left_endpoint[1] <= height <= right_endpoint[0]:
            found.append(index)
        else:
            require(
                height <= left_endpoint[0] or height >= right_endpoint[1],
                f"cannot classify {index} at {height} using strict endpoint brackets",
            )
    return found


def witness(x, y, zeros, anchored, error_cap):
    predictions = points((x, x), (y, y))
    period = x - y
    require(period > 0, "witness period is nonpositive")
    heights = [lo for lo, _ in predictions[1:7]]
    e1, e2, e3, e4 = ENDPOINTS
    labels = [window_labels(heights, e1, e2), window_labels(heights, e3, e4)]
    require(labels == [[], [76291]], f"incorrect witness labels: {labels}")
    if anchored:
        certify_anchors(predictions)
    errors = [error_bounds(p, g) for p, g in zip(predictions[1:7], zeros, strict=True)]
    worst = max(lo for lo, _ in errors), max(hi for _, hi in errors)
    require(worst[1] < error_cap, f"witness error exceeds {error_cap}: {worst}")
    return {
        "period": str(period),
        "p_0_through_p_7": [str(lo) for lo, _ in predictions],
        "labels": labels,
        "error_brackets": [list(map(str, bounds)) for bounds in errors],
        "max_error_bracket": list(map(str, worst)),
        "max_error_less_than": str(error_cap),
    }


def main():
    ctx.prec = 160
    ctx.threads = 1
    zeros, zero_rows, counts = certify_heights()
    e1, e2, e3, e4 = ENDPOINTS
    without_anchors = linear((1, zeros[4]), (-3, e4), (2, e2))
    with_anchors = linear((1, zeros[1]), (-1, e1))
    require(0 < without_anchors[0] < without_anchors[1] < with_anchors[0], "costs not separated")
    require((LEFT + 2 * e4[1]) / 3 < e2[0], "left anchor does not exclude right branch")

    # Boxes enclosing the two limits and all dyadic approximants for m >= 16.
    step = Q(1, 2**ROUNDING_BITS)
    right_branch = points((e4[0] - step, e4[1]), (e2[0], e2[1] + step))
    p1, p2, p3, p4 = right_branch[1:5]
    require(p1[1] < e1[0] and p2[1] < e3[0], "right branch fails window clearance")
    require(e3[1] < p3[0] and e4[1] < p4[0], "right branch fails second-window labels")
    certify_other_errors(right_branch, zeros, 5, without_anchors[0])

    fixed_x = Q(588517, 10)
    left_branch = points((fixed_x, fixed_x), (e1[0] - step, e1[1]))
    require(e1[1] < fixed_x, "left branch period is nonpositive")
    require(e3[1] < fixed_x < e4[0] and e4[1] < left_branch[4][0], "left branch fails labels")
    certify_anchors(left_branch)
    certify_other_errors(left_branch, zeros, 2, with_anchors[0])

    print(json.dumps({
        "python_flint": __version__,
        "flint": __FLINT_VERSION__,
        "working_bits": ctx.prec,
        "published_bracket_counts_in_order": list(counts),
        "zeros": zero_rows,
        "rounding_start_bits": ROUNDING_BITS,
        "without_anchors": {
            "infimum": "gamma_76293 - 3*e4 + 2*e2",
            "strict_bracket": list(map(str, without_anchors)),
            "attained": False,
            "rational_witness": witness(e4[0], e2[1], zeros, False, Q("0.357622")),
        },
        "with_anchors": {
            "infimum": "gamma_76290 - e1",
            "strict_bracket": list(map(str, with_anchors)),
            "attained": False,
            "rational_witness": witness(fixed_x, e1[0], zeros, True, Q("0.452585")),
        },
    }, indent=2))


if __name__ == "__main__":
    main()
