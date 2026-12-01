"""Certify nearest-integer LCM jumps from a tapered same-index Taylor residual."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from math import factorial, lcm
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx


HERE = Path(__file__).resolve().parent
HEIGHT_COUNTS = {32768: (39424, 39424), 56000: (72152, 72151)}
ACTUAL_SHA = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
SMOOTH_SHA = "188d2ef22545068bf946fdf5d1ac937e7901913a241235c0de4fb78e4c6aa201"
SCALE = 10**12
EDGE_SCALE = 10**18
DEGREE = 8
TAIL_DEGREE = 16
CHANNELS = range(2, 65)
TERMS = [
    [(order, j, order - j) for order in range(1, DEGREE + 1)
     for j in range(min(4, order) + 1) if (order - j) % 2 == parity]
    for parity in (0, 1)
]


def grid(ball, scale=SCALE):
    scaled = scale * ball
    return [
        int(scaled.lower().floor().unique_fmpz()),
        int(scaled.upper().ceil().unique_fmpz()),
    ]


def height_ball(code):
    return arb(2 * code, 1) / 2**81


def heights(cutoff):
    actual_count, smooth_count = HEIGHT_COUNTS[cutoff]
    total = HEIGHT_COUNTS[56000][0]
    raw = (HERE / "ch39-prime-two-zero-heights.u96be").read_bytes()
    assert len(raw) == 12 * total and sha256(raw).hexdigest() == ACTUAL_SHA
    assert arb(cutoff).zeta_nzeros().unique_fmpz() == actual_count
    count_to_check = min(actual_count + 1, total)
    actual_codes = [
        int.from_bytes(raw[12 * i:12 * (i + 1)], "big") for i in range(count_to_check)
    ]
    midpoint = run_path(str(HERE / "ch39-smooth-midpoints-global-shell.py"))
    round_height = run_path(str(HERE / "ch39-catalog-smooth-gauge-comparison-count.py"))[
        "rounded_height"
    ]
    smooth_codes = [
        round_height(midpoint["first_midpoint"](), 1),
        *(round_height(midpoint["control"]["smooth"](n), n) for n in range(2, count_to_check + 1)),
    ]
    smooth_digest = sha256(b"".join(code.to_bytes(12, "big") for code in smooth_codes)).hexdigest()
    if count_to_check == total:
        assert smooth_digest == SMOOTH_SHA

    actual, smooth = [[height_ball(code) for code in codes] for codes in (actual_codes, smooth_codes)]
    for column, count in ((actual, actual_count), (smooth, smooth_count)):
        assert column[0] > 0
        assert all(a < b for a, b in zip(column, column[1:]))
        assert column[count - 1] < cutoff
        assert count == len(column) or column[count] > cutoff
    assert smooth_count <= actual_count <= len(smooth) and smooth_count < len(smooth)
    boundary = {
        "height_balls_1e12": {
            "actual_first": grid(actual[0]),
            "smooth_first": grid(smooth[0]),
            "actual_last_inside": grid(actual[actual_count - 1]),
            "smooth_last_inside": grid(smooth[smooth_count - 1]),
            "smooth_first_outside": grid(smooth[smooth_count]),
        },
        "crossed_indices": list(range(smooth_count + 1, actual_count + 1)),
    }
    gaps = [actual[0], smooth[0], cutoff - actual[actual_count - 1],
            cutoff - smooth[smooth_count - 1], smooth[smooth_count] - cutoff]
    if actual_count < len(actual):
        boundary["height_balls_1e12"]["actual_first_outside"] = grid(actual[actual_count])
        gaps.append(actual[actual_count] - cutoff)
    gap_lower = min(gap.lower() for gap in gaps)
    assert gap_lower > 0
    boundary["certified_gap_lower_1e12"] = grid(gap_lower)[0]
    return list(zip(actual[:actual_count], smooth[:actual_count], strict=True)), smooth_digest, boundary


def window(height, cutoff):
    relative = height / cutoff
    return 30 * (relative * (1 - relative))**2


def window_coefficients(g, delta, cutoff):
    """Coefficients of W((g + s*delta)/T), in ascending powers of s."""
    u = g / cutoff
    v = delta / cutoff
    product = u * (1 - u)
    return (
        30 * product**2,
        60 * product * (1 - 2 * u) * v,
        30 * (1 - 6 * product) * v**2,
        60 * (2 * u - 1) * v**3,
        30 * v**4,
    )


def extrema(values):
    lower = max(value.lower() for value in values.values())
    upper = max(value.upper() for value in values.values())
    return {
        "m": [m for m, value in values.items() if value.upper() >= lower],
        "value_1e12": [grid(lower)[0], grid(upper)[1]],
    }


def log_margin(reading, jump):
    return (reading - (arb(jump) - arb(1) / 2).log()).min(
        (arb(jump) + arb(1) / 2).log() - reading
    )


def nearest(value):
    rounded = (value + arb(1) / 2).floor().unique_fmpz()
    assert rounded is not None, value
    return int(rounded)


def spectral_sums(pairs, cutoff, frequencies, crossed_indices):
    # Each entry sums |a_j| |delta|^k / k!, including k=0 for omitted window powers.
    moments = [[arb(0) for _ in range(TAIL_DEGREE + 2)] for _ in range(5)]
    reference = {m: arb(0) for m in CHANNELS}
    edge = {m: arb(0) for m in CHANNELS}
    coefficients = {m: [arb(0) for _ in range(DEGREE + 1)] for m in CHANNELS}
    edge_weight = arb(0)
    if crossed_indices:
        for n in crossed_indices:
            gamma, g = pairs[n - 1]
            assert gamma < cutoff < g
            weight = window(gamma, cutoff)
            edge_weight += weight
            for m, frequency in frequencies.items():
                edge[m] -= weight * (frequency * gamma).cos()
    interior = pairs[:len(pairs) - len(crossed_indices)]

    for start in range(0, len(interior), 2048):
        block = interior[start:start + 2048]
        columns = [[], []]
        weights = []
        for gamma, g in block:
            delta = gamma - g
            a = window_coefficients(g, delta, cutoff)
            weights.append((a[0], window(gamma, cutoff)))
            powers = [arb(1)]
            for k in range(1, TAIL_DEGREE + 2):
                powers.append(powers[-1] * delta / k)
            for row, value in zip(moments, a, strict=True):
                for k, power in enumerate(powers):
                    row[k] += abs(value * power)
            for column, terms in zip(columns, TERMS, strict=True):
                column.extend(a[j] * powers[k] * (-1)**((k + 1)//2) for _, j, k in terms)
        matrices = [
            arb_mat(len(block), len(terms), column)
            for terms, column in zip(TERMS, columns, strict=True)
        ]
        for m, frequency in frequencies.items():
            sines, cosines = [], []
            for (gamma, g), (smooth_weight, actual_weight) in zip(block, weights, strict=True):
                sine, cosine = (frequency * g).sin_cos()
                sines.append(sine)
                cosines.append(cosine)
                reference[m] += smooth_weight * cosine - actual_weight * (frequency * gamma).cos()
            for phase, matrix, terms in zip((cosines, sines), matrices, TERMS, strict=True):
                products = arb_mat(1, len(block), phase) * matrix
                for idx, (order, _, k) in enumerate(terms):
                    coefficients[m][order] -= products[0, idx] * frequency**k
    return reference, edge, coefficients, moments, edge_weight


def evaluate(cutoff):
    pairs, smooth_digest, boundary = heights(cutoff)
    frequencies = {m: arb(m).log() for m in CHANNELS}
    reference, edge, terms, moments, edge_weight = spectral_sums(
        pairs, cutoff, frequencies, boundary["crossed_indices"]
    )
    scores, summaries = {}, {}
    errors = {d: {} for d in range(1, DEGREE + 1)}
    log_errors = {d: {} for d in errors}
    tails = {d: {} for d in range(1, TAIL_DEGREE + 1)}
    interior_tails = {d: {} for d in tails}
    exact_margins = {}
    certified_at = []
    certified_with_edge_at = []
    previous_lcm = 1
    exact_errors = {}
    for m, frequency in frequencies.items():
        new_lcm = lcm(previous_lcm, m)
        jump = new_lcm // previous_lcm
        previous_lcm = new_lcm
        normal = 2 * arb.pi() * arb(m).sqrt() / cutoff
        exact = normal * (reference[m] + edge[m])
        exact_value = exact.exp()
        assert nearest(exact_value) == jump
        exact_errors[m] = abs(exact_value - jump)
        exact_margins[m] = log_margin(exact, jump)
        assert exact_margins[m] > 0
        reading = arb(0)
        edge_log = normal * edge[m]
        edge_bound = normal * edge_weight
        degrees = {}
        for d in tails:
            remainder = arb(0)
            for j, row in enumerate(moments):
                k = max(0, d - j + 1)
                remainder += row[k] * frequency**k
            interior_tail = normal * remainder
            tail = interior_tail + edge_bound
            tails[d][m] = tail
            interior_tails[d][m] = interior_tail
            if d > DEGREE:
                continue
            reading += normal * terms[m][d]
            value = reading.exp()
            corrected = reading + edge_log
            error = abs(value - jump)
            log_error = abs(exact - reading)
            assert log_error < tail and abs(exact - corrected) < interior_tail
            degrees[d] = {
                "rounded": nearest(value),
                "exp_1e12": grid(value),
                "log_1e12": grid(reading),
                "absolute_log_error_1e12": grid(log_error),
                "absolute_tail_bound_upper_1e12": grid(tail)[1],
                "rounding_certified_from_taylor_and_tail": log_margin(reading, jump) > tail,
                "edge_corrected_rounded": nearest(corrected.exp()),
            }
            errors[d][m] = error
            log_errors[d][m] = log_error
        scores[m] = {
            "lcm_jump": jump,
            "direct_log_1e12": grid(exact),
            "direct_exp_1e12": grid(exact_value),
            "direct_log_margin_1e12": grid(exact_margins[m]),
            "edge_log_1e18": grid(edge_log, EDGE_SCALE),
            "edge_log_abs_upper_1e18": grid(edge_bound, EDGE_SCALE)[1],
            "degrees": degrees,
        }
    for d, channel_tails in tails.items():
        ratio = {m: tail / exact_margins[m] for m, tail in channel_tails.items()}
        corrected_ratio = {
            m: tail / exact_margins[m] for m, tail in interior_tails[d].items()
        }
        if all(value < 1 for value in ratio.values()):
            certified_at.append(d)
        if all(value < 1 for value in corrected_ratio.values()):
            certified_with_edge_at.append(d)
        summary = {
            "worst_log_tail_bound": extrema(channel_tails),
            "worst_tail_over_direct_log_margin": extrema(ratio),
        }
        if d <= DEGREE:
            summary.update(
                failed_m=[m for m, row in scores.items() if row["degrees"][d]["rounded"] != row["lcm_jump"]],
                edge_corrected_failed_m=[
                    m for m, row in scores.items() if row["degrees"][d]["edge_corrected_rounded"] != row["lcm_jump"]
                ],
                worst_absolute_exp_error=extrema(errors[d]),
                worst_absolute_log_error=extrema(log_errors[d]),
                certified_from_taylor_and_tail_m=[
                    m for m, row in scores.items() if row["degrees"][d]["rounding_certified_from_taylor_and_tail"]
                ],
            )
        summaries[d] = summary
    all_correct = [d for d in errors if not summaries[d]["failed_m"]]
    all_correct_edge = [d for d in errors if not summaries[d]["edge_corrected_failed_m"]]
    worst_exact = extrema(exact_errors)
    negative_margin = extrema({m: -margin for m, margin in exact_margins.items()})
    margin_low, margin_high = negative_margin["value_1e12"]
    first_tail_degree = min(certified_at, default=None)
    max_shift = frequencies[64] * max(abs(gamma - g).upper() for gamma, g in pairs)
    tails_decrease = first_tail_degree is not None and max_shift < first_tail_degree - 2
    return {
        "height": cutoff,
        "actual_count": HEIGHT_COUNTS[cutoff][0],
        "smooth_count": HEIGHT_COUNTS[cutoff][1],
        "actual_sha256": ACTUAL_SHA,
        "smooth_prefix_sha256": smooth_digest,
        "boundary": boundary,
        "edge_weight_1e18": grid(edge_weight, EDGE_SCALE),
        "worst_edge_log_abs_upper_1e18": max(row["edge_log_abs_upper_1e18"] for row in scores.values()),
        "worst_direct_absolute_exp_error": worst_exact,
        "direct_exp_margin_lower_1e12": SCALE // 2 - worst_exact["value_1e12"][1],
        "minimum_direct_log_margin": {
            "m": negative_margin["m"], "value_1e12": [-margin_high, -margin_low],
        },
        "least_all_correct_degree": min(all_correct, default=None),
        "least_all_correct_degree_with_edge": min(all_correct_edge, default=None),
        "least_degree_guaranteed_by_tail_and_direct_log_margin": first_tail_degree,
        "tail_guarantee_holds_at_every_higher_degree": tails_decrease,
        "max_abs_phase_shift_upper_1e12": grid(max_shift)[1],
        "least_degree_guaranteed_by_tail_and_direct_log_margin_with_edge": min(
            certified_with_edge_at, default=None
        ),
        "degrees": summaries,
        "channels": scores,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, choices=HEIGHT_COUNTS, default=32768)
    args = parser.parse_args()
    ctx.prec, ctx.threads = 192, 1
    print(json.dumps(evaluate(args.height), indent=2))
