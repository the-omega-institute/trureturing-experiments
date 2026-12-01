"""Replay the fixed quartic Taylor receiver on the integer block 65..128."""

from argparse import ArgumentParser
import json
from math import lcm
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx


HERE = Path(__file__).resolve().parent
BASELINE = "63eb2367"
CHANNELS = range(65, 129)
LAST_ORDER = 13
LAST_TAIL = 16
CUTOFFS = (32768, 56000)
SCALE = 10**12

base = run_path(str(HERE / "ch39-tapered-residual-taylor-order.py"))
grid = base["grid"]
window = base["window"]
window_coefficients = base["window_coefficients"]
log_margin = base["log_margin"]

# Real parts of e^(i*lambda*g) i^k read cosine at even k and sine at odd k.
MONOMIALS = tuple(
    [(r, j, r - j) for r in range(1, LAST_ORDER + 1)
     for j in range(min(4, r) + 1) if (r - j) % 2 == parity]
    for parity in (0, 1)
)


def spectral_sums(pairs, cutoff, frequencies, crossed_indices):
    """Build direct readouts, signed moments and phase-independent absolute moments."""
    interior = pairs[:len(pairs) - len(crossed_indices)]
    direct = {m: arb(0) for m in CHANNELS}
    signed = {m: [arb(0) for _ in range(LAST_ORDER + 1)] for m in CHANNELS}
    frozen_window = {m: [arb(0) for _ in range(LAST_ORDER + 1)] for m in CHANNELS}
    absolute = [[arb(0) for _ in range(LAST_TAIL + 2)] for _ in range(5)]
    edge_weight = arb(0)

    for n in crossed_indices:
        gamma, g = pairs[n - 1]
        assert gamma < cutoff < g
        weight = window(gamma, cutoff)
        edge_weight += weight
        for m, frequency in frequencies.items():
            direct[m] -= weight * (frequency * gamma).cos()

    max_shift = arb(0)
    for start in range(0, len(interior), 2048):
        block = interior[start:start + 2048]
        columns = [[], []]
        weighted_pairs = []
        for gamma, g in block:
            shift = gamma - g
            max_shift = max(max_shift, abs(shift).upper())
            coefficients = window_coefficients(g, shift, cutoff)
            weighted_pairs.append((gamma, g, window(gamma, cutoff), coefficients[0]))
            powers = [arb(1)]
            for k in range(1, LAST_TAIL + 2):
                powers.append(powers[-1] * shift / k)
            for row, coefficient in zip(absolute, coefficients, strict=True):
                for k, power in enumerate(powers):
                    row[k] += abs(coefficient * power)
            for column, monomials in zip(columns, MONOMIALS, strict=True):
                column.extend(coefficients[j] * powers[k] for _, j, k in monomials)
        matrices = [
            arb_mat(len(block), len(monomials), column)
            for monomials, column in zip(MONOMIALS, columns, strict=True)
        ]

        for m, frequency in frequencies.items():
            sines, cosines = [], []
            for gamma, g, actual_weight, smooth_weight in weighted_pairs:
                sine, cosine = (frequency * g).sin_cos()
                sines.append(sine)
                cosines.append(cosine)
                direct[m] += smooth_weight * cosine - actual_weight * (frequency * gamma).cos()
            frequency_powers = [frequency**k for k in range(LAST_ORDER + 1)]
            for phases, matrix, monomials in zip((cosines, sines), matrices, MONOMIALS, strict=True):
                moments = arb_mat(1, len(block), phases) * matrix
                for i, (order, j, k) in enumerate(monomials):
                    # The minus sign comes from F(g) - F(g + shift).
                    term = (-1)**((k + 1)//2 + 1) * moments[0, i] * frequency_powers[k]
                    signed[m][order] += term
                    if j == 0:
                        frozen_window[m][order] += term
    return direct, signed, frozen_window, absolute, edge_weight, max_shift


def blind_decode(log_reading):
    reading = log_reading.exp()
    integer = (reading + arb(1) / 2).floor().unique_fmpz()
    assert integer is not None, reading
    integer = int(integer)
    assert abs(reading - integer) < arb(1) / 2, reading
    return reading, integer


def jump_ratios():
    previous = lcm(*range(1, CHANNELS.start))
    for m in CHANNELS:
        current = lcm(previous, m)
        yield m, current // previous
        previous = current


def maximum(values):
    return base["extrema"](values)


def minimum(values):
    result = maximum({m: -value for m, value in values.items()})
    low, high = result["value_1e12"]
    result["value_1e12"] = [-high, -low]
    return result


def evaluate(cutoff):
    pairs, smooth_sha, boundary = base["heights"](cutoff)
    frequencies = {m: arb(m).log() for m in CHANNELS}
    direct, signed, frozen_window, absolute, edge_weight, max_shift = spectral_sums(
        pairs, cutoff, frequencies, boundary["crossed_indices"]
    )

    orders = range(1, LAST_ORDER + 1)
    tail_orders = range(1, LAST_TAIL + 1)
    normalizers = {m: 2 * arb.pi() * arb(m).sqrt() / cutoff for m in CHANNELS}
    full_logs = {m: normalizers[m] * direct[m] for m in CHANNELS}
    taylor_logs = {}
    for m in CHANNELS:
        reading = arb(0)
        taylor_logs[m] = {}
        for order in orders:
            reading += normalizers[m] * signed[m][order]
            taylor_logs[m][order] = reading
    full_decoded = {m: blind_decode(log) for m, log in full_logs.items()}
    taylor_decoded = {
        m: {order: blind_decode(log) for order, log in logs.items()}
        for m, logs in taylor_logs.items()
    }

    max_phase_shift = frequencies[CHANNELS.stop - 1] * max_shift
    channels, tails, full_errors, full_margins = {}, {}, {}, {}
    errors = {order: {} for order in orders}
    log_errors = {order: {} for order in orders}
    misses = {order: [] for order in orders}
    full_misses, reversals = [], []
    # The exact integer targets enter only after the blind readouts.
    for m, jump in jump_ratios():
        frequency = frequencies[m]
        normal = normalizers[m]
        full_log = full_logs[m]
        full_value, full_integer = full_decoded[m]
        full_errors[m] = abs(full_value - jump)
        full_margins[m] = log_margin(full_log, jump)
        if full_integer != jump:
            full_misses.append(m)
        tails[m] = {}
        for order in tail_orders:
            remainder = arb(0)
            for j, moments in enumerate(absolute):
                k = max(0, order - j + 1)
                remainder += moments[k] * frequency**k
            tails[m][order] = normal * (remainder + edge_weight)

        high_boundary = (arb(jump) + arb(1) / 2).log()
        low_boundary = (arb(jump) - arb(1) / 2).log()
        row = {}
        earlier_correct = False
        for order in orders:
            value, integer = taylor_decoded[m][order]
            log = taylor_logs[m][order]
            residual = full_log - log
            errors[order][m] = abs(value - jump)
            log_errors[order][m] = abs(residual)
            assert abs(residual) < tails[m][order], (cutoff, m, order)
            if integer != jump:
                misses[order].append(m)
                if order > 8 and earlier_correct:
                    reversals.append([m, order])
            elif order >= 8:
                earlier_correct = True
            leading = normal * frozen_window[m][order]
            row[order] = {
                "decoded": integer,
                "exp_1e12": grid(value),
                "log_1e12": grid(log),
                "signed_full_minus_taylor_log_1e12": grid(residual),
                "signed_log_minus_upper_boundary_1e12": grid(log - high_boundary),
                "signed_log_minus_lower_boundary_1e12": grid(log - low_boundary),
                "signed_log_increment_1e12": grid(normal * signed[m][order]),
                "signed_log_increment_j0_1e12": grid(leading),
                "signed_log_increment_j1_to_j4_1e15": grid(normal * signed[m][order] - leading, 10**15),
            }
        channels[m] = {
            "jump": jump,
            "full": {
                "decoded": full_integer,
                "exp_1e12": grid(full_value),
                "log_1e12": grid(full_log),
                "signed_log_minus_upper_boundary_1e12": grid(full_log - high_boundary),
                "signed_log_minus_lower_boundary_1e12": grid(full_log - low_boundary),
            },
            "orders": row,
        }

    tail_summary = {}
    if all(margin > 0 for margin in full_margins.values()):
        for order in tail_orders:
            ratios = {m: tails[m][order] / full_margins[m] for m in CHANNELS}
            tail_summary[order] = {
                "max_bound_over_full_log_margin": maximum(ratios),
                "max_absolute_log_bound": maximum({m: tails[m][order] for m in CHANNELS}),
                "all_channels_guaranteed": all(ratio < 1 for ratio in ratios.values()),
            }
    permanent = next(
        (order for order, summary in tail_summary.items()
         if summary["all_channels_guaranteed"] and max_phase_shift < order - 2),
        None,
    )
    # Every earlier order must have a definite obstruction for this bound.
    if permanent is not None:
        for order in range(1, permanent):
            ratio = tail_summary[order]["max_bound_over_full_log_margin"]
            assert ratio["value_1e12"][0] >= SCALE, (cutoff, order, ratio)
    assert permanent is not None and permanent <= LAST_ORDER, (cutoff, permanent)

    worst_full = maximum(full_errors)
    return {
        "baseline": BASELINE,
        "cutoff": cutoff,
        "actual_pairs": len(pairs),
        "interior_pairs": len(pairs) - len(boundary["crossed_indices"]),
        "actual_sha256": base["ACTUAL_SHA"],
        "smooth_prefix_sha256": smooth_sha,
        "boundary": boundary,
        "worst_crossed_pair_log_bound_upper_1e18": grid(normalizers[128] * edge_weight, 10**18)[1],
        "max_abs_interior_phase_shift_upper_1e12": grid(max_phase_shift)[1],
        "full": {
            "correct": len(CHANNELS) - len(full_misses),
            "failed_m": full_misses,
            "max_absolute_exp_error": worst_full,
            "target_exp_margin_lower_1e12": SCALE // 2 - worst_full["value_1e12"][1],
            "minimum_target_log_margin": minimum(full_margins),
        },
        "orders": {
            order: {
                "correct": len(CHANNELS) - len(misses[order]),
                "failed_m": misses[order],
                "max_absolute_exp_error": maximum(errors[order]),
                "target_exp_margin_lower_1e12": SCALE // 2 - maximum(errors[order])["value_1e12"][1],
                "max_absolute_log_truncation_error": maximum(log_errors[order]),
            }
            for order in orders
        },
        "correct_then_wrong_at_order_above_eight": reversals,
        "first_all_correct_order": next((order for order in orders if not misses[order]), None),
        "first_permanent_order_from_absolute_tail": permanent,
        "first_permanent_order_from_replay_and_tail": 1 + max(
            (order for order in orders if misses[order]), default=0
        ),
        "tails": tail_summary,
        "channels": channels,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, choices=CUTOFFS, required=True)
    cutoff = parser.parse_args().height
    ctx.prec, ctx.threads = 192, 1
    print(json.dumps(evaluate(cutoff), indent=2))


if __name__ == "__main__":
    main()
