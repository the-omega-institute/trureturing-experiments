"""Arb replay of the marked prime-19 cubic trace on (2048, 4096].

Run with Python 3 and python-flint. No input files are needed.
"""
import json

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx

LOW, HIGH = 2048, 4096
PRIME = 19
PIN = "7ae6603ce787cdae5de1ce94f308bb7e39c05231"
REFERENCE_THRESHOLD = (405466550, 405466551)  # published open bounds, in 1e-6


def strict_bounds(ball, digits):
    scale = 10**digits
    scaled = ball * scale
    lower = int(scaled.lower().floor().fmpz()) - 1
    upper = int(scaled.upper().ceil().fmpz()) + 1
    # Tighten when the adjacent integer still gives a strict enclosure.
    lower += int(arb(lower + 1) < scaled)
    upper -= int(scaled < arb(upper - 1))
    assert arb(lower) < scaled < arb(upper)
    return [lower, upper]


def zero_count(height):
    count = height.zeta_nzeros()
    assert count.is_exact()
    return int(count.fmpz())


def run(precision, direct_cosine):
    ctx.prec = precision
    low_count = zero_count(arb(LOW))
    high_count = zero_count(arb(HIGH))
    # Counts on both sides rule out even an off-line zero on a window edge.
    guard = arb(1) / 1024
    for boundary, count in ((LOW, low_count), (HIGH, high_count)):
        assert zero_count(boundary - guard) == count
        assert zero_count(boundary + guard) == count

    count = high_count - low_count
    assert low_count > 0 and count > 0
    zeros = acb.zeta_zeros(low_count, count + 2)
    assert len(zeros) == count + 2
    assert all(z.real == arb(1) / 2 for z in zeros)
    heights = [z.imag for z in zeros]
    assert all(a < b for a, b in zip(heights, heights[1:]))
    assert heights[0] < LOW < heights[1]
    assert heights[-2] < HIGH < heights[-1]

    log_prime = arb(PRIME).log()
    if direct_cosine:
        angles = [g * log_prime for g in heights[1:-1]]
        cos_one = sum(theta.cos() for theta in angles)
        cos_three = sum((3 * theta).cos() for theta in angles)
    else:
        phases = [acb(0, -g * log_prime).exp() for g in heights[1:-1]]
        cos_one = sum(z.real for z in phases)
        cos_three = sum((z**3).real for z in phases)
    scale = arb(2) / (HIGH - LOW)
    pi = arb.pi()
    one = scale * (-3 * pi / 2).exp() * cos_three
    three = scale * (-pi / 2).exp() * cos_one

    outcome = {
        "primary_order_R3_lt_R1_lt_zero": three < one < 0,
        "marked_traces_in_units_1e-9": {"1": strict_bounds(one, 9),
                                        "3": strict_bounds(three, 9)},
        "N_greater_equal_1_with_N_not_dividing_3": "exact zero",
    }
    if three < one and three < 0:
        versus_one = 18 / (one - three)
        versus_two = 9 / (-three)
        outcome["unique_marked_minimum_positive_flux"] = 3
        outcome["score_comparison_thresholds_in_units_1e-6"] = {
            "versus_1": strict_bounds(versus_one, 6),
            "versus_2": strict_bounds(versus_two, 6),
        }
        if versus_one > versus_two:
            threshold, active_rival = versus_one, 1
        elif versus_two > versus_one:
            threshold, active_rival = versus_two, 2
        else:
            threshold, active_rival = versus_one.max(versus_two), None
        outcome["active_rival"] = active_rival
        outcome["strict_marked_threshold_in_units_1e-6"] = strict_bounds(threshold, 6)
        first_low, first_high = REFERENCE_THRESHOLD
        if threshold * 10**6 > first_high:
            shift = "higher"
        elif threshold * 10**6 < first_low:
            shift = "lower"
        else:
            shift = "unresolved"
        outcome["threshold_relative_to_first_window"] = shift
    else:
        if one < three and one < 0:
            outcome["unique_marked_minimum_positive_flux"] = 1
        if three >= 0 or one <= three:
            outcome["strict_flux_3_win_for_eta_ge_0"] = "impossible"
        else:
            outcome["strict_flux_3_win_for_eta_ge_0"] = "unresolved"

    endpoint_rows = [
        {"index": index, "height_in_units_1e-9": strict_bounds(height, 9)}
        for index, height in zip(
            (low_count, low_count + 1, high_count, high_count + 1),
            (heights[0], heights[1], heights[-2], heights[-1]),
        )
    ]
    return {
        "full_strip_counts_at_edges": [low_count, high_count],
        "edge_guard_dyadic_denominator": 1024,
        "zeros_in_window_counted_with_multiplicity": count,
        "first_last_included_zero_indices": [low_count + 1, high_count],
        "adjacent_zeros": endpoint_rows,
        **outcome,
    }, (one, three)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    primary, complex_traces = run(160, direct_cosine=False)
    check, cosine_traces = run(224, direct_cosine=True)
    assert all(a.overlaps(b) for a, b in zip(complex_traces, cosine_traces))
    assert primary == check
    return {
        "public_predecessor_pin": PIN,
        "prime": PRIME,
        "window_lower_open_upper_closed": [LOW, HIGH],
        "marked_holonomy_offset": 0,
        "normalized_trace_factor": "2/(upper-lower)",
        "python_flint": __version__,
        "flint": __FLINT_VERSION__,
        "arb_precision_bits": [160, 224],
        "harmonic_paths": ["complex exponential and cube", "real cosines"],
        "reference_marked_threshold_in_units_1e-6": REFERENCE_THRESHOLD,
        "interval_endpoint_convention": "strict open bounds",
        **primary,
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, allow_nan=False))
