"""Rebuild the six magnetic-box windows and certify every shared rounding phase."""

import json
from collections import Counter
from fractions import Fraction

from flint import acb, arb, ctx


HEIGHT_MIN = 60000
HEIGHT_MAX = 2**20
GRID = 32768
# The three complete I=3 squares at 549d9b14, before any candidate-cover clipping.
CENTERS = ((8800, 24224, 4), (7680, 7168, 3), (9056, 24864, 3))
BOXES = CENTERS + tuple((GRID - x, GRID - y, r) for x, y, r in CENTERS)
RATIO_SCALE = 2**96
HEIGHT_SCALE = 2**64
PHASE_SCALE = 10**15


def integer(ball):
    value = ball.unique_fmpz()
    assert value is not None, ball
    return int(value)


def outward(ball, scale):
    scaled = ball * scale
    return integer(scaled.lower().floor()), integer(scaled.upper().ceil())


def ceil_div(numerator, denominator):
    return -(-numerator // denominator)


def ordered_boundary(left, right, *, lower):
    # The identity of the active clock is itself certified.
    assert left < right or right < left, (left, right)
    if lower:
        return right if left < right else left
    return left if left < right else right


def rebuild_windows(first_slope, second_slope):
    ratio_lo, ratio_hi = outward(second_slope / first_slope, RATIO_SCALE)
    first_turn = integer((HEIGHT_MIN * first_slope).floor())
    last_turn = integer((HEIGHT_MAX * first_slope).floor())
    denominator = GRID * RATIO_SCALE
    first_height_step = 1 / (GRID * first_slope)
    second_height_step = 1 / (GRID * second_slope)
    windows = []
    for box, (x, y, radius) in enumerate(BOXES):
        for first in range(first_turn, last_turn + 1):
            x_lo = GRID * first + x - radius
            x_hi = x_lo + 2 * radius
            # Bound both sides of every second-clock strip that could meet this one.
            second_min = ceil_div(x_lo * ratio_lo - (y + radius) * RATIO_SCALE,
                                  denominator)
            second_max = (x_hi * ratio_hi - (y - radius) * RATIO_SCALE) // denominator
            for second in range(second_min, second_max + 1):
                y_lo = GRID * second + y - radius
                y_hi = y_lo + 2 * radius
                a = ordered_boundary(x_lo * first_height_step, y_lo * second_height_step,
                                     lower=True)
                b = ordered_boundary(x_hi * first_height_step, y_hi * second_height_step,
                                     lower=False)
                if b < a or b < HEIGHT_MIN or a > HEIGHT_MAX:
                    continue
                assert HEIGHT_MIN < a < b < HEIGHT_MAX, (box, first, second, a, b)
                windows.append((box, first, second, a, b))
    return windows


def height_guards(height):
    code = integer((height * HEIGHT_SCALE).floor())
    lo, hi = code - 1, code + 2
    assert arb(lo) / HEIGHT_SCALE < height < arb(hi) / HEIGHT_SCALE
    return lo, hi


def count_at_guard(code):
    height = arb(code) / HEIGHT_SCALE
    assert height.is_exact()
    return integer(height.zeta_nzeros())


def height_hull(lo, hi):
    return (arb(lo) / HEIGHT_SCALE).union(arb(hi) / HEIGHT_SCALE)


def smooth_at_boundary(height, pi, log_pi):
    theta = acb(arb(1) / 4, height / 2).lgamma().imag - height * log_pi / 2
    return 1 + theta / pi


def phase_cut(value):
    floor_value = integer(value.floor())
    assert floor_value < value < floor_value + 1
    cut = outward(floor_value + 1 - value, PHASE_SCALE)
    assert 0 < cut[0] <= cut[1] < PHASE_SCALE
    return cut


def certify_windows(windows, pi):
    log_pi = pi.log()
    rows = []
    for box, first, second, a, b in windows:
        a_guard = height_guards(a)
        b_guard = height_guards(b)
        guard_codes = (*a_guard, *b_guard)
        assert a_guard[1] < b_guard[0]
        n_outer_a, n_inner_a, n_inner_b, n_outer_b = map(count_at_guard, guard_codes)
        assert n_outer_a == n_inner_a <= n_inner_b == n_outer_b
        window_hull = height_hull(a_guard[0], b_guard[1])
        assert acb(arb(1) / 4, window_hull / 2).digamma().real > log_pi
        m_a = smooth_at_boundary(height_hull(*a_guard), pi, log_pi)
        m_b = smooth_at_boundary(height_hull(*b_guard), pi, log_pi)
        assert 0 < m_b - m_a < 1
        rows.append({
            "box": box,
            "turns": (first, second),
            "guard_codes": guard_codes,
            "N_before": n_outer_a,
            "N_through": n_outer_b,
            "m_a": m_a,
            "m_b": m_b,
            "entry_cut": phase_cut(m_b),
            "exit_cut": phase_cut(m_a),
        })
    rows.sort(key=lambda row: row["guard_codes"][0])
    separation = min(right["guard_codes"][0] - left["guard_codes"][-1]
                     for left, right in zip(rows, rows[1:]))
    assert separation > 0
    return rows, separation


def counts_at_phase(rows, phase):
    shift = arb(phase.numerator) / phase.denominator
    return [integer((row["m_b"] + shift).floor()) - integer((row["m_a"] + shift).floor())
            for row in rows]


def confusion(observed, predicted):
    counts = Counter(zip(observed, predicted))
    return {"tn": counts[0, 0], "fp": counts[0, 1],
            "fn": counts[1, 0], "tp": counts[1, 1]}


def sweep(rows, observed):
    # An event is (bounds on phase, row index, new bit), with no coincident events.
    events = sorted((row[cut], index, new_bit)
                    for index, row in enumerate(rows)
                    for cut, new_bit in (("entry_cut", 1), ("exit_cut", 0)))
    events = [((0, 0), None, None), *events, ((PHASE_SCALE, PHASE_SCALE), None, None)]
    gap = min(right[0][0] - left[0][1] for left, right in zip(events, events[1:]))
    assert gap > 0
    initial = counts_at_phase(rows, Fraction(0))
    bits = initial.copy()
    assert all(bit in (0, 1) for bit in bits)
    errors = sum(actual != predicted for actual, predicted in zip(observed, bits))
    minimum = len(rows) + 1
    optimal = []
    for left, right in zip(events, events[1:]):
        _, index, new_bit = left
        if index is not None:
            assert bits[index] == 1 - new_bit
            errors += 1 if new_bit != observed[index] else -1
            bits[index] = new_bit
        if errors < minimum:
            minimum = errors
            optimal = []
        if errors == minimum:
            optimal.append((left, right, [i for i, bit in enumerate(bits) if bit]))
    assert bits == initial
    return minimum, optimal, gap


def describe_optima(rows, observed, minimum, optimal):
    arcs = []
    length_lo = length_hi = 0
    for (left, left_index, left_bit), (right, right_index, right_bit), active in optimal:
        lo, hi = right[0] - left[1], right[1] - left[0]
        length_lo += lo
        length_hi += hi
        witness_scale = 10**6
        ticks = (left[1] + right[0]) * witness_scale // (2 * PHASE_SCALE)
        witness = Fraction(ticks, witness_scale)
        assert left[1] < witness * PHASE_SCALE < right[0]
        predicted = counts_at_phase(rows, witness)
        assert [i for i, bit in enumerate(predicted) if bit] == active
        counts = confusion(observed, predicted)
        assert counts["fp"] + counts["fn"] == minimum
        arcs.append({
            "left_enclosure": left,
            "right_enclosure": right,
            "left_event_window": left_index,
            "right_event_window": right_index,
            "left_event": "entry" if left_bit else "exit",
            "right_event": "entry" if right_bit else "exit",
            "closed_window_left_included": left_bit == 1,
            "closed_window_right_included": right_bit == 0,
            "length_enclosure": (lo, hi),
            "witness": str(witness),
            "predicted_ordinals_if_hit": [rows[i]["N_through"] for i in active],
            "witness_confusion": counts,
        })
    return arcs, (length_lo, length_hi)


def main():
    ctx.prec = 192
    pi = arb.pi()
    base = (1 - arb(244) / 1734).acos()
    slopes = [((1 - arb(distance) / 1734).acos() - base) / (2 * pi)
              for distance in (724, 804)]
    assert all(slope > 0 for slope in slopes)
    rows, height_gap = certify_windows(rebuild_windows(*slopes), pi)
    observed = [row["N_through"] - row["N_before"] for row in rows]
    assert len(rows) == 177 and set(observed) == {0, 1}
    hit_rows = [row for row, bit in zip(rows, observed) if bit]
    assert [row["N_through"] for row in hit_rows] == [89706, 897428, 1117804, 1558711]
    hits_by_phase = sorted(hit_rows, key=lambda row: row["entry_cut"])
    assert all(row["entry_cut"][1] < row["exit_cut"][0] for row in hits_by_phase)
    assert all(left["exit_cut"][1] < right["entry_cut"][0]
               for left, right in zip(hits_by_phase, hits_by_phase[1:]))

    natural = confusion(observed, counts_at_phase(rows, Fraction(1, 2)))
    assert natural == {"tn": 173, "fp": 0, "fn": 4, "tp": 0}
    minimum, optimal, gap = sweep(rows, observed)
    assert minimum == 3 and len(optimal) == 4
    assert all(left[1] is not None and right[1] is not None for left, right, _ in optimal)
    arcs, length = describe_optima(rows, observed, minimum, optimal)
    for row in rows:
        row["M_left_ticks"] = outward(row.pop("m_a"), PHASE_SCALE)
        row["M_right_ticks"] = outward(row.pop("m_b"), PHASE_SCALE)
    by_box = Counter(row["box"] for row in rows)
    print(json.dumps({
        "height_range": [HEIGHT_MIN, HEIGHT_MAX],
        "box_grid": GRID,
        "boxes_center_and_radius": BOXES,
        "height_guard_scale": HEIGHT_SCALE,
        "height_guard_gap_lower_ticks": height_gap,
        "phase_enclosure_scale": PHASE_SCALE,
        "windows": len(rows),
        "windows_by_box": [by_box[i] for i in range(len(BOXES))],
        "hit_ordinals": [row["N_through"] for row in hit_rows],
        "nearest_integer_confusion": natural,
        "minimum_error_count": minimum,
        "phase_events": 2 * len(rows),
        "phase_event_gap_lower_ticks": gap,
        "optimal_phase_arcs_left_closed_right_open": arcs,
        "total_optimal_phase_length_enclosure": length,
        "rows": rows,
    }, indent=2))


if __name__ == "__main__":
    main()
