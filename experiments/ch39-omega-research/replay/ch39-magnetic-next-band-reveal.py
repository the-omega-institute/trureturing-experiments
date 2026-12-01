"""Score the frozen 171 magnetic closed windows using Arb zero counts."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from flint import acb, acb_series, arb, ctx


FORECAST_COMMIT = "41e8565f3575e93f26d6d8885fac59150a436d7a"
FORECAST_NAME = "ch39-magnetic-next-band-forecast.md"
TABLE_SHA = "9bef4bad496e58b4111a6aa6d9599327df4ae4759081b09c18d5912072d8910d"
HEADER = (b"box\tturn_1\tturn_2\tleft_lo\tleft_hi\t"
          b"right_lo\tright_hi\tcount_1_2\tcount_11_32")
BAND = (1 << 20, 1 << 21)
GRID = 32768
HEIGHT_SCALE = 1 << 64
MARGIN_SCALE = 10**15
DERIVATIVE_SCALE = 1000
BOXES = (
    ((7677, 7683), (7165, 7171)),
    ((8796, 8804), (24220, 24228)),
    ((9053, 9059), (24861, 24867)),
    ((23709, 23715), (7901, 7907)),
    ((23964, 23972), (8540, 8548)),
    ((25085, 25091), (25597, 25603)),
)
DISAGREEMENT = (1, 93688, 106345)


def forecast_rows(path):
    raw = path.read_bytes()
    # The canonical TSV is stored literally in the Markdown fence in the ZIP.
    opening, closing = b"\n```tsv\n", b"\n```\n"
    if raw.count(opening) != 1:
        raise ValueError(f"Expected one TSV fence in {path}")
    table, end, _ = raw.split(opening, 1)[1].partition(closing)
    if not end or sha256(table + b"\n").hexdigest() != TABLE_SHA:
        raise ValueError(f"Frozen forecast TSV digest mismatch in {path}")
    header, *lines = table.split(b"\n")
    assert header == HEADER
    rows = [tuple(map(int, line.split(b"\t"))) for line in lines]
    assert len(rows) == 171 and all(len(row) == 9 for row in rows)
    assert len({row[:3] for row in rows}) == len(rows)
    assert [row[:3] for row in rows if row[-2] != row[-1]] == [DISAGREEMENT]
    return rows


def shell_clocks():
    # Derive the two geometric slopes directly from the three shell chords.
    angles = [(1 - arb(chord) / 1734).acos() for chord in (244, 724, 804)]
    full_turn = 2 * arb.pi()
    return tuple((angle - angles[0]) / full_turn for angle in angles[1:])


def height(code):
    value = arb(code) / HEIGHT_SCALE
    assert value.is_exact(), code
    return value


def count_at(value):
    assert value.is_exact(), value
    count = value.zeta_nzeros()
    integer = count.unique_fmpz()
    assert count.is_exact() and integer is not None, (value, count)
    return int(integer)


def check_guards(window, guards, clocks):
    box, *turns = window
    left_edges = [arb(BAND[0])]
    right_edges = [arb(BAND[1])]
    for slope, turn, (lower, upper) in zip(clocks, turns, BOXES[box], strict=True):
        left_edges.append((turn + arb(lower) / GRID) / slope)
        right_edges.append((turn + arb(upper) / GRID) / slope)
    left = left_edges[0].max(left_edges[1]).max(left_edges[2])
    right = right_edges[0].min(right_edges[1]).min(right_edges[2])
    a, b, c, d = guards
    assert BAND[0] < a < left < b < c < right < d < BAND[1], window


def strict_floor(value):
    integer = value.floor().unique_fmpz()
    assert integer is not None and integer < value < integer + 1, value
    return int(integer)


def margin_interval(value):
    ticks = value * MARGIN_SCALE
    lower = int(ticks.lower().floor().unique_fmpz())
    upper = int(ticks.upper().ceil().unique_fmpz())
    assert lower < ticks < upper, value
    return [lower, upper]


def check_zero(index, window, clocks):
    zero = acb.zeta_zero(index)
    assert zero.real == arb(1) / 2, index
    ordinate = zero.imag
    tick = strict_floor(ordinate * HEIGHT_SCALE)
    h0, h1 = height(tick), height(tick + 1)
    assert h0 < ordinate < h1, index
    counts = count_at(h0), count_at(h1)
    assert counts == (index - 1, index), (index, counts)
    derivative_ticks = abs(acb_series([zero, acb(1)], prec=2).zeta()[1]) * DERIVATIVE_SCALE
    derivative_lower = int(derivative_ticks.lower().floor().unique_fmpz())
    assert 0 < derivative_lower < derivative_ticks, index

    box, *turns = window
    cell = []
    rectangle_margins = []
    fine_margins = []
    for slope, turn, (lower, upper) in zip(clocks, turns, BOXES[box], strict=True):
        phase = slope * ordinate - turn
        coordinate = strict_floor(phase * GRID)
        assert 0 <= coordinate < GRID, (index, window)
        cell.append(coordinate)
        rectangle_margins.extend((phase - arb(lower) / GRID, arb(upper) / GRID - phase))
        fine_margins.extend((phase - arb(coordinate) / GRID,
                             arb(coordinate + 1) / GRID - phase))
    fine_intervals = [margin_interval(margin) for margin in fine_margins]
    assert all(lower > 0 for lower, _ in fine_intervals), index
    return ordinate, {
        "index": index,
        "multiplicity": counts[1] - counts[0],
        "height_bracket_codes": [tick, tick + 1],
        "height_bracket_counts": counts,
        "abs_zeta_derivative_lower_ticks": derivative_lower,
        "fine_cell": cell,
        "rectangle_margin_intervals": [margin_interval(margin) for margin in rectangle_margins],
        "fine_cell_margin_intervals": fine_intervals,
    }, rectangle_margins


def score(rows, forecast_column):
    tally = Counter(dict.fromkeys(("TP", "FN", "FP", "TN"), 0))
    for row in rows:
        actual = row["actual_count"]
        predicted = row["predicted_counts"][forecast_column]
        tally["predicted_total"] += predicted
        tally["actual_total"] += actual
        tally["exact_count_windows"] += predicted == actual
        tally["absolute_count_error"] += abs(predicted - actual)
        tally["matched_with_multiplicity"] += min(predicted, actual)
        tally["overcount"] += max(predicted - actual, 0)
        tally["undercount"] += max(actual - predicted, 0)
        tally["TP"] += predicted > 0 and actual > 0
        tally["FN"] += predicted == 0 and actual > 0
        tally["FP"] += predicted > 0 and actual == 0
        tally["TN"] += predicted == 0 and actual == 0
    tally["binary_errors"] = tally["FN"] + tally["FP"]
    return dict(tally)


def reveal(forecast):
    clocks = shell_clocks()
    rows = []
    previous_right = height(BAND[0] * HEIGHT_SCALE)
    for number, committed in enumerate(forecast_rows(forecast), 1):
        window = committed[:3]
        codes = committed[3:7]
        guards = tuple(map(height, codes))
        check_guards(window, guards, clocks)
        a, b, c, d = guards
        assert previous_right < a, window
        previous_right = d

        n_a, n_b, n_c, n_d = counts = tuple(map(count_at, guards))
        assert n_a == n_b <= n_c == n_d, (window, counts)
        roots = []
        for index in range(n_b + 1, n_c + 1):
            ordinate, root, margins = check_zero(index, window, clocks)
            assert b < ordinate < c and all(margin > 0 for margin in margins), (window, index)
            roots.append(root)

        row = {
            "row": number,
            "id": window,
            "guard_codes": codes,
            "guard_counts": counts,
            "actual_count": n_c - n_b,
            "predicted_counts": committed[7:],
            "roots": roots,
        }
        if window == DISAGREEMENT:
            disagreement = row
            neighbors = []
            for index, guard, before in ((n_a, a, True), (n_d + 1, d, False)):
                ordinate, neighbor, margins = check_zero(index, window, clocks)
                gap = guard - ordinate if before else ordinate - guard
                assert gap > 0 and any(margin < 0 for margin in margins), (window, index)
                neighbor["gap_to_outer_guard_interval"] = margin_interval(gap)
                neighbors.append(neighbor)
            disagreement["outside_neighbors"] = neighbors
        rows.append(row)

    half, trained = score(rows, 0), score(rows, 1)
    return {
        "band": BAND,
        "forecast_commit": FORECAST_COMMIT,
        "forecast_tsv_sha256": TABLE_SHA,
        "windows": len(rows),
        "guard_count_evaluations": 4 * len(rows),
        "guard_denominator": HEIGHT_SCALE,
        "clock_grid_denominator": GRID,
        "margin_denominator": MARGIN_SCALE,
        "derivative_lower_denominator": DERIVATIVE_SCALE,
        "active_windows": sum(row["actual_count"] > 0 for row in rows),
        "rows": rows,
        "scores": {"1/2": half, "11/32": trained},
        "score_difference_11_32_minus_1_2": {
            key: trained[key] - half[key] for key in ("absolute_count_error", "binary_errors")
        },
        "disagreement": disagreement,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--forecast", type=Path, default=Path(__file__).with_name(FORECAST_NAME),
                        help="Markdown containing the frozen TSV from the public ZIP")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run without -O so certificate assertions execute")
    ctx.prec = 192
    ctx.threads = 1
    print(json.dumps(reveal(args.forecast), sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
