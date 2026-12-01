"""Replay the closed-window forecasts from geometry and log Gamma."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx


GRID = 32768
SLOPE_SCALE = 1 << 96
HEIGHT_SCALE = 1 << 64
SLOPE_FLOORS = (5196497859748491246312295324, 5898555020299856066413017401)
TRAINING = (60000, 1 << 20)
TARGET = (1 << 20, 1 << 21)
PHASES = (Fraction(1, 2), Fraction(11, 32))
COVER_SHA = "538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be"
CLOCK_SHA = "042d619bc24cc07727756518cf29100a706548261320c33f3bdaf49f6e0fc42e"
AUDIT_SHA = "a82c92de76149a400858a9e3accc1590b00f2b50ad0ad0471e0278648081ffe8"
RECTANGLES = (
    (7677, 7683, 7165, 7171),
    (8796, 8804, 24220, 24228),
    (9053, 9059, 24861, 24867),
    (23709, 23715, 7901, 7907),
    (23964, 23972, 8540, 8548),
    (25085, 25091, 25597, 25603),
)
ACTIVE_TRAINING = {
    (3, 4459, 5062): 89706,
    (0, 35669, 40488): 897428,
    (3, 43585, 49474): 1117804,
    (3, 59077, 67059): 1558711,
}


def checked_bytes(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected SHA-256 for {path}")
    return data


def check_cover(path):
    final = json.loads(checked_bytes(path, COVER_SHA).splitlines()[-1])
    cover = final["cover"]
    assert cover["fine_size"] == GRID
    assert all(index != 3 for _, _, index in cover["whole"])
    recorded = [(u, v) for u, lo, hi, index in cover["fine_rows"] if index == 3
                for v in range(lo, hi)]
    rectangular = [(u, v) for u0, u1, v0, v1 in RECTANGLES
                   for u in range(u0, u1) for v in range(v0, v1)]
    assert len(set(recorded)) == len(recorded) == final["fine_counts"]["3"] == 272
    assert sorted(rectangular) == sorted(recorded)


def check_slopes(replay_dir):
    path = replay_dir / "ch39-integer-only-joint-box-clock.py"
    checked_bytes(path, CLOCK_SHA)
    clock = run_path(str(path))
    mul = clock["mul"]
    conjugate = clock["conjugate"]
    power = clock["power"]
    source_phase = clock["source_phase"]

    primitive = clock["ZERO"], clock["ONE"]
    for _ in range(94):
        primitive = clock["positive_half_angle"](primitive)
    origin = conjugate(source_phase(244))
    for chord, floor in zip((724, 804), SLOPE_FLOORS, strict=True):
        phase = mul(source_phase(chord), origin)
        assert phase[0].lo > 0 and phase[1].lo > 0
        assert 0 < floor < floor + 1 < SLOPE_SCALE // 4
        assert mul(phase, conjugate(power(primitive, floor)))[1].lo > 0
        assert mul(phase, conjugate(power(primitive, floor + 1)))[1].hi < 0


def ceil_div(numerator, denominator):
    return -(-numerator // denominator)


def height_bounds(grid_code, floor):
    """Strict outside bounds for grid_code / (GRID * true_slope)."""
    numerator = grid_code * SLOPE_SCALE
    return (Fraction(numerator, GRID * (floor + 1)),
            Fraction(numerator, GRID * floor))


def windows(band):
    start, stop = band
    first, second = SLOPE_FLOORS
    rows = []
    for box, (u0, u1, v0, v1) in enumerate(RECTANGLES):
        turn_min = ceil_div(start * first * GRID - u1 * SLOPE_SCALE,
                            GRID * SLOPE_SCALE)
        turn_max = (stop * (first + 1) * GRID - u0 * SLOPE_SCALE) // (GRID * SLOPE_SCALE)
        for k in range(turn_min, turn_max + 1):
            first_lo, first_hi = GRID * k + u0, GRID * k + u1
            # Bound the second coordinate using both bounds on slope2 / slope1.
            other_min = ceil_div(second * first_lo - v1 * (first + 1),
                                 GRID * (first + 1))
            other_max = ((second + 1) * first_hi - v0 * first) // (GRID * first)
            for l in range(other_min, other_max + 1):
                starts = zip(height_bounds(first_lo, first),
                             height_bounds(GRID * l + v0, second), strict=True)
                stops = zip(height_bounds(first_hi, first),
                            height_bounds(GRID * l + v1, second), strict=True)
                entry = tuple(max(bounds) for bounds in starts)
                exit_ = tuple(min(bounds) for bounds in stops)
                left = tuple(max(Fraction(start), bound) for bound in entry)
                right = tuple(min(Fraction(stop), bound) for bound in exit_)
                if left[0] > right[1]:
                    continue
                window_id = box, k, l
                is_point = left[0] == left[1] == right[0] == right[1]
                if left[1] >= right[0] and not is_point:
                    raise ArithmeticError(f"Unresolved closed-window overlap {window_id}")
                clipped = (left == (start, start), right == (stop, stop))
                rows.append((window_id, left, right, clipped))
    rows.sort(key=lambda row: row[1][0])
    assert all(a[2][1] < b[1][0] for a, b in pairwise(rows))
    return rows


def guard_codes(bounds):
    lower, upper = (bound * HEIGHT_SCALE for bound in bounds)
    return (lower.numerator // lower.denominator - 1,
            ceil_div(upper.numerator, upper.denominator) + 1)


def real(value):
    return arb(value.numerator) / value.denominator


def smooth(bounds, pi, log_pi):
    height = real(bounds[0]).union(real(bounds[1]))
    y = height / 2
    return 1 + (acb(arb(1) / 4, y).lgamma().imag - y * log_pi) / pi


def strict_floor(value):
    integer = value.floor().unique_fmpz()
    if integer is None or not (integer < value < integer + 1):
        raise ArithmeticError(f"Unresolved smooth endpoint away from an integer: {value}")
    return int(integer)


def prediction(smooth_left, smooth_right, phase):
    shift = real(phase)
    count = strict_floor(smooth_right + shift) - strict_floor(smooth_left + shift)
    assert count >= 0
    return count


def check_training_audit(path, geometries):
    audit = json.loads(checked_bytes(path, AUDIT_SHA))
    assert tuple(audit["T"]) == TRAINING and audit["scale"] == HEIGHT_SCALE
    assert audit["visits"] == len(audit["rows"]) == len(geometries) == 177
    active = {}
    for (window_id, left, right, _), row in zip(geometries, audit["rows"], strict=True):
        assert (row["box"], *row["turns"]) == window_id
        lo, hi, end_lo, end_hi = (Fraction(code, HEIGHT_SCALE) for code in row["guard_codes"])
        assert lo < left[0] <= left[1] < hi < end_lo < right[0] <= right[1] < end_hi
        count = row["N_through"] - row["N_before"]
        assert count in (0, 1)
        if count:
            active[window_id] = row["N_through"]
    assert active == ACTIVE_TRAINING and len(audit["hits"]) == len(active)


def training_report(pi, log_pi, audit_path):
    geometries = windows(TRAINING)
    if audit_path is not None:
        check_training_audit(audit_path, geometries)
    values = [(window_id, smooth(left, pi, log_pi), smooth(right, pi, log_pi))
              for window_id, left, right, _ in geometries]
    assert len(values) == 177
    arcs = []
    for window_id, left, right in values:
        if window_id in ACTIVE_TRAINING:
            assert strict_floor(left) == strict_floor(right)
            threshold = strict_floor(left) + 1
            lower, upper = threshold - right, threshold - left
            assert 0 < lower < upper < 1
            arcs.append((lower, upper, ACTIVE_TRAINING[window_id]))
    assert len(arcs) == 4
    arcs.sort(key=lambda arc: arc[0].mid())
    assert all(a[1] < b[0] for a, b in pairwise(arcs))

    dyadic = [Fraction(numerator, denominator)
              for denominator in (1, 2, 4, 8, 16, 32)
              for numerator in range(denominator)]
    scores = {}
    for phase in dict.fromkeys(dyadic):
        score = Counter()
        hits = []
        for window_id, left, right in values:
            count = prediction(left, right, phase)
            assert count in (0, 1)
            actual = window_id in ACTIVE_TRAINING
            score[("FN", "TP")[count] if actual else ("TN", "FP")[count]] += 1
            if actual and count:
                hits.append(ACTIVE_TRAINING[window_id])
        scores[phase] = {"TN": score["TN"], "FP": score["FP"],
                         "FN": score["FN"], "TP": score["TP"], "hit_labels": hits}
    optimal = sorted((phase for phase, score in scores.items() if score["FN"] + score["FP"] == 3),
                     key=lambda phase: (phase.denominator, phase.numerator))
    assert optimal and optimal[0] == PHASES[1]
    return {
        "windows": len(geometries), "active": len(arcs), "minimum_binary_errors": len(arcs) - 1,
        "active_phase_arcs": [[index, lower.str(18), upper.str(18)]
                              for lower, upper, index in arcs],
        "optimal_dyadics_through_denominator_32": [str(phase) for phase in optimal],
        **{str(phase): scores[phase] for phase in PHASES},
    }


def forecast(pi, log_pi):
    geometries = windows(TARGET)
    table = ["box\tturn_1\tturn_2\tleft_lo\tleft_hi\tright_lo\tright_hi\tcount_1_2\tcount_11_32\n"]
    positive = {str(phase): [] for phase in PHASES}
    for window_id, left, right, _ in geometries:
        smooth_left, smooth_right = (smooth(bound, pi, log_pi) for bound in (left, right))
        counts = [prediction(smooth_left, smooth_right, phase) for phase in PHASES]
        for phase, count in zip(PHASES, counts, strict=True):
            if count:
                positive[str(phase)].append({"id": list(window_id), "count": count})
        row = (*window_id, *guard_codes(left), *guard_codes(right), *counts)
        table.append("\t".join(map(str, row)) + "\n")
    raw = "".join(table).encode("ascii")
    summary = {
        "band": TARGET, "windows": len(geometries),
        "windows_by_box": dict(sorted(Counter(row[0][0] for row in geometries).items())),
        "clipped_left": sum(row[3][0] for row in geometries),
        "clipped_right": sum(row[3][1] for row in geometries),
        "point_windows": sum(left[0] == right[1] for _, left, right, _ in geometries),
        "max_guard_span_ticks": max(guard_codes(right)[1] - guard_codes(left)[0]
                                    for _, left, right, _ in geometries),
        "height_guard_denominator": HEIGHT_SCALE,
        "table_sha256": sha256(raw).hexdigest(), "positive": positive,
    }
    return raw, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay-dir", type=Path, default=Path(__file__).resolve().parent,
                        help="public replay directory with the pinned shell clock script")
    parser.add_argument("--cover-output", type=Path, help="cross-check the frozen public cover JSONL")
    parser.add_argument("--training-audit", type=Path, help="cross-check the pinned training audit JSON")
    parser.add_argument("--table", action="store_true", help="emit canonical ASCII TSV instead of JSON")
    args = parser.parse_args()
    if args.table and args.training_audit is not None:
        parser.error("--training-audit verifies labels in the JSON report")
    if not __debug__:
        parser.error("run without -O so certificate assertions execute")

    ctx.prec = 192
    ctx.threads = 1
    pi = arb.pi()
    log_pi = pi.log()
    # The real-part digamma series increases along 1/4 + i*y for y > 0.
    assert acb(arb(1) / 4, arb(TRAINING[0]) / 2).digamma().real > log_pi

    check_slopes(args.replay_dir)
    if args.cover_output is not None:
        check_cover(args.cover_output)
    raw, summary = forecast(pi, log_pi)
    if args.table:
        sys.stdout.buffer.write(raw)
    else:
        summary["training"] = training_report(pi, log_pi, args.training_audit)
        print(json.dumps(summary, indent=2, ensure_ascii=True))


if __name__ == "__main__":
    main()
