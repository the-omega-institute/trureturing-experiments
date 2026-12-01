"""用固定多项式窗与平坦窗盲读同编号高度残差的 LCM 跳比。"""

import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
BASELINE = "1eb55725"
CUTOFFS = (512, 1024, 2048, 8192, 32768, 56000)
MODES = ("linear", "quadratic", "full")
WINDOWS = ("tapered", "flat")
CHANNELS = range(2, 65)


def window_jet(height, cutoff):
    """返回零延拓窗及其对高度的一、二阶导数。"""
    assert height > 0
    if height > cutoff:
        zero = arb(0)
        return zero, zero, zero
    assert height < cutoff
    u = height / cutoff
    v = u * (1 - u)
    return 30 * v**2, 60 * v * (1 - 2*u) / cutoff, 60 * (1 - 6*v) / cutoff**2


def cutoff_input(actual, smooth, count, cutoff):
    smooth_count = 0
    for g in smooth:
        if g < cutoff:
            smooth_count += 1
        else:
            assert g > cutoff
    pairs = []
    for gamma, g in zip(actual[:count], smooth[:count], strict=True):
        assert gamma < cutoff
        weight, derivative, curvature = window_jet(g, cutoff)
        actual_weight, _, _ = window_jet(gamma, cutoff)
        shift = gamma - g
        pairs.append((gamma, g, shift, weight, shift * derivative,
                      shift**2 * curvature / 2, actual_weight))
    crossing = {
        "gamma_inside_g_outside": list(range(smooth_count + 1, count + 1)),
        "g_inside_gamma_outside": list(range(count + 1, smooth_count + 1)),
    }
    return pairs, crossing


def receive(frequency, factor, pairs):
    """直接计算两窗的全部三阶次，未使用任何跳比标签。"""
    flat_linear = flat_correction = flat_full = arb(0)
    tapered_linear = tapered_correction = tapered_full = arb(0)
    for gamma, g, shift, weight, window_linear, window_quadratic, actual_weight in pairs:
        sine, cosine = (g * frequency).sin_cos()
        actual_cosine = (gamma * frequency).cos()
        phase_shift = shift * frequency
        phase_linear = phase_shift * sine
        phase_quadratic = phase_shift**2 * cosine / 2
        flat_linear += phase_linear
        flat_correction += phase_quadratic
        flat_full += cosine - actual_cosine

        tapered_linear += weight * phase_linear - window_linear * cosine
        tapered_correction += (weight * phase_quadratic + window_linear * phase_linear
                               - window_quadratic * cosine)
        tapered_full += weight * cosine - actual_weight * actual_cosine
    sums = (
        (tapered_linear, tapered_linear + tapered_correction, tapered_full),
        (flat_linear, flat_linear + flat_correction, flat_full),
    )
    return [tuple((factor * value).exp() for value in readings) for readings in sums]


def summarize(rows):
    wrong = {m: row["decoded"] for m, row in rows.items()
             if row["decoded"] is not None and row["decoded"] != row["truth"]}
    unresolved = [m for m, row in rows.items() if row["decoded"] is None]
    prefix_end = min([CHANNELS.stop, *wrong, *unresolved]) - 1
    margins = {m: row["rounding_margin_lower_millionths"] for m, row in rows.items()
               if row["decoded"] is not None}
    errors = {m: row["absolute_exp_error_upper_millionths"] for m, row in rows.items()}
    min_margin = min(margins.values(), default=None)
    max_error = max(errors.values())
    return {
        "correct": len(rows) - len(wrong) - len(unresolved),
        "wrong": wrong,
        "unresolved": unresolved,
        "prefix_end": prefix_end,
        "minimum_rounding_margin_lower_millionths": min_margin,
        "minimum_rounding_margin_channels": [m for m in margins if margins[m] == min_margin],
        "maximum_absolute_exp_error_upper_millionths": max_error,
        "maximum_absolute_exp_error_channels": [m for m in errors if errors[m] == max_error],
    }


def main():
    if not __debug__:
        raise SystemExit("请去掉 -O 以启用严格包围断言。")
    ctx.prec = 192
    ctx.threads = 1
    baseline = run_path(str(ROOT / "ch39-height-residual-lcm-receiver.py"))
    assert CUTOFFS == baseline["CUTOFFS"] and MODES == baseline["MODES"]
    assert baseline["DIGITS"] == 10**6 and CHANNELS.stop - 1 == baseline["M_MAX"]
    actual, smooth, counts = baseline["catalogs"]()
    tau = 2 * arb.pi()
    frequencies = {m: arb(m).log() for m in CHANNELS}
    normalizers = {m: tau * arb(m).sqrt() for m in CHANNELS}
    decode = baseline["decode"]
    rows, exp_balls, crossings = {}, {}, {}
    for cutoff in CUTOFFS:
        pairs, crossings[cutoff] = cutoff_input(actual, smooth, counts[cutoff], cutoff)
        exp_balls[cutoff] = {window: {mode: {} for mode in MODES} for window in WINDOWS}
        rows[cutoff] = {window: {mode: {} for mode in MODES} for window in WINDOWS}
        for m in CHANNELS:
            by_window = receive(frequencies[m], normalizers[m] / cutoff, pairs)
            for window, readings in zip(WINDOWS, by_window, strict=True):
                for mode, value in zip(MODES, readings, strict=True):
                    integer, margin = decode(value)
                    exp_balls[cutoff][window][mode][m] = value
                    rows[cutoff][window][mode][m] = {
                        "decoded": integer,
                        "rounding_margin_lower_millionths": margin,
                        "exp_ball": value.str(26),
                    }
        del pairs

    # 所有球与舍入决定已固定，此后才用整数 lcm 计算验收标签。
    truth = baseline["truth_table"]()
    upper_error = baseline["upper_error"]
    summaries = {}
    for cutoff in CUTOFFS:
        summaries[cutoff] = {}
        for window in WINDOWS:
            summaries[cutoff][window] = {}
            for mode in MODES:
                by_channel = rows[cutoff][window][mode]
                for m, row in by_channel.items():
                    error = upper_error(exp_balls[cutoff][window][mode][m], truth[m])
                    row.update(truth=truth[m], absolute_exp_error_upper_millionths=error,
                               truth_margin_lower_millionths=500_000 - error)
                summaries[cutoff][window][mode] = summarize(by_channel)
    print(json.dumps({"baseline": BASELINE, "counts": counts, "crossings": crossings,
                      "summaries": summaries, "rows": rows}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
