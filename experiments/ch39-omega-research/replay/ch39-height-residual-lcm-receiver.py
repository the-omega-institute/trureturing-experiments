"""固定同号高度，球包围线性、二阶与全位移的整数接收结果。"""

from bisect import bisect_right
from contextlib import redirect_stdout
import json
from math import lcm
from pathlib import Path
from runpy import run_path
import sys

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
CUTOFFS = (512, 1024, 2048, 8192, 32768, 56000)
MODES = ("linear", "quadratic", "full")
M_MAX = 64
DIGITS = 10**6


def catalogs():
    variance = run_path(str(ROOT / "ch39-gram-scale-height-variance.py"))
    actual = variance["actual_codes"]()
    with redirect_stdout(sys.stderr):
        comparison = run_path(str(ROOT / "ch39-catalog-smooth-gauge-comparison-count.py"))
        smooth, digest = comparison["smooth_catalog"]()
    scale = variance["SCALE"]
    assert len(actual) == len(smooth) == variance["TOTAL"]
    assert digest == variance["SMOOTH_DIGEST"]
    assert actual == sorted(actual) and smooth == sorted(smooth)
    # 复用旧目录的最近 2^-80 定点码证书，每列的真值误差至多半码。
    radius = arb(1) / (2 * scale)
    actual_balls = [arb(code) / scale + arb(0, radius) for code in actual]
    smooth_balls = [arb(code) / scale + arb(0, radius) for code in smooth]
    counts = {}
    for cutoff in CUTOFFS:
        n = bisect_right(actual, cutoff * scale)
        assert actual_balls[n-1] < cutoff
        if n < len(actual):
            assert actual_balls[n] > cutoff
        counts[cutoff] = n
    assert counts[56000] == variance["TOTAL"]
    assert smooth_balls[-2] < 56000 < smooth_balls[-1]
    return actual_balls, smooth_balls, counts


def receive(m, actual, smooth, counts):
    """仅用预置整数 m、双高度列及各 T；所有对照共享同一编号。"""
    assert m >= 2 and len(actual) == len(smooth)
    frequency = arb(m).log()
    normalizer = 2 * arb.pi() * arb(m).sqrt()
    linear = correction = full = arb(0)
    result = {}
    start = 0
    for cutoff, stop in counts.items():
        for n in range(start, stop):
            g, gamma = smooth[n], actual[n]
            displacement = (gamma - g) * frequency
            sine, cosine = (g * frequency).sin_cos()
            linear += displacement * sine
            correction += displacement**2 * cosine / 2
            full += cosine - (gamma * frequency).cos()
        factor = normalizer / cutoff
        result[cutoff] = tuple((factor * value).exp()
                               for value in (linear, linear + correction, full))
        start = stop
    return result


def decode(value):
    candidate = (value + arb(1)/2).floor().unique_fmpz()
    if candidate is None:
        return None, None
    integer = int(candidate)
    margin = arb(1)/2 - abs(value - integer)
    if not margin > 0:
        return None, None
    # 下界按百万分之一向下截断，有严格的球比较作保证。
    lower = int((margin.lower() * DIGITS).floor().lower().unique_fmpz())
    assert margin >= arb(lower) / DIGITS
    return integer, lower


def truth_table():
    """接收全部完成后才用整数 lcm 计算验收标签。"""
    previous = 1
    truth = {}
    for m in range(2, M_MAX + 1):
        current = lcm(previous, m)
        truth[m] = current // previous
        previous = current
    return truth


def upper_error(value, target):
    bound = abs(value-target).upper()
    upper = int((bound * DIGITS).ceil().upper().unique_fmpz())
    assert abs(value-target) <= arb(upper) / DIGITS
    return upper


def main():
    if not __debug__:
        raise SystemExit("请去掉 -O 以启用严格包围断言。")
    ctx.prec = 192
    ctx.threads = 1
    actual, smooth, counts = catalogs()
    # 一次计算所有接收结果，不接触算术答案。
    received = {}
    for m in range(2, M_MAX + 1):
        received[m] = receive(m, actual, smooth, counts)

    truth = truth_table()
    rows = {}
    summaries = {}
    for cutoff in CUTOFFS:
        summary = {}
        for index, mode in enumerate(MODES):
            wrong = {}
            unresolved = []
            prefix = 1
            margins = []
            errors = []
            for m in range(2, M_MAX+1):
                value = received[m][cutoff][index]
                decoded, margin = decode(value)
                rows.setdefault(m, {}).setdefault(cutoff, {})[mode] = {
                    "decoded": decoded,
                    "exp_ball": value.str(22),
                }
                errors.append(upper_error(value, truth[m]))
                if decoded is None:
                    unresolved.append(m)
                else:
                    margins.append(margin)
                    if decoded != truth[m]:
                        wrong[m] = decoded
                    elif prefix == m-1:
                        prefix = m
            summary[mode] = {
                "correct": M_MAX-1-len(wrong)-len(unresolved),
                "wrong": wrong,
                "unresolved": unresolved,
                "prefix_end": prefix,
                "minimum_rounding_margin_lower_millionths": min(margins, default=None),
                "maximum_absolute_exp_error_upper_millionths": max(errors),
            }
        summaries[cutoff] = summary
    print(json.dumps({"counts": counts, "truth": truth, "rows": rows,
                      "summaries": summaries}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
