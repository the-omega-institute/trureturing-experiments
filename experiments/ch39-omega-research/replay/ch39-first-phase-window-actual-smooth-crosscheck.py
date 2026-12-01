"""严格复算规范三元组双倍周数窗的平滑首中与同号真实零点。"""

from functools import cache
from hashlib import sha256
from itertools import chain
import json
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, arb, ctx


PIN = "bd2cc3a88a0df870d7a70240f5ee332932c6fad3"
SOURCE = Path(__file__).with_name("ch39-first-actual-references-near-gauge-triple.py")
SOURCE_SHA = "6c324e69475cee2380e72130f31bac2b8288aac5bf3bc849df48f240ed893fe0"
if sha256(SOURCE.read_bytes()).hexdigest() != SOURCE_SHA:
    raise ValueError(f"真实首中证书与固定提交 {PIN} 不符")
actual_source = run_path(str(SOURCE))
phase_source = actual_source["upstream"]
floor_int = actual_source["floor_int"]
ceil_int = actual_source["ceil_int"]
enclose_ticks = actual_source["enclose_ticks"]
zero_count = actual_source["zero_count"]

WINDOWS = ((1000, 657482), (10000, 8950460), (100000, 191716669))
MIN_HEIGHT = 10
HEIGHT_CAP = 663_924_000
SLAB_SCALE = actual_source["HEIGHT_SCALE"]
MIDPOINT_SCALE = 2**40
HEIGHT_DECIMAL_SCALE = 10**9
PHASE_DECIMAL_SCALE = 10**12


def rs_level(height):
    """在 Re z = 1/4 上使用从正实轴连续延拓的 log Γ。"""
    pi = arb.pi()
    z = acb(arb(1) / 4, height / 2)
    theta_rs = z.lgamma().imag - height * pi.log() / 2
    return arb(3) / 2 + theta_rs / pi


def smooth_count(height):
    assert height >= MIN_HEIGHT
    level = rs_level(height)
    count = level.floor().unique_fmpz()
    if count is None or not level > arb(count):
        raise ArithmeticError(f"平滑端点的整数部分或离端点的严格性未定：{height}")
    return int(count)


def certify_branch():
    # Re ψ(a + iy) 随 y > 0 严格递增。这里只需认证锚点。
    start = arb(MIN_HEIGHT)
    derivative = (acb(arb(1) / 4, start / 2).digamma().real - arb.pi().log()) / 2
    assert derivative > 0 and smooth_count(start) == 0
    return enclose_ticks(derivative, PHASE_DECIMAL_SCALE)


@cache
def smooth_midpoint(ordinal):
    lo = MIN_HEIGHT * MIDPOINT_SCALE
    hi = HEIGHT_CAP * MIDPOINT_SCALE
    assert 0 < ordinal <= smooth_count(arb(HEIGHT_CAP))
    while hi - lo > 1:
        middle = (lo + hi) // 2
        if smooth_count(arb(middle) / MIDPOINT_SCALE) < ordinal:
            lo = middle
        else:
            hi = middle
    left, right = (arb(tick) / MIDPOINT_SCALE for tick in (lo, hi))
    assert smooth_count(left) == ordinal - 1 and smooth_count(right) == ordinal
    return left.union(right), [lo, hi]


@cache
def actual_zero(ordinal):
    zero = acb.zeta_zero(ordinal)
    assert zero.real == arb(1) / 2
    scale = 2**8
    lo, hi = enclose_ticks(zero.imag, scale)
    ticks = [lo - 1, hi + 1]
    left, right = (arb(tick) / scale for tick in ticks)
    assert left < zero.imag < right
    assert (zero_count(left), zero_count(right)) == (ordinal - 1, ordinal)
    return zero.imag, ticks


def phase_test(height, frequencies, center, tolerance):
    offsets = [frequency * height - target
               for frequency, target in zip(frequencies, center, strict=True)]
    windings = [floor_int(offset + arb(1) / 2) for offset in offsets]
    errors = [offset - winding for offset, winding in zip(offsets, windings, strict=True)]
    half = arb(1) / 2
    assert all(-half < error < half for error in errors)
    if all(abs(error) < tolerance for error in errors):
        hit = True
    elif any(abs(error) > tolerance for error in errors):
        hit = False
    else:
        raise ArithmeticError(f"相位区间与窗口边界相交：{height}")
    return {
        "height_e9": enclose_ticks(height, HEIGHT_DECIMAL_SCALE),
        "windings": windings,
        "root_residuals_e12": [enclose_ticks(error, PHASE_DECIMAL_SCALE) for error in errors],
        "hit": hit,
    }


def smooth_slabs(frequencies, center, tolerance):
    """按高度扫描投影筛出的连续窗，只输出已认证含中点的窗。"""
    nu1, nu2 = frequencies
    u, v = center
    ratio = nu2 / nu1
    assert all(tolerance < target < 1 - tolerance for target in center)
    assert nu1 > 0 and nu2 > 0
    slack = (1 + ratio) * tolerance
    last = ceil_int((nu1 * HEIGHT_CAP).upper())
    preceding_empty_slabs = 0
    previous_right_tick = MIN_HEIGHT * SLAB_SCALE
    for k in actual_source["candidate_windings"](last, ratio, u, v, tolerance):
        second = ratio * (k + u) - v
        ell_min = ceil_int((second - slack).lower())
        ell_max = floor_int((second + slack).upper())
        assert ell_max <= ell_min
        if ell_max < ell_min:
            continue
        ell = ell_min
        starts = [(k + u - tolerance) / nu1, (ell + v - tolerance) / nu2]
        ends = [(k + u + tolerance) / nu1, (ell + v + tolerance) / nu2]
        left = max(endpoint.lower() for endpoint in starts)
        right = min(endpoint.upper() for endpoint in ends)
        if left > right or left > HEIGHT_CAP:
            continue

        lo = floor_int(left * SLAB_SCALE) - 1
        hi = min(ceil_int(right * SLAB_SCALE) + 1, HEIGHT_CAP * SLAB_SCALE)
        assert previous_right_tick < lo < hi
        previous_right_tick = hi
        before, after = (smooth_count(arb(tick) / SLAB_SCALE) for tick in (lo, hi))
        if before == after:
            preceding_empty_slabs += 1
            continue

        inner_lo = ceil_int(max(endpoint.upper() for endpoint in starts) * SLAB_SCALE) + 1
        inner_hi = min(floor_int(min(endpoint.lower() for endpoint in ends) * SLAB_SCALE) - 1,
                       hi)
        assert lo < inner_lo < inner_hi <= hi and after == before + 1
        assert (smooth_count(arb(inner_lo) / SLAB_SCALE),
                smooth_count(arb(inner_hi) / SLAB_SCALE)) == (before, after)
        yield {
            "ordinal": after,
            "windings": [k, ell],
            "outer_height_ticks": [lo, hi],
            "inner_height_ticks": [inner_lo, inner_hi],
            "smooth_counts": [before, after],
            "preceding_empty_slabs": preceding_empty_slabs,
        }


def compare(ordinal, frequencies, center, tolerance):
    gamma, guards = actual_zero(ordinal)
    midpoint, midpoint_ticks = smooth_midpoint(ordinal)
    actual = phase_test(gamma, frequencies, center, tolerance)
    smooth = phase_test(midpoint, frequencies, center, tolerance)
    classifications = {
        (True, False): "missed_hit",
        (False, True): "false_hit",
        (True, True): "common_hit",
        (False, False): "common_miss",
    }
    difference = midpoint - gamma
    return {
        "ordinal": ordinal,
        "actual": actual,
        "actual_strip_guard_ticks": guards,
        "actual_strip_counts": [ordinal - 1, ordinal],
        "smooth": smooth,
        "smooth_midpoint_ticks": midpoint_ticks,
        "smooth_minus_actual_height_e9": enclose_ticks(difference, HEIGHT_DECIMAL_SCALE),
        "smooth_minus_actual_lifted_turns_e12": [
            enclose_ticks(frequency * difference, PHASE_DECIMAL_SCALE) for frequency in frequencies
        ],
        "classification_of_smooth": classifications[actual["hit"], smooth["hit"]],
    }


def common_search(candidates, local_limit, global_limit, frequencies, center, tolerance):
    """逐一检查平滑命中序号的真实零点，容许它落入任意绕行段。"""
    tested_ordinals = []
    first_common = None
    for candidate in candidates:
        ordinal = candidate["ordinal"]
        if ordinal > global_limit:
            break
        tested_ordinals.append(ordinal)
        actual = phase_test(actual_zero(ordinal)[0], frequencies, center, tolerance)
        if actual["hit"]:
            first_common = compare(ordinal, frequencies, center, tolerance)
            assert first_common["classification_of_smooth"] == "common_hit"
            break
    return {
        "larger_first_ordinal_inclusive": local_limit,
        "global_limit_inclusive": global_limit,
        "smooth_hit_ordinals_checked": tested_ordinals,
        "first_common": first_common,
        "common_through_larger_first": (
            first_common is not None and first_common["ordinal"] <= local_limit
        ),
        "excluded_through_inclusive": (global_limit if first_common is None
                                       else first_common["ordinal"] - 1),
    }


def main():
    if not __debug__:
        raise RuntimeError("请直接运行 Python，不使用 -O")
    if flint.__version__ != "0.9.0" or flint.__FLINT_VERSION__ != "3.6.0":
        raise RuntimeError("请使用 python-flint 0.9.0（FLINT 3.6.0）")
    ctx.prec = 160
    derivative = certify_branch()
    shell_angle = phase_source["theta"]
    frequencies = [(shell_angle(d) - shell_angle(244)) / arb.pi() for d in (724, 804)]
    center = [2 * value for value in phase_source["phase_boxes"]()]
    windows = []
    for denominator, actual_first in WINDOWS:
        tolerance = arb(1) / denominator
        slabs = smooth_slabs(frequencies, center, tolerance)
        first_smooth = next(slabs)
        windows.append((denominator, actual_first, tolerance, first_smooth, slabs))
    global_limit = max(max(actual_first, first_smooth["ordinal"])
                       for _, actual_first, _, first_smooth, _ in windows)
    count_at_cap = smooth_count(arb(HEIGHT_CAP))
    assert global_limit <= count_at_cap
    results = []
    for denominator, actual_first, tolerance, first_smooth, slabs in windows:
        smooth_ordinal = first_smooth["ordinal"]
        at_actual = compare(actual_first, frequencies, center, tolerance)
        at_smooth = compare(smooth_ordinal, frequencies, center, tolerance)
        assert at_actual["actual"]["hit"] and at_smooth["smooth"]["hit"]
        results.append({
            "tolerance_denominator": denominator,
            "first_actual_ordinal": actual_first,
            "first_smooth_slab": first_smooth,
            "comparison_at_actual_first": at_actual,
            "comparison_at_smooth_first": at_smooth,
            "common_search": common_search(
                chain((first_smooth,), slabs), max(actual_first, smooth_ordinal),
                global_limit, frequencies, center, tolerance,
            ),
        })
    result = {
        "public_source_commit": PIN,
        "actual_first_source_sha256": SOURCE_SHA,
        "precision_bits": ctx.prec,
        "smooth_start_height": MIN_HEIGHT,
        "theta_rs_derivative_at_start_e12": derivative,
        "height_cap": HEIGHT_CAP,
        "smooth_count_at_height_cap": count_at_cap,
        "slab_height_tick_denominator": SLAB_SCALE,
        "midpoint_tick_denominator": MIDPOINT_SCALE,
        "actual_strip_guard_tick_denominator": 2**8,
        "windows": results,
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
