"""复算旧目录的高度均方误差、截尾积分和一个固定 Gram 尺度位移的标签。"""

from bisect import bisect_right
from hashlib import sha256
import json
from os import fstat
from pathlib import Path
from runpy import run_path

from flint import arb

ROOT = Path(__file__).resolve().parent
TOTAL = 72152
SCALE = 2**80
CODE_WIDTH = 12
ACTUAL_DIGEST = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
SMOOTH_DIGEST = "188d2ef22545068bf946fdf5d1ac937e7901913a241235c0de4fb78e4c6aa201"


def actual_codes():
    size = TOTAL * CODE_WIDTH
    with (ROOT / "ch39-prime-two-zero-heights.u96be").open("rb") as source:
        assert fstat(source.fileno()).st_size == size
        data = source.read(size)
    assert len(data) == size and sha256(data).hexdigest() == ACTUAL_DIGEST
    return [
        int.from_bytes(data[offset:offset + CODE_WIDTH], "big")
        for offset in range(0, size, CODE_WIDTH)
    ]


def transport_squared(actual, smooth):
    # 在相邻端点之间用计数确定交叉编号，全程使用整数定点码。
    knots = sorted(set(actual + smooth))
    total = 0
    for left, right in zip(knots, knots[1:]):
        lo, hi = sorted((bisect_right(actual, left), bisect_right(smooth, left)))
        for g in smooth[lo:hi]:
            total += abs((right - g)**2 - (left - g)**2)
    return total


def error_mean(actual, heights):
    # 每个高度最多半码误差，两列相减最多一整码。
    errors = [abs(a - h) for a, h in zip(actual, heights)]
    center = sum(error**2 for error in errors)
    lower = sum(max(0, error - 1)**2 for error in errors)
    upper = sum((error + 1)**2 for error in errors)
    return center, arb(lower).union(arb(upper)) / (TOTAL * SCALE**2)


def gauge_counts(replay):
    metadata = replay["metadata"]
    digest = replay["bitmap_digest"]
    prior = metadata("ch39-decoded-catalog-gauge-first-hit-counts.md")
    comparison = metadata("ch39-catalog-smooth-gauge-comparison-results.md")
    result = comparison["result"]
    assert prior["total"] == comparison["total_indices"] == TOTAL
    assert comparison["unresolved"] == 0
    actual = set(prior["hit_indices"])
    actual_only = set(result["actual_only"])
    smooth_only = set(result["smooth_only"])
    assert actual_only <= actual and actual.isdisjoint(smooth_only)
    smooth = (actual - actual_only) | smooth_only
    assert digest(actual, TOTAL) == result["actual_bitmap_sha256"] == prior["bitmap_sha256"]
    assert digest(smooth, TOTAL) == result["smooth_bitmap_sha256"]
    assert len(actual ^ smooth) == 478

    # H_n=g_{max(1,n-1)}，第 1 枚沿用原标签。
    shifted = {n + 1 for n in smooth if n < TOTAL}
    if 1 in smooth:
        shifted.add(1)
    return {
        "actual_hits": len(actual),
        "smooth_hits": len(smooth),
        "shifted_hits": len(shifted),
        "actual_smooth_disagree": len(actual ^ smooth),
        "shifted_smooth_disagree": len(shifted ^ smooth),
        "shifted_actual_disagree": len(shifted ^ actual),
        "shifted_smooth_first_disagreement": min(shifted ^ smooth),
    }


def main():
    if not __debug__:
        raise SystemExit("请去掉 -O 以启用精确断言。")
    actual = actual_codes()
    assert actual == sorted(actual)
    comparison = run_path(str(ROOT / "ch39-catalog-smooth-gauge-comparison-count.py"))
    smooth, digest = comparison["smooth_catalog"]()
    assert len(smooth) == len(actual) == TOTAL and digest == SMOOTH_DIGEST
    cutoff = 56000 * SCALE
    assert actual[-1] + 1 < cutoff < smooth[-1] - 1
    assert smooth[-2] + 1 < cutoff

    center, baseline = error_mean(actual, smooth)
    assert transport_squared(actual, smooth) == center
    # 实际列有三重高度，比较不同截尾以及起点重合。
    a, b = [0, 1, 1, 1, 4, 5, 9], [0, 1, 3, 5, 6, 9, 13]
    for n in (1, 4, 6, 7):
        assert transport_squared(a[:n], b[:n]) == sum((x-y)**2 for x, y in zip(a[:n], b[:n]))
    _, shifted = error_mean(actual, [smooth[0]] + smooth[:-1])
    log_n = arb(TOTAL).log()
    leading = 2 * log_n.log() / log_n**2
    replay = run_path(str(ROOT / "ch39-actual-smooth-gauge-disagreement-rate.py"))
    result = {
        "total": TOTAL,
        "smooth_mse": baseline.str(17),
        "smooth_rms": baseline.sqrt().str(17),
        "leading": leading.str(17),
        "smooth_over_leading": (baseline / leading).str(17),
        "shifted_mse": shifted.str(17),
        "shifted_over_leading": (shifted / leading).str(17),
        "transport_matches_exact_fixed_point_sum": True,
        "gauge": gauge_counts(replay),
    }
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
