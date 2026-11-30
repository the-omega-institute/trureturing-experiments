"""用有理端点核对有序计数传输恒等式，并复核封存原规范窗分歧。"""

import json
import re
from bisect import bisect_right
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def crossing_moment(actual, smooth, order):
    # 每段内部的计数恒定。实际计数和平滑计数之间的所有编号恰被这段穿过。
    assert actual == sorted(actual) and smooth == sorted(smooth)
    assert len(actual) == len(smooth)
    knots = sorted(set(actual + smooth))
    result = 0
    for left, right in zip(knots, knots[1:]):
        center = (left + right) / 2
        lo, hi = sorted((bisect_right(actual, center), bisect_right(smooth, center)))
        for i in range(lo, hi):
            a = abs(left - smooth[i]) ** order
            b = abs(right - smooth[i]) ** order
            result += abs(a - b)
    direct = sum(abs(t - g) ** order for t, g in zip(actual, smooth))
    assert result == direct
    return result


def verify_transport():
    actual = list(map(Q, (0, 1, 1, 1, 4, 5, 9)))
    smooth = [Q(x, 2) for x in (0, 1, 3, 5, 6, 9, 13)]
    for n in (1, 4, 6, 7):
        for order in (1, 2, 4, 6):
            crossing_moment(actual[:n], smooth[:n], order)
    print("含三重高度、同一端点与四种截尾的一维传输恒等式通过")


def verify_kernel():
    for m in (2, 7, 31):
        coefficients = [Q(m - abs(j), m*m) for j in range(1-m, m)]
        assert sum(coefficients) == 1 and coefficients[m-1] == Q(1, m)
        assert all(value > 0 for value in coefficients)
        assert sum(a*b for a in coefficients for b in coefficients) == 1
    print("归一化 Fejér 权的质量与二维常数项通过")


def metadata(name):
    report = (ROOT / name).read_text()
    block = re.search(r"^`{3}json\n(.*?)\n`{3}$", report, re.M | re.S)
    return json.loads(block.group(1))


def bitmap_digest(rows, total):
    mask = bytearray((total + 7) // 8)
    for row in rows:
        assert 1 <= row <= total
        mask[(row-1)//8] |= 1 << (7-(row-1)%8)
    return sha256(mask).hexdigest()


def verify_catalog():
    actual_source = metadata("ch39-decoded-catalog-gauge-first-hit-counts.md")
    comparison = metadata("ch39-catalog-smooth-gauge-comparison-results.md")
    total = comparison["total_indices"]
    assert total == actual_source["total"] == 72152 and comparison["unresolved"] == 0
    actual = set(actual_source["hit_indices"])
    result = comparison["result"]
    actual_only, smooth_only = set(result["actual_only"]), set(result["smooth_only"])
    assert actual_only <= actual and actual.isdisjoint(smooth_only)
    smooth = (actual - actual_only) | smooth_only
    assert bitmap_digest(actual, total) == result["actual_bitmap_sha256"] == actual_source["bitmap_sha256"]
    assert bitmap_digest(smooth, total) == result["smooth_bitmap_sha256"]
    assert [len(actual & smooth), len(actual_only), len(smooth_only), total - len(actual | smooth)] == [
        322, 240, 238, 71352
    ]
    switches = sorted(actual ^ smooth)
    assert len(switches) == 478 and switches[0] == 236
    print("同编号分歧", len(switches), "/", total, "，比例", Q(len(switches), total), "，首次", switches[0])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("请去掉 -O 以启用精确断言。")
    verify_transport()
    verify_kernel()
    verify_catalog()
