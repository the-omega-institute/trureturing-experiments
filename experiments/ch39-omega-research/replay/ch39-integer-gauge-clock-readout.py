"""从三角代数数、封存的整数高度与标签，纯整数重放三种最省位宽的规范根读表。"""

import json
import re
from fractions import Fraction
from hashlib import sha256
from itertools import groupby
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
PREC = 96
UNIT = 1 << PREC
HEIGHT_SCALE = 1 << 80
SLOPE_FLOORS = (15589493579245473738936885973, 17695665060899568199239052204)
FORMATS = ((3, 22), (17, 8), (24, 1))


def verify_slopes():
    ring = run_path(str(ROOT / "ch39-integer-only-joint-box-clock.py"))
    primitive = (ring["ZERO"], ring["ONE"])
    for _ in range(PREC - 2):
        primitive = ring["positive_half_angle"](primitive)
    for d, lo in zip((724, 804), SLOPE_FLOORS):
        step = ring["mul"](ring["source_phase"](d), ring["conjugate"](ring["source_phase"](244)))
        clock = ring["power"](step, 3)
        assert clock[0].lo > 0 and clock[1].lo > 0
        assert 0 < lo < lo + 1 < UNIT // 4
        crosses = []
        for endpoint in (lo, lo + 1):
            point = ring["power"](primitive, endpoint)
            assert point[0].lo > 0 and point[1].lo > 0
            crosses.append(ring["mul"](clock, ring["conjugate"](point))[1])
        assert crosses[0].lo > 0 and crosses[1].hi < 0


def read_inputs():
    raw = (ROOT / "ch39-prime-two-zero-heights.u96be").read_bytes()
    assert sha256(raw).hexdigest() == "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
    assert len(raw) == 12 * 72152
    codes = [int.from_bytes(raw[i:i+12], "big") for i in range(0, len(raw), 12)]
    assert 0 < codes[0] and codes[-1] < 56000 * HEIGHT_SCALE
    assert all(a < b for a, b in zip(codes, codes[1:]))
    report = (ROOT / "ch39-decoded-catalog-gauge-first-hit-counts.md").read_text()
    block = re.search(r"^`{3}json\n(.*?)\n`{3}$", report, re.M | re.S)
    data = json.loads(block.group(1))
    labels = [False] * len(codes)
    mask = bytearray(len(codes) // 8)
    for i in data["hit_indices"]:
        assert 1 <= i <= len(codes) and not labels[i - 1]
        labels[i - 1] = True
        mask[(i - 1) // 8] |= 1 << (7 - (i - 1) % 8)
    assert sum(labels) == 562 and data["unresolved"] == 0
    assert sha256(mask).hexdigest() == "922b4b7a8d5609fca0ca6b47e501f5e5cf36d4e235554f1933c29c3271dae7d4"
    return codes, labels


def true_floors(codes, slope, bits):
    denominator = (2 * HEIGHT_SCALE * UNIT) >> bits
    result = []
    for q in codes:
        cell, rem = divmod(slope * (2*q - 1), denominator)
        assert rem > 0 and (slope + 1) * (2*q + 1) < (cell + 1) * denominator
        result.append(cell)
    return result


def tolerance(codes, floors, bits, slope):
    # J/H 与 (J+1)/H 的极值用交叉相乘求，公共因子 2^(80-bits) 最后补回。
    lower = upper = 0
    for i, (q, cell) in enumerate(zip(codes, floors)):
        if cell * codes[lower] > floors[lower] * q:
            lower = i
        if (cell + 1) * codes[upper] < (floors[upper] + 1) * q:
            upper = i
    factor = HEIGHT_SCALE >> bits
    low = Fraction(factor * floors[lower], codes[lower])
    high = Fraction(factor * (floors[upper] + 1), codes[upper])
    margins = Fraction(slope, UNIT) - low, high - Fraction(slope + 1, UNIT)
    assert min(margins) > 0
    k = 0
    while Fraction(1, 2 << k) >= min(margins):
        k += 1
    return lower + 1, upper + 1, k


def rounded(slope, k):
    step = UNIT >> k
    lo = (2*slope + step) // (2*step)
    hi = (2*(slope + 1) + step) // (2*step)
    assert lo == hi
    return lo


def test_precision(k, codes, labels, widths, grid, lookup, full=False):
    p, t = (rounded(slope, k) for slope in SLOPE_FLOORS)
    r, s = widths
    first_grid = first_label = None
    wrong_cells = absent = opposite = 0
    for i, q in enumerate(codes):
        x = ((q * p) >> (80 + k - r)) & ((1 << r) - 1)
        y = ((q * t) >> (80 + k - s)) & ((1 << s) - 1)
        key = (x, y)
        if key == grid[i]:
            continue
        if first_grid is None:
            first_grid = (i + 1, grid[i], key)
        wrong_cells += 1
        value = lookup.get(key)
        if value != labels[i]:
            if value is None:
                absent += 1
            else:
                opposite += 1
            if first_label is None:
                first_label = (i + 1, grid[i], key, "空格" if value is None else "异标签")
            if not full:
                break
    return first_grid, first_label, (wrong_cells, absent, opposite)


def groups(values):
    result = []
    for witness, items in groupby(values, key=lambda row: row[1]):
        rows = list(items)
        result.append((rows[0][0], rows[-1][0], witness))
    return result


def analyze(widths, codes, labels):
    axes = [true_floors(codes, slope, bits) for slope, bits in zip(SLOPE_FLOORS, widths)]
    bounds = [tolerance(codes, floors, bits, slope) for floors, bits, slope in zip(axes, widths, SLOPE_FLOORS)]
    r, s = widths
    grid = [(x % (1 << r), y % (1 << s)) for x, y in zip(*axes)]
    reference = {
        (3, 22): "1c0975675ca9de7248c70bfb6e490bc31660fb9cbb014e759b591f2b839bb388",
        (17, 8): "38519ec4e4d42688a0a749a0856050f13e53c2b3730d13847b7bdfd8ef0b9803",
        (24, 1): "d7f08a2284bb9e29d895c50d13678e311ed3ab97febb05a711de3be9b9b1d58d",
    }
    packed = b"".join(((x << s) | y).to_bytes(4, "big") for x, y in grid)
    assert sha256(packed).hexdigest() == reference[widths]
    lookup = dict(zip(grid, labels))
    assert all(lookup[key] == label for key, label in zip(grid, labels))
    safe = max(row[2] for row in bounds)
    trials = [test_precision(k, codes, labels, widths, grid, lookup) for k in range(safe + 1)]
    minima = [next(k for k, trial in enumerate(trials) if trial[col] is None) for col in (0, 1)]
    print("位宽", widths, "逐轴下界行、上界行、统一充分 k", bounds, "格号与标签最小 k", minima)
    expected = {(3, 22): (47, 54, ()), (17, 8): (44, 50, (46,)),
                (24, 1): (53, 58, (55, 56))}
    first, last, holes = expected[widths]
    assert minima == [first, first] and safe == last
    for col, least in enumerate(minima):
        numbers = [(k, trials[k][col][0]) for k in range(least)]
        passes = [k for k in range(least, safe + 1) if trials[k][col] is None]
        assert passes == [k for k in range(first, safe + 1) if k not in holes]
        print("判据", col, "逐 k 反例行（含端点）", groups(numbers), "至统一充分界的通过 k", passes)
    for k in sorted({first - 1, first, *holes}):
        trial = test_precision(k, codes, labels, widths, grid, lookup, full=True)
        print("k、分子、首错格与首错标签、错格/空格/异标签行数", k,
              tuple(rounded(slope, k) for slope in SLOPE_FLOORS), trial)


def main():
    if not __debug__:
        raise SystemExit("请去掉 -O，启用整区间断言。")
    verify_slopes()
    codes, labels = read_inputs()
    for widths in FORMATS:
        analyze(widths, codes, labels)


if __name__ == "__main__":
    main()
