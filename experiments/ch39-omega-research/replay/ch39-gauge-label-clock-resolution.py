"""认证两只三倍钟在 72152 枚目录上的有根标签与编号读出精度。"""

from collections import defaultdict
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import re
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
FINE = 42
COARSE = 13
SCALE = 1 << 80
MASK_DIGEST = "922b4b7a8d5609fca0ca6b47e501f5e5cf36d4e235554f1933c29c3271dae7d4"


def read_labels(total):
    report = (ROOT / "ch39-decoded-catalog-gauge-first-hit-counts.md").read_text()
    fenced = re.search(r"^`{3}json\n(.*?)\n`{3}$", report, re.MULTILINE | re.DOTALL)
    data = json.loads(fenced.group(1))
    hits = data["hit_indices"]
    assert total == data["total"] == 72152 and data["unresolved"] == 0
    assert hits == sorted(set(hits)) and len(hits) == 562 and 1 <= hits[0] <= hits[-1] <= total
    mask = bytearray(total // 8)
    labels = [False] * total
    for row in hits:
        mask[(row - 1) // 8] |= 1 << (7 - (row - 1) % 8)
        labels[row - 1] = True
    assert sha256(mask).hexdigest() == data["bitmap_sha256"] == MASK_DIGEST
    return labels


def prefixes(codes, frequencies, tau):
    factors = [f * (1 << FINE) / (2 * SCALE * tau) for f in frequencies]
    grid = []
    for code in codes:
        height = arb(2 * code, 1)
        cell = []
        for factor in factors:
            position = factor * height
            index = int(position.floor().unique_fmpz())
            assert index < position < index + 1
            cell.append(index % (1 << FINE))
        grid.append(tuple(cell))
    return grid


def nearest_labels(codes, grid, labels, frequencies, tau):
    size = 1 << COARSE
    shift = FINE - COARSE
    misses = defaultdict(list)
    for i, (x, y) in enumerate(grid):
        if not labels[i]:
            misses[x >> shift, y >> shift].append(i)
    cutoff = arb(".0006")
    assert cutoff < tau / size
    results = []
    checked = 0
    for i, (x, y) in enumerate(grid):
        if not labels[i]:
            continue
        for dx, dy in product((-1, 0, 1), repeat=2):
            key = (((x >> shift) + dx) % size, ((y >> shift) + dy) % size)
            for j in misses.get(key, ()):
                checked += 1
                delta = arb(codes[i] - codes[j], 1) / SCALE
                residuals = []
                winds = []
                for frequency in frequencies:
                    angle = frequency * delta
                    winding = int((angle / tau + arb(1)/2).floor().unique_fmpz())
                    winds.append(winding)
                    residuals.append(angle - winding * tau)
                distance = abs(residuals[0]).max(abs(residuals[1]))
                if distance > cutoff:
                    continue
                assert distance < cutoff
                results.append((distance, i + 1, j + 1, winds, residuals))
    results.sort(key=lambda entry: entry[0].mid())
    assert all(a[0] < b[0] for a, b in zip(results, results[1:]))
    print("异标签九邻格候选数", checked, "阈值以下", len(results))
    for d, i, j, winds, residuals in results:
        print("有根、无根、绕数、残差、距离与半径", i, j, winds, [x.str(21) for x in residuals],
              d.str(21), (d / 2).str(21))
    assert checked == 3
    assert [(i, j) for _, i, j, _, _ in results] == [(55972, 11977), (7266, 67956)]
    assert arb(".00005964338813729492767") < results[0][0] / 2 < arb(".00005964338813729492769")
    assert arb(".00054661688813400236559") < results[1][0] < arb(".00054661688813400236561")


def width_profiles(grid, labels):
    # 按第二角排序后，各第一角前缀桶中的相邻项只需一次顺扫。
    ordered = sorted(range(len(grid)), key=lambda i: grid[i][1])
    assert len({y for _, y in grid}) == len(grid)
    profiles = {"标签": [], "编号": []}
    for r in range(FINE + 1):
        previous = {}
        best = {"标签": (0, ()), "编号": (0, ())}
        for i in ordered:
            x, y = grid[i]
            prefix = x >> (FINE - r)
            if prefix in previous:
                j = previous[prefix]
                need = FINE + 1 - (y ^ grid[j][1]).bit_length()
                if need > best["编号"][0]:
                    best["编号"] = (need, (j + 1, i + 1))
                if labels[j] != labels[i] and need > best["标签"][0]:
                    best["标签"] = (need, (j + 1, i + 1))
            previous[prefix] = i
        for task in profiles:
            profiles[task].append(best[task])
    return profiles


def summaries(profiles):
    expected = {"标签": (25, [(3, 22), (17, 8), (24, 1)]),
                "编号": (31, [(7, 24), (24, 7)])}
    for task, profile in profiles.items():
        costs = [r + s for r, (s, _) in enumerate(profile)]
        minimum = min(costs)
        assert minimum < FINE
        winners = [(r, profile[r][0]) for r, cost in enumerate(costs) if cost == minimum]
        assert (minimum, winners) == expected[task]
        simultaneous = next(r for r, (s, _) in enumerate(profile) if s <= r)
        assert simultaneous == 16
        changes = [(r, s) for r, (s, _) in enumerate(profile) if r == 0 or profile[r-1][0] != s]
        print(task, "总位最低", minimum, "全部分配", winners, "等宽", simultaneous)
        print(task, "第二角最小位宽发生变化的 (r,s)", changes)
        print(task, "最优分配分别将第一角、第二角减一位的反例", [
            (r, s, profile[r - 1][1], profile[r][1]) for r, s in winners
        ])


def verify_cells(grid, labels):
    # 独立把每行放入完整整数码格，检查主表中的格数与混淆。
    expected = {
        (15, 15): (72149, 3, 1), (16, 16): (72152, 0, 0),
        (3, 22): (72085, 67, 0), (17, 8): (72083, 69, 0), (24, 1): (72081, 71, 0),
        (7, 24): (72152, 0, 0), (24, 7): (72152, 0, 0),
    }
    for (r, s), counts in expected.items():
        buckets = defaultdict(list)
        for i, (x, y) in enumerate(grid):
            buckets[x >> (FINE - r), y >> (FINE - s)].append(i)
        collisions = [rows for rows in buckets.values() if len(rows) > 1]
        mixed = [rows for rows in collisions if len({labels[i] for i in rows}) > 1]
        assert (len(buckets), len(collisions), len(mixed)) == counts
        if (r, s) == (15, 15):
            assert [[i + 1 for i in rows] for rows in mixed] == [[11977, 55972]]
        print("位宽、占用格、重号格、混合标签格", (r, s), *counts)


def main():
    if not __debug__:
        raise SystemExit("请去掉 -O 以运行所有断言。")
    ctx.prec = 192
    model = run_path(str(ROOT / "ch39-arc-relative-determinant.py"))
    source = run_path(str(ROOT / "ch39-tripled-clock-height-decoding.py"))
    codes = source["read_catalog"]()
    labels = read_labels(len(codes))
    frequencies = (3 * model["a"], 3 * model["b"])
    tau = 2 * arb.pi()
    grid = prefixes(codes, frequencies, tau)
    nearest_labels(codes, grid, labels, frequencies, tau)
    summaries(width_profiles(grid, labels))
    verify_cells(grid, labels)


if __name__ == "__main__":
    main()
