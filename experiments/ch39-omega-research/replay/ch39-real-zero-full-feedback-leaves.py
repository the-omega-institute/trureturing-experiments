"""用整数核验实高全反馈三轮输出中的排除叶格和参考角闭覆盖。"""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path


GRID = 1024
TORUS = (0, 0, GRID)
COUNT = 77152
CANDIDATES_SHA = "8da3530a951e85fd61b56956894dc7da0a2ef2549332725d2a32d536b2c32792"
GLOBAL_SHA = "da7fae095b0bda2201857d27ba074edabdf1e8569f2ffe07358aa34818156929"
# 按目标父格排序，每行依次为父格、上游已排除参考格、上游待定参考格。
PARENTS_SHA = "898f25cb92fb0ebd0ec3c6bb976de538a6dd5b06be8fdd5cb5a4a5c7fbf4f20b"
FINAL_ROWS_SHA = "61c6a52b1e56a043e0358f25c18a0ffb5395b9b7574d82e7c7a91a557f3467ec"


def digest(value):
    data = json.dumps(value, sort_keys=True, separators=(",", ":")).encode("ascii")
    return sha256(data).hexdigest()


def read_run(path):
    raw = path.read_bytes()
    # 生成程序同时写出谱界的文本诊断；记录从行首的 JSON 对象开始。
    header, *body, end = [json.loads(line) for line in raw.splitlines() if line.startswith(b"{")]
    assert header["stage"] == "input" and header["strength"] == 1
    assert header["reference_denominator"] == GRID and header["samples"] == COUNT
    assert header["inputs"]["feedback-deep-1664.out"] == GLOBAL_SHA
    assert end["stage"] == "complete"
    assert [row[0] for row in end["rows"]] == list(range(1, COUNT + 1))
    assert Counter(row[-1] for row in end["rows"]) == end["counts"]
    assert digest(end["rows"]) == end["rows_sha256"]
    assert digest(end["remaining"]) == end["remaining_sha256"]
    return header, body, end, sha256(raw).hexdigest()


def square(tile):
    x, y, width = tile
    assert all(type(v) is int for v in tile)
    assert 1 <= width <= GRID and width & (width - 1) == 0
    assert x % width == y % width == 0
    assert 0 <= x <= GRID - width and 0 <= y <= GRID - width
    return x, y, width


def ancestors(tile):
    x, y, width = square(tile)
    while width <= GRID:
        yield x // width * width, y // width * width, width
        width *= 2


def partition(roots, tiles):
    """每个对齐方格归入唯一父格；同父格内逐叶排重并核对整数面积。"""
    roots = [square(tile) for tile in roots]
    parents = set(roots)
    assert len(parents) == len(roots)
    for parent in roots:
        assert parents.isdisjoint(list(ancestors(parent))[1:])
    area = Counter()
    seen = set()
    for tile in sorted(tiles, key=lambda item: -item[2]):
        chain = list(ancestors(tile))
        assert seen.isdisjoint(chain)
        seen.add(chain[0])
        parent, = parents.intersection(chain)
        area[parent] += tile[2] ** 2
    assert area == {p: p[2] ** 2 for p in roots}


def interval(bounds):
    lo, hi = bounds
    assert type(lo) is int and type(hi) is int and lo <= hi
    return lo, hi


def box_gap(box, image, axis):
    assert type(axis) is int and axis in (0, 1)
    assert len(box) == len(image) == 2
    source = list(map(interval, box))
    target = list(map(interval, image))
    a, b = source[axis]
    c, d = target[axis]
    return max(c - b, a - d)


def first_tree(row):
    trace = {square(tile): steps for tile, steps in row["trace"]}
    assert len(trace) == len(row["trace"])
    # 每个没有同轮祖先的节点都是上游待定父格。
    roots = sorted(tile for tile in trace if not any(a in trace for a in list(ancestors(tile))[1:]))
    inherited = sorted(square(t) for t in row["prior_feedback_excluded"])
    partition([TORUS], inherited + roots)
    pending = [square(tile) for tile, _ in row["remaining"]]
    leaves, gaps = [], []
    for tile, steps in trace.items():
        assert steps
        separated = [step for step in steps if "separation" in step]
        if separated:
            assert separated == [steps[-1]]
            step = steps[-1]
            axis, claimed = step["separation"]
            gap = box_gap(step["input_e12"], step["image_e12"], axis)
            # 原记录还给出先求差再向下取整的界；端点先分别向外取整可再少一格。
            assert type(claimed) is int and 0 < gap <= claimed <= gap + 1
            gaps.append(gap)
            leaves.append(tile)
        elif tile not in pending:
            x, y, width = tile
            assert width >= 2
            half = width // 2
            assert all((x + dx, y + dy, half) in trace
                       for dx in (0, half) for dy in (0, half))
    assert set(pending) <= trace.keys()
    partition(roots, leaves + pending)
    return inherited, roots, gaps


def first_round(header, body, end):
    records = [row for row in body if "number" in row]
    assert sorted(row["number"] for row in records) == header["remaining"]
    assert digest(header["remaining"]) == end["initial_remaining_sha256"]
    marker, = [row for row in body if row.get("stage") == "point_strips_complete"]
    traced = [row for row in records if "trace" in row]
    numbers = [row["number"] for row in traced]
    assert digest(sorted(numbers)) == CANDIDATES_SHA and len(numbers) == 287
    assert len(set(numbers)) == 287 and set(numbers) <= set(marker["pending"])
    remaining = [[row["number"], row["remaining"]] for row in traced if row["remaining"]]
    assert remaining == end["remaining"]
    parent_records = {}
    gaps = []
    for row in records:
        n = row["number"]
        idx, a, b, status = end["rows"][n - 1]
        assert (idx, status) == (n, row["status"])
        if "trace" not in row:
            continue
        magnetic = row["magnetic"]
        assert magnetic["zero"] == n and magnetic["status"] == "invertible" and magnetic["I"] == 3
        if a >= 16384:
            a, b = 32767 - a, 32767 - b
        assert row["fragment"] == [a, b]
        parent = (a // 256 * 8, b // 256 * 8, 8)
        assert tuple(row["prior_feedback_target"]) == parent
        assert status == ("unresolved" if row["remaining"] else "point_feedback_newton")
        inherited, roots, local_gaps = first_tree(row)
        record = [parent, inherited, roots]
        assert parent_records.setdefault(parent, record) == record
        gaps.extend(local_gaps)
    assert digest([parent_records[p] for p in sorted(parent_records)]) == PARENTS_SHA
    return gaps


def refine_round(body, end, previous, previous_sha):
    metadata, *rows = body
    assert metadata["stage"] == "refinement" and metadata["prior_sha256"] == previous_sha
    assert [[r["number"], r["initial"]] for r in rows] == previous["remaining"]
    assert [[r["number"], r["remaining"]] for r in rows if r["remaining"]] == end["remaining"]
    labels, gaps = {}, []
    for row in rows:
        n = row["number"]
        assert n not in labels
        expected = "unresolved" if row["remaining"] else "point_feedback_refined"
        assert row["status"] == expected
        labels[n] = expected
        roots = [tile for tile, _ in row["initial"]]
        leaves = [tile for tile, _ in row["remaining"]]
        for tile, proof in row["trace"]:
            axis = proof["axis"]
            assert type(axis) is int and axis in (0, 1)
            if "residual_e12" in proof:
                lo, hi = interval(proof["residual_e12"])
                gap = max(lo, -hi)
            else:
                gap = box_gap(proof["box_e12"], proof["image_e12"], axis)
            assert gap > 0
            gaps.append(gap)
            leaves.append(tile)
        partition(roots, leaves)
    assert end["rows"] == [[n, a, b, labels.get(n, label)] for n, a, b, label in previous["rows"]]
    return gaps


def main():
    if not __debug__:
        raise RuntimeError("请在启用 assert 的 Python 中运行")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("outputs", type=Path, nargs=3, metavar="JSONL")
    args = parser.parse_args()
    stages = []
    previous, previous_sha = None, None
    targets = 287
    expected_stages = [(246, 41, 38312826), (30712, 1, 443445), (16, 0, 66831629)]
    for path, expected in zip(args.outputs, expected_stages, strict=True):
        header, body, end, file_sha = read_run(path)
        if previous is None:
            gaps = first_round(header, body, end)
        else:
            gaps = refine_round(body, end, previous, previous_sha)
        assert (len(gaps), len(end["remaining"]), min(gaps)) == expected
        if targets == 1:
            row, = body[1:]
            assert row["number"] == 40986
            assert all(proof["axis"] == 0 and proof["residual_e12"][1] <= -66831629
                       for _, proof in row["trace"])
        stages.append(dict(targets=targets, excluded_leaves=len(gaps), min_gap_e12=min(gaps),
                           remaining=len(end["remaining"]), input_sha256=file_sha))
        targets = len(end["remaining"])
        previous, previous_sha = end, file_sha
    assert previous["rows_sha256"] == FINAL_ROWS_SHA and previous["remaining"] == []
    print(json.dumps(dict(candidate_sha256=CANDIDATES_SHA, stages=stages,
                          final_rows_sha256=FINAL_ROWS_SHA), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
