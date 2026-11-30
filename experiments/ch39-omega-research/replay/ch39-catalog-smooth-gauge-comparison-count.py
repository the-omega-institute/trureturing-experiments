"""固定真实第 35 枚参考塔，逐编号比较真实高度和平滑中点的规范根。"""

from argparse import ArgumentParser
from hashlib import sha256
from importlib import import_module
from itertools import groupby
import json
from pathlib import Path
import re
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
TOTAL = 72152
SCALE = 2**80
PRIOR = "ch39-decoded-catalog-gauge-first-hit-counts.md"
REPORT = "ch39-catalog-smooth-gauge-comparison-results.md"


def manifest(path):
    body = (ROOT / path).read_text()
    return json.loads(re.search(r"^```json\n(.*?)\n```$", body, re.MULTILINE | re.DOTALL).group(1))


def bitmap_digest(hits):
    packed = bytearray((TOTAL+7)//8)
    for n in hits:
        assert 1 <= n <= TOTAL
        packed[(n-1)//8] |= 1 << (7-(n-1) % 8)
    return sha256(packed).hexdigest()


def true_hits():
    info = manifest(PRIOR)
    hits = set(info["hit_indices"])
    assert info["total"] == TOTAL and len(hits) == info["has_root"] == 562
    assert bitmap_digest(hits) == info["bitmap_sha256"] == "922b4b7a8d5609fca0ca6b47e501f5e5cf36d4e235554f1933c29c3271dae7d4"
    for name, digest in info["files_sha256"].items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == digest
    return hits


def rounded_height(height, n):
    nearest = (SCALE*height + arb(1)/2).floor().unique_fmpz()
    if nearest is not None:
        return int(nearest)
    # 若现有包围跨过舍入界，只在相邻半整数处验证计数差的严格符号。
    def discrepancy(t):
        return (acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
                - (arb(n)-arb(3)/2)*arb.pi())
    lower = int((SCALE*height.lower()+arb(1)/2).floor().unique_fmpz())
    upper = int((SCALE*height.upper()+arb(1)/2).floor().unique_fmpz())
    assert upper == lower + 1
    sign = discrepancy(arb(2*lower+1)/(2*SCALE))
    assert not sign.contains(0)
    return lower if sign > 0 else upper


def smooth_catalog():
    definition = run_path(str(ROOT / "ch39-smooth-midpoints-global-shell.py"))
    ctx.prec = 192
    codes = []
    previous = arb(0)
    for n in range(1, TOTAL+1):
        height = definition["first_midpoint"]() if n == 1 else definition["control"]["smooth"](n)
        assert previous < height
        if n in (1, TOTAL-1, TOTAL):
            print("平滑中点", n, height.str(20), flush=True)
        if n == TOTAL:
            assert previous < 56000 < height
        previous = height
        codes.append(rounded_height(height, n))
    digest = sha256(b"".join(k.to_bytes(12, "big") for k in codes)).hexdigest()
    print("全部平滑高度的 80 位定点表 SHA-256", digest, flush=True)
    return codes, digest


def allowed(codes, solver):
    model = run_path(str(ROOT / "ch39-arc-relative-determinant.py"))
    domain, excluded = solver.geometry()
    tau = 2 * arb.pi()
    angles = {}
    coarse_count = 0
    for n, code in enumerate(codes, 1):
        h = arb(2*code, 1)/2**81
        turns = [h*model[key]/tau for key in ("a", "b")]
        cells = []
        for t in turns:
            value = 256*t
            k = int(value.floor().unique_fmpz())
            assert k < value < k+1
            cells.append(k % 256)
        if tuple(cells) in domain:
            coarse_count += 1
            if tuple(cells) not in excluded:
                angles[n] = tuple((t-t.floor())*tau for t in turns)
    print("90 母盒候选、六组排除后候选", coarse_count, len(angles), flush=True)
    return angles


def longest(numbers):
    groups = []
    for _, entries in groupby(enumerate(sorted(numbers)), key=lambda pair: pair[1]-pair[0]):
        run = [n for _, n in entries]
        groups.append([len(run), run[0], run[-1]])
    length = max(g[0] for g in groups)
    winners = [g[1:] for g in groups if g[0] == length]
    return [length, len(winners), winners[0]]


def results(actual, smooth):
    all_rows = set(range(1, TOTAL+1))
    both, actual_only, smooth_only = actual & smooth, actual-smooth, smooth-actual
    neither = all_rows - (actual | smooth)
    sets = {"both": both, "actual_only": actual_only, "smooth_only": smooth_only, "neither": neither,
            "agree": both | neither, "disagree": actual_only | smooth_only,
            "smooth_hit": smooth, "smooth_miss": all_rows-smooth}
    assert sum(len(sets[k]) for k in ("both", "actual_only", "smooth_only", "neither")) == TOTAL
    return {"counts": [len(both), len(actual_only), len(smooth_only), len(neither)],
            "first_each": {key: min(value) for key, value in sets.items()},
            "longest": {key: longest(value) for key, value in sets.items()},
            "last_row": [TOTAL in actual, TOTAL in smooth],
            "actual_bitmap_sha256": bitmap_digest(actual), "smooth_bitmap_sha256": bitmap_digest(smooth),
            "actual_only": sorted(actual_only), "smooth_only": sorted(smooth_only)}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--audit", action="store_true", help="用两张清单核对结果，不重算规范流")
    args = parser.parse_args()
    actual = true_hits()
    if args.audit:
        info = manifest(REPORT)
        for name, digest in info["files_sha256"].items():
            assert sha256((ROOT / name).read_bytes()).hexdigest() == digest
        smooth = (actual - set(info["result"]["actual_only"])) | set(info["result"]["smooth_only"])
        assert results(actual, smooth) == info["result"]
        print("清单、求解器、2×2 表和连续段核验通过", info["result"]["counts"])
        return
    assert args.workers >= 1
    solver = import_module("ch39-decoded-catalog-gauge-first-hit-census")
    codes, digest = smooth_catalog()
    angles = allowed(codes, solver)
    smooth = solver.complete(angles, codes, set(angles), args.workers)
    # 这两段旧计算的物质参考塔也固定在第 35 枚真实零点。
    old_window = set(range(10001, 12001))
    old_hits = (actual & old_window) - {10792, 11461, 11870} | {10065, 10128, 11126, 11934}
    assert smooth & old_window == old_hits
    result = results(actual, smooth)
    print("平滑高度定点输入", digest)
    print("COMPARISON", json.dumps(result, separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()
