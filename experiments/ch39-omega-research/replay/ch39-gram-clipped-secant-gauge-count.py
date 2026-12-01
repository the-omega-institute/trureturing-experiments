"""在旧 72152 个编号内将原一次割线截到固定 Gram 区间，并重算变动端点的规范窗。"""

from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

secant = import_module("ch39-catalog-prime-secant-gauge-count")
ROOT = Path(__file__).resolve().parent
TOTAL, SCALE = secant.TOTAL, secant.SCALE
REPORT = "ch39-gram-clipped-secant-gauge-results.md"
assert TOTAL == 72152


def heights(bounds):
    start, stop = bounds
    assert 1 <= start < stop <= TOTAL + 1
    rows = secant.height_rows(bounds)
    previous = secant.rounded(arb.gram_point(start - 2))
    output = []
    for n, (smooth, raw, _) in enumerate(rows, start):
        endpoint = secant.rounded(arb.gram_point(n - 1))
        output.append((smooth, raw, previous, endpoint))
        previous = endpoint
    return output


def raw_error(x, actual):
    return abs(arb(x - actual, 1) / SCALE)


def comparison(first, second, actual):
    if first == second:
        return "equal"
    before, after = raw_error(first, actual), raw_error(second, actual)
    if after < before:
        return "better"
    assert after > before
    return "worse"


def summarize(rows, actual):
    status = Counter()
    vs_smooth = Counter()
    sums = [arb(0) for _ in range(3)]
    centers = [[] for _ in range(3)]
    changed = {}
    clipped = []
    examples = {}
    for n, ((g, t, lo, hi), a) in enumerate(zip(rows, actual), 1):
        assert hi > lo + 1 and min(abs(t-lo), abs(t-hi), abs(a-lo), abs(a-hi)) > 1
        u = min(hi, max(lo, t))
        clipped.append(u)
        side = "left" if t < lo else "right" if t > hi else "inside"
        gram = "inside" if lo < a < hi else "outside"
        outcome = comparison(t, u, a)
        assert gram != "inside" or outcome != "worse"
        status[gram, side, outcome] += 1
        if u != t:
            changed[n] = u
            examples.setdefault((gram, outcome), n)
        if g == u:
            # 中点在严格内部，原割线与其真值相等只发生在第一、二行的单项主和。
            assert lo < g < hi and g == t and n in (1, 2)
        vs_smooth[comparison(g, u, a)] += 1
        for i, code in enumerate((g, t, u)):
            centers[i].append(abs(code-a))
            sums[i] += raw_error(code, a)**2
    maxima = []
    for column in centers:
        i, j = sorted(range(TOTAL), key=column.__getitem__, reverse=True)[:2]
        assert column[i] - column[j] > 2
        maxima.append([i+1, (arb(column[i], 1)/SCALE).str(19)])
    diagnostic = {
        "height_sha256": secant.digest_codes(clipped, 16, signed=True),
        "cells": {"|".join(key):count for key,count in sorted(status.items())},
        "comparison_smoothed": dict(vs_smooth), "changed": len(changed),
        "unique_changed_endpoints": len(set(changed.values())),
        "rms": [(s/TOTAL).sqrt().str(19) for s in sums], "max_abs": maxima,
        "first_changed_examples": {"|".join(k):v for k,v in examples.items()},
    }
    return changed, diagnostic


def classify_changed(changed, old_hits, workers):
    solver = import_module("ch39-decoded-catalog-gauge-first-hit-census")
    unique = sorted(set(changed.values()))
    angles = secant.base.allowed(unique, solver)
    hit_keys = solver.complete(angles, unique, set(angles), workers)
    hit_codes = {unique[k-1] for k in hit_keys}
    clipped_hits = (old_hits - changed.keys()) | {n for n,c in changed.items() if c in hit_codes}
    return clipped_hits


def compare_hits(actual, old, clipped):
    universe = set(range(1, TOTAL+1))
    return {
        "tp_fn_fp_tn": [len(clipped & actual),len(actual-clipped),len(clipped-actual),len(universe-(clipped|actual))],
        "turn_on": sorted(clipped-old), "turn_off": sorted(old-clipped),
        "clipped_bitmap_sha256": secant.base.bitmap_digest(clipped),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    assert args.workers > 0 and __debug__
    true, _ = secant.frozen_inputs()
    old = secant.base.manifest(secant.REPORT)
    for name, digest in old["files_sha256"].items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == digest
    recorded = secant.base.manifest(REPORT)
    assert recorded["highest_allowed_index"] == recorded["total"] == TOTAL
    raw_hits = set(old["classification"]["corrected_hits"])
    assert secant.base.bitmap_digest(raw_hits) == old["classification"]["corrected_bitmap_sha256"]
    if args.audit:
        published = recorded["classification"]
        clipped = raw_hits - set(published["turn_off"]) | set(published["turn_on"])
        assert compare_hits(true,raw_hits,clipped) == published
        print("原割线、Gram 截断与真实规范窗的位图及四格计数通过", published["tp_fn_fp_tn"])
        return
    actual = run_path(str(ROOT / "ch39-tripled-clock-height-decoding.py"))["read_catalog"]()
    ctx.prec = 192
    chunks = [(i, min(TOTAL+1,i+300)) for i in range(1,TOTAL+1,300)]
    with ProcessPoolExecutor(max_workers=args.workers, initializer=secant.init_heights) as pool:
        rows = [row for batch in pool.map(heights, chunks) for row in batch]
    assert len(rows) == len(actual) == TOTAL
    assert secant.digest_codes([r[0] for r in rows],12) == secant.SMOOTH_INPUT
    assert secant.digest_codes([r[1] for r in rows],16,signed=True) == old["heights"]["corrected_i128be_sha256"]
    changed, diagnostics = summarize(rows, actual)
    published_heights = recorded["heights"]
    for key in ("height_sha256", "cells", "comparison_smoothed", "changed",
                "unique_changed_endpoints", "first_changed_examples"):
        assert diagnostics[key] == published_heights[key]
    for a, b in zip(diagnostics["rms"], published_heights["rms"]):
        assert arb(a).overlaps(arb(b))
    for (i,a), (j,b) in zip(diagnostics["max_abs"], published_heights["max_abs"]):
        assert i == j and arb(a).overlaps(arb(b))
    print("HEIGHTS", json.dumps(diagnostics), flush=True)
    clipped_hits = classify_changed(changed, raw_hits, args.workers)
    classification = compare_hits(true, raw_hits, clipped_hits)
    assert classification == recorded["classification"]
    print("RESULT", json.dumps(classification), flush=True)


if __name__ == "__main__":
    main()
