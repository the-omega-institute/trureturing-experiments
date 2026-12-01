"""用固定的一次有限主和割线修正，逐编号复核第 35 枚真实参考塔的原规范闭窗。"""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from hashlib import sha256
from importlib import import_module
from itertools import product
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
base = import_module("ch39-catalog-smooth-gauge-comparison-count")
TOTAL, SCALE = base.TOTAL, base.SCALE
REPORT = "ch39-catalog-prime-secant-gauge-results.md"
CONTROL = "ch39-first-prime-height-correction.py"
SMOOTH_INPUT = "188d2ef22545068bf946fdf5d1ac937e7901913a241235c0de4fb78e4c6aa201"
PARTS = [(1, TOTAL), (10001, 11000), (11001, 12000), (13001, TOTAL)]


def frozen_inputs():
    actual = base.true_hits()
    smooth_info = base.manifest(base.REPORT)
    for name, digest in smooth_info["files_sha256"].items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == digest
    result = smooth_info["result"]
    smooth = actual - set(result["actual_only"]) | set(result["smooth_only"])
    assert base.results(actual, smooth) == result
    return actual, smooth


@lru_cache(maxsize=None)
def weight(k):
    return arb(k).log(), 1/arb(k).sqrt()


def theta(t):
    return acb(arb(1)/4, t/2).lgamma().imag - t*LOG_PI/2


def leading(t):
    last = int((t/(2*PI)).sqrt().floor().unique_fmpz())
    phase = theta(t)
    total = arb(0)
    for k in range(1, last+1):
        log_k, inv_sqrt = weight(k)
        total += (phase - t*log_k).cos()*inv_sqrt
    return 2*total


def init_heights():
    global definition, control, LOG_PI, PI
    definition = run_path(str(ROOT / "ch39-smooth-midpoints-global-shell.py"))
    control = run_path(str(ROOT / CONTROL))
    ctx.prec = 256
    PI = arb.pi()
    LOG_PI = PI.log()
    weight.cache_clear()


def midpoint(n):
    old = definition["first_midpoint"]() if n == 1 else definition["control"]["smooth"](n)
    target = (arb(n) - arb(3)/2)*PI
    def derivative(t):
        return (acb(arb(1)/4, t/2).digamma().real - LOG_PI)/2
    t = old.mid()
    t = (t - (theta(t)-target)/derivative(t)).mid()
    radius = arb("1e-53")
    small = t + arb(0, radius)
    assert old.contains(small) and theta(t-radius) < target < theta(t+radius)
    assert derivative(small) > 0
    return small


def rounded(x):
    integer = (x*SCALE + arb(1)/2).floor().unique_fmpz()
    assert integer is not None, str(x)
    return int(integer)


def height_rows(bounds):
    start, stop = bounds
    rows = []
    previous_gram = arb.gram_point(start-2)
    for n in range(start, stop):
        g = midpoint(n)
        upper_gram = arb.gram_point(n-1)
        delta = (upper_gram - previous_gram)/16
        previous_gram = upper_gram
        assert delta > 0
        slope = (leading(g+delta)-leading(g-delta))/(2*delta)
        assert not slope.contains(0), n
        corrected = g - leading(g)/slope
        if n in (1, 236, 354, 10069, 72152):
            # 核对三个取样点各自的原有限主和及原割线实现。
            for p in (g-delta, g, g+delta):
                assert leading(p).overlaps(control["leading"](p))
            if n > 1:
                assert corrected.overlaps(control["corrected"](n, control["leading"]))
        rows.append((rounded(g), rounded(corrected), rounded(abs(slope))))
    return rows


def digest_codes(codes, width, signed=False):
    return sha256(b"".join(k.to_bytes(width, "big", signed=signed) for k in codes)).hexdigest()


def extreme(codes, maximum):
    ordered = sorted(range(len(codes)), key=codes.__getitem__, reverse=maximum)
    winner, second = ordered[:2]
    assert abs(codes[winner]-codes[second]) > 2
    return [winner+1, str(arb(codes[winner], 1)/SCALE)]


def height_stats(rows, actual):
    ctx.prec = 192
    smooth, corrected, slopes = map(list, zip(*rows))
    assert digest_codes(smooth, 12) == SMOOTH_INPUT
    assert min(slopes) > 0
    jumps = [abs(c-s) for c, s in zip(corrected, smooth)]
    better = worse = equal = 0
    sums = [arb(0), arb(0)]
    for s, c, a in zip(smooth, corrected, actual):
        errors = [abs(arb(v-a, 1)/SCALE) for v in (s, c)]
        if s == c:
            # 截断只有 k=1 时，theta(g_n) 是半整数倍 pi，H0(g_n) 严格为零。
            height = arb(2*s, 1)/(2*SCALE)
            assert (height/(2*arb.pi())).sqrt().floor().unique_fmpz() == 1
            equal += 1
        elif errors[0] > errors[1]:
            better += 1
        else:
            assert errors[0] < errors[1]
            worse += 1
        for i, value in enumerate(errors):
            sums[i] += value**2
    assert all(abs(b-a) > 1 for a,b in zip(corrected, corrected[1:]))
    assert all(abs(c) > 1 and abs(c-56000*SCALE) > 1 for c in corrected)
    return corrected, {
        "corrected_i128be_sha256": digest_codes(corrected, 16, signed=True),
        "smooth_u96be_sha256": SMOOTH_INPUT, "min_abs_slope": extreme(slopes, False),
        "min_corrected": extreme(corrected, False), "max_corrected": extreme(corrected, True),
        "max_abs_displacement": extreme(jumps, True),
        "adjacent_descents": sum(a>b for a,b in zip(corrected, corrected[1:])),
        "outside_0_56000": [i for i,c in enumerate(corrected, 1) if c<0 or c>56000*SCALE],
        "closer_farther_equal": [better, worse, equal],
        "smooth_corrected_rmse": [(value/TOTAL).sqrt().str(17) for value in sums],
    }


def compare(actual, smooth, corrected, lo, hi):
    rows = set(range(lo, hi+1))
    triple = {}
    for a, b, c in product((0,1), repeat=3):
        selected = rows.copy()
        for bit, hits in zip((a,b,c), (actual,smooth,corrected)):
            if bit:
                selected.intersection_update(hits)
            else:
                selected.difference_update(hits)
        triple[f"{a}{b}{c}"] = [len(selected), min(selected, default=None)]
    assert sum(v[0] for v in triple.values()) == len(rows)
    counts = {k:v[0] for k,v in triple.items()}
    fixed = [counts["101"], counts["010"]]
    spoiled = [counts["110"], counts["001"]]
    table = [counts["111"]+counts["101"], counts["110"]+counts["100"],
             counts["011"]+counts["001"], counts["000"]+counts["010"]]
    return {"triple_count_first": triple, "fixed_fn_fp": fixed, "new_fn_fp": spoiled,
            "net_fewer_errors": sum(fixed)-sum(spoiled), "tp_fn_fp_tn": table}


def classification(actual, smooth, corrected):
    assert corrected & set(range(10001,12001)) == (actual & set(range(10001,12001)))-{10262} | {10593}
    return {"corrected_hits": sorted(corrected), "corrected_bitmap_sha256": base.bitmap_digest(corrected),
            "partitions": {f"{lo}-{hi}":compare(actual,smooth,corrected,lo,hi) for lo,hi in PARTS}}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true", help="从三份冻结清单复核计数和编号位图")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    actual, smooth = frozen_inputs()
    if args.audit:
        info = base.manifest(REPORT)
        for name, digest in info["files_sha256"].items():
            assert sha256((ROOT/name).read_bytes()).hexdigest() == digest
        recorded = info["classification"]
        assert classification(actual, smooth, set(recorded["corrected_hits"])) == recorded
        print("三份清单、程序摘要、八格表及位图通过", recorded["corrected_bitmap_sha256"])
        return
    assert args.workers > 0
    table = run_path(str(ROOT / "ch39-tripled-clock-height-decoding.py"))
    actual_heights = table["read_catalog"]()
    bounds = [(n, min(TOTAL+1, n+400)) for n in range(1, TOTAL+1, 400)]
    with ProcessPoolExecutor(max_workers=args.workers, initializer=init_heights) as pool:
        rows = [row for batch in pool.map(height_rows, bounds) for row in batch]
    assert len(rows) == TOTAL
    codes, diagnostics = height_stats(rows, actual_heights)
    print("HEIGHTS", json.dumps(diagnostics, separators=(",", ":")), flush=True)
    solver = import_module("ch39-decoded-catalog-gauge-first-hit-census")
    angles = base.allowed(codes, solver)
    corrected = solver.complete(angles, codes, set(angles), args.workers)
    result = classification(actual, smooth, corrected)
    print("RESULT", json.dumps(result, separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()

