"""512 个等面积双角格的预注册盲评分与精确二项式置信界。"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
from math import comb
from pathlib import Path
from runpy import run_path
from traceback import extract_tb
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
N = 512
SIZE = 2**24
THRESHOLD = ".49196"
LIMIT = 64
BITS = 40


class BudgetReached(Exception):
    pass


@cache
def physics():
    from flint import acb, arb, ctx
    matter = run_path(str(ROOT / "ch39-eight-gauge-hit-yukawa-cells.py"))
    finite = matter["phase_cells"]
    square = finite["square"]
    ctx.prec = 384
    model, ref = square["geometry"](acb.zeta_zero(35).imag)
    finite["heavy_gap"](model)
    degree = [0] * len(model["sites"])
    for i, j, d, _ in model["edges"]:
        if d in square["keys"]:
            degree[i] += 1
            degree[j] += 1
    modes = [(k, (*k, -sum(k) % 13)) for k in product(range(13), repeat=4)
             if k <= tuple(-v % 13 for v in k)]
    assert len(modes) == 14281 and len(ref) == 5
    trig = [(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    return matter, model, ref, finite["center_root"](), max(degree), modes, trig


def full_window(decade, tables, root, limit):
    """用原区间覆盖器，限制最多处理的参数矩形数。"""
    taylor = decade["equal"]["taylor"]
    original = taylor["end"]
    count = 0

    def counted(*args, **kwargs):
        nonlocal count
        if count == limit:
            raise BudgetReached(f"{limit} boxes")
        count += 1
        return original(*args, **kwargs)

    with patch.dict(taylor, {"end": counted}):
        return decade["classify"](tables, root)


def yukawa(matter, codes, modes, trig):
    from flint import arb
    fiber, src = matter["fiber"], matter["src"]
    radius = arb.pi()/SIZE
    center = [(2*c+1)*radius for c in codes]
    box = [v + arb(0, radius.upper()) for v in center]
    info = fiber["grid"]["certify"](Fraction(1), Fraction(1), *box, trig, modes)
    if info is None:
        return "?", "higgs-gap"
    label, h, gap, margin, _ = info
    assert gap > 0 and margin > 0
    if label == "zero":
        return "-", "higgs-condensate-zero"
    fields = list(fiber["grid"]["words"](arb(1), *center))
    move = 16*radius
    native = src["ground"]["regge"]["native"]
    with patch.dict(native, dict(zip(("a", "b"), center))):
        terms = src["noncommuting_terms"](arb(1))
        bounds = [matter["local_strength"](k, fields, margin, move, terms, trig)
                  for k in sorted({h, tuple(-v % 13 for v in h)})]
        floor = min(j.lower() for j, _ in bounds)
        if not floor > arb(THRESHOLD):
            return "?", "yukawa-lower-bound-insufficient"
        cutoff = max(u.upper() for _, u in bounds) + arb("1e-8")
        for k, _ in modes:
            if k == h:
                continue
            kernel = matter["kernel_at"](k, terms)
            blocks, error, g = matter["residual_blocks"](kernel, src)
            if not g > move:
                return "?", "wilson-gap"
            trial = ((cutoff + move/(g-move))**2 + error).sqrt()
            if not all(src["positive"](block, trial) for block in blocks):
                return "?", "left-ground-unresolved"
    return "+", "unique-gauge-and-J-lower=" + floor.str(16)


def diagnostic(error):
    frame = extract_tb(error.__traceback__)[-1]
    return f"{type(error).__name__}@{Path(frame.filename).name}:{frame.lineno} {error}".strip()


def score(codes):
    from flint import arb
    # 全局几何、参考塔、依赖若失败，整次运行报错。
    matter, model, ref, unit, degree, modes, trig = physics()
    finite = matter["phase_cells"]
    square, decade = finite["square"], finite["decade"]
    stage = "target-spectrum"
    try:
        spectra = finite["cell_levels"](model, codes, unit, degree)
        tables = [a + 12*b for a, b in zip(ref, spectra)]
        assert len(tables) == 5 and all(len(row) == 117 for row in tables)
        stage = "gauge-exclusion"
        # 多数负格可直接从原窗排除。超出四步后才构造唯一根候选。
        try:
            excluded, contained = full_window(decade, tables, None, 4)
        except BudgetReached:
            pass
        else:
            assert excluded > 0 and contained == 0
            return "-", "gauge-window-empty"
        stage = "gauge-root"
        try:
            root = square["root_region"](tables)
        except (AssertionError, ArithmeticError) as error:
            failed = diagnostic(error)
            stage = "gauge-exclusion-after-" + failed
            excluded, contained = full_window(decade, tables, None, LIMIT)
            assert excluded > 0 and contained == 0
            return "-", "gauge-window-empty"
        assert arb("-.45") < root[0] < arb("-.4")
        assert arb("1e15") < 1000*root[1].exp() < arb("1e16")
        stage = "gauge-uniqueness"
        _, contained = full_window(decade, tables, root, LIMIT)
        assert contained > 0
        stage = "yukawa"
        return yukawa(matter, codes, modes, trig)
    except (AssertionError, ArithmeticError, BudgetReached) as error:
        return "?", stage + " " + diagnostic(error)
    except ValueError as error:
        # FLINT 报告固定精度不足以隔离本征值时，保留该行。
        if "eigenvalue" not in str(error).lower():
            raise
        return "?", stage + " " + diagnostic(error)


def parse_sample(data):
    if len(data) != 6*N:
        raise ValueError("样本必须恰为 3072 字节")
    return [(int.from_bytes(data[i:i+3], "big"), int.from_bytes(data[i+3:i+6], "big"))
            for i in range(0, len(data), 6)]


def lower_cp(n, k, alpha_den):
    """P_p(X≥k)=1/alpha_den 的严格整数比较二分；返回向外的下端。"""
    if not (0 <= k <= n and n > 0 and alpha_den > 1):
        raise ValueError("不合法的二项参数")
    if k == 0:
        return Fraction(0)
    den = 1 << BITS
    total = den**n
    lo, hi = 0, den
    while hi-lo > 1:
        x = (lo+hi)//2
        y = den-x
        # 两侧均用整数相邻项递推，只累加较短的一尾。
        if k <= n-k+1:
            term = y**n
            mass = term
            for j in range(1, k):
                term = term*(n-j+1)*x//(j*y)
                mass += term
            tail = total-mass
        else:
            term = x**n
            tail = term
            for j in range(1, n-k+1):
                term = term*(n-j+1)*y//(j*x)
                tail += term
        if alpha_den*tail <= total:
            lo = x
        else:
            hi = x
    return Fraction(lo, den)


def intervals(plus, minus):
    if min(plus, minus) < 0 or plus+minus > N:
        raise ValueError("三类数量之和必须为 512")
    result = {"n": N, "+": plus, "-": minus, "?": N-plus-minus}
    for name, den in (("one_sided_95_each", 20), ("bonferroni_95", 40)):
        low = lower_cp(N, plus, den)
        high = 1-lower_cp(N, minus, den)
        result[name] = {"lower": str(low), "upper": str(high),
                        "tail_probability": str(Fraction(1, den))}
    return result


def print_rows(data, start, stop, workers):
    codes = parse_sample(data)
    if not (0 <= start < stop <= N and workers >= 1):
        raise ValueError("需要 0≤start<stop≤512 且 workers≥1")
    digest = sha256(data).hexdigest()
    selected = codes[start:stop]
    def emit(results):
        for i, (label, reason) in enumerate(results, start):
            print(json.dumps({"sha256": digest, "index": i, "codes": codes[i],
                              "label": label, "reason": reason}, ensure_ascii=False), flush=True)
    if workers == 1:
        emit(map(score, selected))
    else:
        with ProcessPoolExecutor(max_workers=min(workers, len(selected))) as pool:
            emit(pool.map(score, selected, chunksize=1))


def aggregate(data, rows):
    codes = parse_sample(data)
    digest = sha256(data).hexdigest()
    seen = {}
    for row in rows:
        i, label = row["index"], row["label"]
        if (type(i) is not int or not 0 <= i < N or i in seen
                or row["sha256"] != digest or row["codes"] != list(codes[i])
                or label not in ("+", "-", "?") or not row.get("reason")):
            raise ValueError(f"样本、编号或评分行不匹配：{i}")
        seen[i] = label
    if len(seen) != N:
        raise ValueError(f"只有 {len(seen)} 个不同编号，需要 512")
    counts = Counter(seen.values())
    return {"sha256": digest, **intervals(counts["+"], counts["-"])}


def self_test():
    # 已发表的阳性相位格（零动量、非零动量各一格）与阴性方盒内部。
    for codes, expected in (((16491493, 154265), "+"), ((8344948, 418741), "+"),
                            ((560737, 16056268), "-")):
        result, reason = score(codes)
        assert result == expected, (codes, result, reason)
        print("公开校准", codes, result, reason, flush=True)
    # k=1、k=n 的尾部有精确的幂式，另以穷举多项式检查内部 k。
    step = Fraction(1, 1 << BITS)
    for k in (1, 3, 7):
        lo = lower_cp(7, k, 40)
        def tail(p):
            return sum(comb(7, j)*p**j*(1-p)**(7-j) for j in range(k, 8))
        assert tail(lo) <= Fraction(1, 40) < tail(lo+step)
    assert lower_cp(7, 0, 40) == 0
    sample = bytes.fromhex("010203a0b0c0")*N
    assert parse_sample(sample)[0] == (0x010203, 0xa0b0c0)
    digest = sha256(sample).hexdigest()
    rows = [dict(index=i, codes=[0x010203, 0xa0b0c0], sha256=digest,
                 label="?", reason="synthetic") for i in range(N)]
    result = aggregate(sample, reversed(rows))
    assert result["?"] == N and result["bonferroni_95"]["upper"] == "1"
    assert result["bonferroni_95"]["lower"] == "0"
    print("合成输入、二项式有理界与 512 行合并通过")


def main():
    if not __debug__:
        raise RuntimeError("区间证书依赖 assert，请以普通 Python 运行")
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="cmd")
    scoring = commands.add_parser("score")
    scoring.add_argument("sample", type=Path)
    scoring.add_argument("--start", type=int, default=0)
    scoring.add_argument("--stop", type=int, default=N)
    scoring.add_argument("--workers", type=int, default=1)
    summary = commands.add_parser("summary")
    summary.add_argument("sample", type=Path)
    summary.add_argument("rows", type=Path, nargs="+")
    bounds = commands.add_parser("interval")
    bounds.add_argument("plus", type=int)
    bounds.add_argument("minus", type=int)
    args = parser.parse_args()
    if args.cmd == "score":
        print_rows(args.sample.read_bytes(), args.start, args.stop, args.workers)
    elif args.cmd == "summary":
        rows = (json.loads(line) for p in args.rows for line in p.read_text().splitlines())
        print(json.dumps(aggregate(args.sample.read_bytes(), rows), indent=2))
    elif args.cmd == "interval":
        print(json.dumps(intervals(args.plus, args.minus), indent=2))
    else:
        self_test()


if __name__ == "__main__":
    main()
