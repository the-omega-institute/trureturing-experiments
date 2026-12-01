"""独立分类第72153–73152枚真实零点，再对公开冻结的两列预测计分。"""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
FIRST, LAST = 72153, 73152
SCALE = 2**80
FORECAST = "ch39-next-thousand-secant-forecast.md"
FORECAST_SHA256 = "828f14debb106434a89d513ddb903043facbecc800a5364bc41c195e5570810c"
PRECOMMIT = "5144b52b2480f30a9167826383b708944c10e9d1"
REPORT = "ch39-next-thousand-secant-verification.md"


def actual_heights():
    ctx.prec = 192
    zeros = acb.zeta_zeros(FIRST, LAST-FIRST+1)
    assert len(zeros) == LAST-FIRST+1 and all(z.real == arb(1)/2 for z in zeros)
    heights = [z.imag for z in zeros]
    assert all(x < y for x, y in zip(heights, heights[1:]))
    counts = [(heights[0].lower()-arb(1)/1024).zeta_nzeros().unique_fmpz(),
              (heights[-1].upper()+arb(1)/1024).zeta_nzeros().unique_fmpz()]
    assert counts == [FIRST-1, LAST]
    codes = [int((h*SCALE + arb(1)/2).floor().unique_fmpz()) for h in heights]
    assert all((arb(2*code, 1)/(2*SCALE)).contains(h) for h, code in zip(heights, codes))
    return codes, {"endpoint_heights": [heights[i].str(18) for i in (0,-1)],
                   "endpoint_counts": list(map(int,counts)),
                   "heights_i128be_sha256": sha256(b"".join(c.to_bytes(16,"big",signed=True)
                                                            for c in codes)).hexdigest()}


def classifier(codes, workers):
    native = import_module("ch39-decoded-catalog-gauge-first-hit-census")
    hits, unresolved = [], []
    # 对每个真实高度直接运行全窗分类，不由任何预测或相位初筛选择编号。
    with ProcessPoolExecutor(max_workers=workers, initializer=native.initialize_worker) as pool:
        items = enumerate(codes, FIRST)
        for expected, (n, result) in enumerate(pool.map(native.collect_case, items), FIRST):
            assert n == expected
            if isinstance(result, tuple):
                unresolved.append([n, list(result)])
            elif result:
                hits.append(n)
            if (n-FIRST+1) % 250 == 0:
                print("已独立分类", n-FIRST+1, "有根", len(hits), "未决", unresolved, flush=True)
    print("ACTUAL", json.dumps({"hits":hits, "unresolved":unresolved}), flush=True)
    assert not unresolved
    return hits


def score(hits):
    # 只在真实侧完成分类后读入先前公开的预测正文。
    assert sha256((ROOT/FORECAST).read_bytes()).hexdigest() == FORECAST_SHA256
    base = import_module("ch39-catalog-smooth-gauge-comparison-count")
    committed = base.manifest(FORECAST)
    assert committed["inclusive_indices"] == [FIRST,LAST]
    forecast = import_module("ch39-next-thousand-secant-forecast")
    actual = set(hits)
    assert hits == sorted(actual) and actual <= set(range(FIRST,LAST+1))
    output = {"actual_hits": hits, "actual_bitmap_sha256": forecast.packed(hits)}
    predictions = []
    for name in ("smooth", "secant"):
        entry = committed["forecast"][name]
        predicted = set(entry["hits"])
        assert entry["bitmap_sha256"] == forecast.packed(predicted)
        predictions.append(predicted)
        output[name] = {"tp_fn_fp_tn": [len(actual & predicted), len(actual-predicted),
                                        len(predicted-actual), LAST-FIRST+1-len(actual | predicted)],
                        "fn": sorted(actual-predicted), "fp": sorted(predicted-actual)}
    smooth, corrected = predictions
    output["fixed_fn"] = sorted((actual-smooth) & corrected)
    output["fixed_fp"] = sorted(smooth-actual-corrected)
    output["new_fn"] = sorted((actual & smooth)-corrected)
    output["new_fp"] = sorted(corrected-smooth-actual)
    output["net_fewer_errors"] = len(actual ^ smooth)-len(actual ^ corrected)
    return output


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    if args.audit:
        base = import_module("ch39-catalog-smooth-gauge-comparison-count")
        result = base.manifest(REPORT)
        assert result["prediction_commit"] == PRECOMMIT
        for name, digest in result["files_sha256"].items():
            assert sha256((ROOT/name).read_bytes()).hexdigest() == digest
        assert result["score"] == score(result["score"]["actual_hits"])
        print("冻结预测、真实位图及逐号计分核对通过", result["score"]["actual_bitmap_sha256"])
        return
    assert args.workers >= 1
    codes, description = actual_heights()
    print("HEIGHTS", json.dumps(description), flush=True)
    actual = classifier(codes, args.workers)
    print("SCORE", json.dumps(score(actual), separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()

