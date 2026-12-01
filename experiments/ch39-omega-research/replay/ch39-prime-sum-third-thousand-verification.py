"""核对已公布的第三千枚素数和预测。两个入口分别重建实际标签和高度误差。"""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from importlib import import_module
import json
import os
from pathlib import Path
import re
from unittest.mock import patch

from flint import acb, acb_mat, arb, ctx

for variable in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

ROOT = Path(__file__).resolve().parent
FIRST, LAST, SCALE, UNIT = 74153, 75152, 2**80, 10**15
COUNT = LAST - FIRST + 1
COMMIT = "dc676848380d75ea95b615fbdf60b4419ca5adfa"
PRED = "ch39-prime-sum-third-thousand-forecast"
PRED_DIGEST = {".md": "7e06bf69ff9c9a33df20c15809ea17dbd7cd4353eed417319eced64cad68dce5",
               ".py": "4d1ed1a673b2a94919c1aec3cf2c9539c26ed9ab07c20be309dbe3e287b9a746"}
CUT = 491960000000000


def frozen():
    for suffix, digest in PRED_DIGEST.items():
        assert sha256((ROOT / (PRED + suffix)).read_bytes()).hexdigest() == digest
    body = (ROOT / (PRED + ".md")).read_text()
    block, = re.findall(r"^FORECAST (.+)$", body, re.MULTILINE)
    result = json.loads(block)
    module = import_module(PRED)
    module.check(result)
    return module, result


def initialize():
    secant = import_module("ch39-catalog-prime-secant-gauge-count")
    secant.init_heights()
    solver = import_module("ch39-decoded-catalog-gauge-first-hit-census")
    import_module("ch39-next-thousand-secant-forecast").initialize_gauge(secant, solver)


def gauge(codes, workers, cross):
    solver = import_module("ch39-decoded-catalog-gauge-first-hit-census")
    if cross:
        base = import_module("ch39-catalog-smooth-gauge-comparison-count")
        indices = sorted(base.allowed(codes, solver))
    else:
        indices = range(1, COUNT + 1)
    items = [(FIRST + i - 1, codes[i - 1]) for i in indices]
    with ProcessPoolExecutor(max_workers=workers, initializer=initialize) as pool:
        result = list(pool.map(solver.collect_case, items, chunksize=2))
    assert [n for n, _ in result] == [n for n, _ in items]
    failed = [(n, y) for n, y in result if type(y) is not bool]
    assert not failed, failed
    return [n for n, y in result if y], len(items)


def adjugate_projection(src, block, levels, color):
    """简单最低特征值处，归一化伴随矩阵给出同一正交投影。"""
    gap = min(x.lower() for x in levels[1:]) - levels[0].upper()
    assert gap > 0
    A = levels[0]*src["eye"](4) - block
    adj = acb_mat(4, 4)
    for i in range(4):
        for j in range(4):
            minor = acb_mat([[A[r, c] for c in range(4) if c != i] for r in range(4) if r != j])
            adj[i, j] = (-1)**(i+j) * minor.det()
    trace = adj.trace()
    assert trace.imag.contains(0) and not trace.real.contains(0)
    value = ((adj / trace) * src["kron"](src["eye"](2), color)).trace()
    assert value.imag.contains(0) and value.real > 0
    return value.real, gap


def matter(item):
    n, code, cross = item
    native = import_module("ch39-full-catalog-gauge-yukawa-replay")
    assert native.THRESHOLD == ".49196" and native.PLACES == 15
    native.model()
    ctx.prec = 320 if cross else 256
    if cross:
        with patch.object(native, "local_projection", adjugate_projection):
            row = native.score((n, code, True))
    else:
        row = native.score((n, code, True))
    assert row["classification"] in ("pass", "fail") and row["independent_arb_scan"], row
    assert row["index"] == n and row["height_code"] == str(code)
    return {"n": n, "code": str(code), "J": row["J"], "higgs": list(row["higgs_rep"]),
            "fermion": list(row["fermion_rep"]), "branch": row["branch"], "arb_scan": True}


def metrics(sum_abs, sum_sq):
    # 两高度各有半码误差。逐行绝对值的 Lipschitz 界与 RMS 范数三角不等式
    # 对两个整体指标都给出至多一个高度码的误差。
    ctx.prec = 192
    approx = [arb(sum_abs)/(COUNT*SCALE), (arb(sum_sq)/COUNT).sqrt()/SCALE]
    def interval(x):
        ball = x + arb(0, arb(1)/SCALE)
        return [int((ball.lower()*UNIT).floor().unique_fmpz()),
                int((ball.upper()*UNIT).ceil().unique_fmpz())]
    return {key: interval(x) for key, x in zip(("mae", "rmse"), approx)}


def height_errors(actual, predicted, forecast, secant, verbose):
    estimates, cert = forecast.estimate(secant)
    assert cert == predicted["height_certificate"]
    result = {}
    for name, codes in estimates.items():
        assert len(codes) == len(actual) == COUNT
        assert secant.digest_codes(codes, 16, signed=True) == predicted["columns"][name]["height_codes_sha256"]
        differences = [p-a for p, a in zip(codes, actual)]
        absolute = sum(map(abs, differences))
        squares = sum(d*d for d in differences)
        result[name] = {"sum_abs_codes": str(absolute), "sum_squared_codes": str(squares),
                        "signed_differences_sha256": secant.digest_codes(differences, 16, signed=True),
                        **metrics(absolute, squares)}
    if verbose:
        print("n\tactual_code\tprime_minus_actual\tsmooth_minus_actual\tsecant_minus_actual")
        for i, a in enumerate(actual):
            print(FIRST+i, a, *(estimates[k][i]-a for k in forecast.NAMES), sep="\t")
    return result


def classify(forecast, predicted, rows):
    gauge_hits = [r["n"] for r in rows]
    assert gauge_hits == sorted(set(gauge_hits))
    for r in rows:
        lo, hi = r["J"]
        assert r["arb_scan"] and 0 <= lo <= hi and (hi < CUT or lo > CUT)
    truth = {"gauge": gauge_hits, "joint": [r["n"] for r in rows if r["J"][0] > CUT]}
    scores = {}
    for name, column in predicted["columns"].items():
        scores[name] = {}
        for label, indices in truth.items():
            a, p = set(indices), set(column[label + "_hits"])
            fn, fp = sorted(a-p), sorted(p-a)
            scores[name][label] = {"tp_fn_fp_tn": [len(a & p), len(fn), len(fp), COUNT-len(a | p)],
                                   "fn": fn, "fp": fp, "errors": len(fn)+len(fp)}
    delta = {name: {k: scores["prime"][k]["errors"] - scores[name][k]["errors"] for k in truth}
             for name in ("smooth", "secant")}
    return {"actual": truth, "bitmaps": {k: forecast.bitmap(v) for k, v in truth.items()},
            "scores": scores, "prime_minus_control_errors": delta}


def audit_pair(primary, cross):
    forecast, prediction = frozen()
    assert [primary["route"], cross["route"]] == ["batch-full", "single-box"]
    assert primary["direct_gauge_cases"] == COUNT and 0 < cross["direct_gauge_cases"] <= COUNT
    for key in ("heights", "errors", "classifications", "prediction_commit"):
        assert primary[key] == cross[key]
    assert primary["prediction_commit"] == COMMIT
    assert primary["heights"]["endpoint_counts"] == [FIRST-1, LAST]
    for result in (primary, cross):
        assert result["classifications"] == classify(forecast, prediction, result["matter"])
        for row in result["errors"].values():
            bounds = metrics(int(row["sum_abs_codes"]), int(row["sum_squared_codes"]))
            assert all(row[k] == v for k, v in bounds.items())
    for a, b in zip(primary["matter"], cross["matter"], strict=True):
        for key in ("n", "code", "higgs", "fermion", "branch"):
            assert a[key] == b[key]
        assert max(a["J"][0], b["J"][0]) <= min(a["J"][1], b["J"][1])


def certify_height_codes(codes):
    """在每枚半码区间的两端直接评价实 Hardy Z，独立证实每格均有零点。"""
    ctx.prec = 192
    half = arb(1)/2
    log_pi = arb.pi().log()
    for i, code in enumerate(codes):
        signs = []
        for edge in (-1, 1):
            t = arb(2*code + edge)/(2*SCALE)
            theta = acb(half/2, t/2).lgamma().imag - t*log_pi/2
            value = acb(0, theta).exp() * acb(half, t).zeta()
            assert value.imag.contains(0) and not value.real.contains(0), FIRST+i
            signs.append(value.real > 0)
        assert signs[0] != signs[1], FIRST+i


def actual_heights(single):
    previous = import_module("ch39-prospective-joint-second-thousand-verification")
    previous.FIRST, previous.LAST = FIRST, LAST
    return previous.heights(single)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--cross-check", action="store_true", help="逐枚零点、相位盒与伴随矩阵投影入口")
    p.add_argument("--height-rows", action="store_true", help="只计算并打印1000行实际码、三个预测误差码及总误差")
    p.add_argument("--audit", action="store_true", help="从两份完整 stdout 复核六张矩阵和高度误差证书")
    args = p.parse_args()
    if not __debug__ or args.workers < 1:
        raise ValueError("须启用断言且至少使用一个工作进程")
    if args.audit:
        body = Path(__file__).with_suffix(".md").read_text()
        assert sha256(Path(__file__).read_bytes()).hexdigest() in body
        blocks = re.findall(r"^RESULT (.+)$", body, re.MULTILINE)
        assert len(blocks) == 2
        primary, cross = map(json.loads, blocks)
        audit_pair(primary, cross)
        actual, header = actual_heights(False)
        assert header == primary["heights"]
        certify_height_codes(actual)
        forecast, prediction = frozen()
        secant = import_module("ch39-catalog-prime-secant-gauge-count")
        assert height_errors(actual, prediction, forecast, secant, False) == primary["errors"]
        print("双入口、1000个半码区间的Hardy变号、六表、两张真实位图、投影交集、逐号高度误差均通过")
        return
    forecast, prediction = frozen()
    actual, header = actual_heights(args.cross_check)
    print("HEIGHTS", json.dumps(header, separators=(",", ":")), flush=True)
    if args.height_rows:
        secant = import_module("ch39-catalog-prime-secant-gauge-count")
        errors = height_errors(actual, prediction, forecast, secant, True)
        print("ERRORS", json.dumps(errors, separators=(",", ":")))
        return
    hits, cases = gauge(actual, args.workers, args.cross_check)
    print("GAUGE", json.dumps({"direct_cases": cases, "hits": hits, "unresolved": []},
                              separators=(",", ":")), flush=True)
    jobs = [(n, actual[n-FIRST], args.cross_check) for n in hits]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(matter, jobs))
    secant = import_module("ch39-catalog-prime-secant-gauge-count")
    errors = height_errors(actual, prediction, forecast, secant, False)
    output = {"route": "single-box" if args.cross_check else "batch-full", "prediction_commit": COMMIT,
              "heights": header, "direct_gauge_cases": cases, "matter": rows, "errors": errors,
              "classifications": classify(forecast, prediction, rows)}
    print("RESULT", json.dumps(output, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
