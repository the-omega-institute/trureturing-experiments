"""对公开冻结的第四批有理网格预测作双入口揭盲与完整计分。"""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
import re
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
FIRST, LAST = 75153, 76152
COUNT, SCALE = LAST - FIRST + 1, 2**80
COMMIT = "f315f4ad11e58d7d0ac7262603a59c69a2b1b94d"
PRED = "ch39-rational-grid-fourth-thousand-forecast"
PRED_DIGEST = {".md": "93b896c18143e25aaf4739be6eebfa26f5354ac5042591309d3aff127aefceb7",
               ".py": "655d48d67032f6fabc76da7a0ff4756cc3802501a248317d9755b3f1425cc0d8"}
NAMES = ("grid", "prime", "smooth")
prior = import_module("ch39-prime-sum-third-thousand-verification")


def frozen():
    for suffix, expected in PRED_DIGEST.items():
        assert sha256((ROOT/(PRED+suffix)).read_bytes()).hexdigest() == expected
    record, = re.findall(r"^FORECAST (.+)$", (ROOT/(PRED+".md")).read_text(), re.MULTILINE)
    forecast = import_module(PRED)
    data = json.loads(record)
    forecast.check(data)
    return forecast, data


def estimates(forecast, expected, cross):
    secant = import_module("ch39-catalog-prime-secant-gauge-count")
    if cross:
        old = import_module("ch39-rational-prime-grid-height-block")
        info = secant.base.manifest(old.REPORT)["grid"]
        hist = old.unpack(info)
        assert info["descents"] == 0 and sum(hist) == 1310720
        digest = sha256()
        for k, freq in enumerate(hist, info["min_count"]):
            digest.update((str(k).encode()+b"\n")*freq)
        assert digest.hexdigest() == info["integer_count_ascii_sha256"] == forecast.GRID_SHA
        points = old.rows_from_histogram(32768, info["min_count"], hist, FIRST, LAST)
        assert all((p*SCALE).denominator == 1 for p in points)
        third = import_module("ch39-prime-sum-third-thousand-forecast")
        with patch.multiple(third, FIRST=FIRST, LAST=LAST):
            control, cert = third.estimate(secant)
        assert cert["primes"] == [2, 3, 5]
        result = {"grid": [int(x*SCALE) for x in points], "prime": control["prime"], "smooth": control["smooth"]}
    else:
        result, certificate = forecast.heights(secant)
        assert certificate == expected["height_certificate"]
    for name, codes in result.items():
        assert len(codes) == COUNT
        assert secant.digest_codes(codes, 16, signed=True) == expected["columns"][name]["height_codes_sha256"]
    return result


def errors(actual, columns, verbose=False):
    old = import_module("ch39-rational-prime-grid-height-block")
    rows = ["n\tactual_code\tgrid_minus_actual\tprime_minus_actual\tsmooth_minus_actual\n"]
    per_column = {}
    for name, values in columns.items():
        diff = [c-a for c, a in zip(values, actual, strict=True)]
        raw = b"".join(d.to_bytes(16, "big", signed=True) for d in diff)
        per_column[name] = {"sum_abs_codes": str(sum(map(abs, diff))),
                            "sum_squared_codes": str(sum(d*d for d in diff)),
                            "signed_differences_sha256": sha256(raw).hexdigest(),
                            **old.error_bounds(values, actual, grid_exact=(name=="grid"))}
    for i, a in enumerate(actual):
        rows.append("\t".join(map(str,(FIRST+i, a, *(columns[k][i]-a for k in NAMES))))+"\n")
    table = "".join(rows)
    if verbose:
        print(table, end="")
    return per_column, sha256(table.encode("ascii")).hexdigest()


def classify(forecast, expected, rows):
    gauge = [r["n"] for r in rows]
    assert gauge == sorted(set(gauge))
    for r in rows:
        lo, hi = r["J"]
        assert r["arb_scan"] and 0 <= lo <= hi and (hi < forecast.CUT or lo > forecast.CUT)
    actual = {"gauge": gauge, "joint": [r["n"] for r in rows if r["J"][0] > forecast.CUT]}
    scores = {}
    for name, col in expected["columns"].items():
        scores[name] = {}
        for kind, truth in actual.items():
            a, p = set(truth), set(col[kind+"_hits"])
            fn, fp = sorted(a-p), sorted(p-a)
            scores[name][kind] = {"tp_fn_fp_tn": [len(a & p), len(fn), len(fp), COUNT-len(a | p)],
                                  "fn": fn, "fp": fp, "errors": len(fn)+len(fp)}
    delta = {name: {k: scores["grid"][k]["errors"]-scores[name][k]["errors"] for k in actual}
             for name in ("prime","smooth")}
    return {"actual": actual, "bitmaps": {k: forecast.bitmap(v) for k, v in actual.items()},
            "scores": scores, "grid_minus_control_errors": delta}


def audit(primary, cross):
    forecast, expected = frozen()
    assert [primary["route"], cross["route"]] == ["batch-full", "single-box"]
    assert primary["direct_gauge_cases"] == COUNT and 0 < cross["direct_gauge_cases"] <= COUNT
    assert primary["prediction_commit"] == COMMIT
    for key in ("heights", "errors", "classifications", "height_rows_ascii_sha256", "prediction_commit"):
        assert primary[key] == cross[key]
    assert primary["heights"]["endpoint_counts"] == [FIRST-1, LAST]
    for result in (primary, cross):
        assert result["classifications"] == classify(forecast, expected, result["matter"])
    for a, b in zip(primary["matter"], cross["matter"], strict=True):
        for key in ("n", "code", "higgs", "fermion", "branch"):
            assert a[key] == b[key]
        assert max(a["J"][0], b["J"][0]) <= min(a["J"][1], b["J"][1])


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--cross-check", action="store_true", help="逐个实际零点、相位盒筛选和伴随投影")
    parser.add_argument("--height-rows", action="store_true", help="只导出完整的1000行实际码与高度误差码")
    parser.add_argument("--audit", action="store_true", help="复核公开文件、两份标准输出与半码格变号")
    args = parser.parse_args()
    if not __debug__ or args.workers < 1:
        raise ValueError("须启用断言且至少使用一个工作进程")
    forecast, expected = frozen()
    with patch.multiple(prior, FIRST=FIRST, LAST=LAST):
        if args.audit:
            body = Path(__file__).with_suffix(".md").read_text()
            assert sha256(Path(__file__).read_bytes()).hexdigest() in body
            blocks = re.findall(r"^```text\n(.*?)^```$", body, re.MULTILINE | re.DOTALL)
            assert len(blocks) == 2
            parsed = []
            for text in blocks:
                assert sha256(text.encode()).hexdigest() in body
                row, = re.findall(r"^RESULT (.+)$", text, re.MULTILINE)
                parsed.append(json.loads(row))
            audit(*parsed)
            actual, header = prior.actual_heights(False)
            assert header == parsed[0]["heights"]
            prior.certify_height_codes(actual)
            combined = errors(actual, estimates(forecast, expected, True))
            assert combined == (parsed[0]["errors"], parsed[0]["height_rows_ascii_sha256"])
            print("1000个实际半码格的Hardy变号、六张混淆矩阵、全动量交集与逐号误差摘要全部通过")
            return
        actual, header = prior.actual_heights(args.cross_check)
        if args.height_rows:
            metrics, digest = errors(actual, estimates(forecast, expected, True), True)
            print("METRICS", json.dumps(metrics, separators=(",", ":")))
            print("HEIGHT_ROWS_SHA256", digest)
            return
        print("HEIGHTS", json.dumps(header, separators=(",", ":")), flush=True)
        hits, cases = prior.gauge(actual, args.workers, args.cross_check)
        print("GAUGE", json.dumps({"direct_cases": cases,"hits": hits,"unresolved":[]},
                                  separators=(",",":")), flush=True)
        jobs = [(n, actual[n-FIRST], args.cross_check) for n in hits]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = list(pool.map(prior.matter, jobs))
        metrics, table_hash = errors(actual, estimates(forecast, expected, args.cross_check))
        result = {"route": "single-box" if args.cross_check else "batch-full", "prediction_commit": COMMIT,
                  "heights": header, "direct_gauge_cases": cases, "matter": rows, "errors": metrics,
                  "height_rows_ascii_sha256": table_hash, "classifications": classify(forecast, expected, rows)}
        print("RESULT", json.dumps(result, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
