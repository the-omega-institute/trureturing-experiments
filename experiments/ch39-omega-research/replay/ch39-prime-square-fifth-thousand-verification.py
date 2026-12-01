"""对公开冻结的第五批素数平方网格预测作双入口揭盲与完整计分。"""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
import re
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
FIRST, LAST = 76153, 77152
COUNT, SCALE = LAST - FIRST + 1, 2**80
COMMIT = "1ce683f2ca267a45df8eba27e957c2f72967a741"
PRED = "ch39-prime-square-fifth-thousand-forecast"
PRED_DIGEST = {".md": "9c3e41f402945dc1dcd29d67491a0aee57d9801487a60111417599e960bcfa8b",
               ".py": "ef90355d5db685e40f6dc05a3236643806de98685f6f675a08487b6a774ca2e1"}
NAMES = ("base", "square")
DISAGREEMENT = 76290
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
    result, certificate = forecast.published_heights()
    assert certificate == expected["height_certificate"]
    if not cross:
        rebuilt = forecast.rebuild()
        assert all(rebuilt[k] == certificate["tables"][k]["count_ascii_sha256"] for k in NAMES)
    secant = import_module("ch39-catalog-prime-secant-gauge-count")
    for name, codes in result.items():
        assert len(codes) == COUNT
        assert secant.digest_codes(codes, 16, signed=True) == expected["columns"][name]["height_codes_sha256"]
    return result


def errors(actual, columns, verbose=False):
    old = import_module("ch39-rational-prime-grid-height-block")
    rows = ["n\tactual_code\tbase_minus_actual\tsquare_minus_actual\n"]
    per_column = {}
    for name, values in columns.items():
        diff = [c-a for c, a in zip(values, actual, strict=True)]
        raw = b"".join(d.to_bytes(16, "big", signed=True) for d in diff)
        per_column[name] = {"sum_abs_codes": str(sum(map(abs, diff))),
                            "sum_squared_codes": str(sum(d*d for d in diff)),
                            "signed_differences_sha256": sha256(raw).hexdigest(),
                            **old.error_bounds(values, actual, grid_exact=True)}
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
    delta = {k: scores["square"][k]["errors"] - scores["base"][k]["errors"] for k in actual}
    for kind in actual:
        base, square = (set(expected["columns"][name][kind+"_hits"]) for name in NAMES)
        assert square - base == {DISAGREEMENT} and not base - square
        assert delta[kind] == (-1 if DISAGREEMENT in actual[kind] else 1)
    return {"actual": actual, "bitmaps": {k: forecast.bitmap(v) for k, v in actual.items()},
            "scores": scores, "square_minus_base_errors": delta}


def focus(row, actual, columns, expected, classification):
    n = DISAGREEMENT
    assert row["n"] == n and row["code"] == str(actual[n-FIRST]) and row["arb_scan"]
    lookup = {}
    for name in NAMES:
        pred = expected["columns"][name]
        lookup[name] = {"height_code": str(columns[name][n-FIRST]),
                        "gauge": n in pred["gauge_hits"], "joint": n in pred["joint_hits"]}
    lookup["actual"] = {"height_code": row["code"], "gauge": n in classification["actual"]["gauge"],
                        "joint": n in classification["actual"]["joint"], "J": row["J"],
                        "higgs": row["higgs"], "fermion": row["fermion"], "arb_scan": True}
    return lookup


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
    for name in NAMES:
        assert primary["index_76290"][name] == cross["index_76290"][name]
        assert primary["index_76290"][name]["gauge"] == (name == "square")
        assert primary["index_76290"][name]["joint"] == (name == "square")
    fa, fb = (r["index_76290"]["actual"] for r in (primary, cross))
    assert {k:v for k,v in fa.items() if k!="J"} == {k:v for k,v in fb.items() if k!="J"}
    assert max(fa["J"][0], fb["J"][0]) <= min(fa["J"][1], fb["J"][1])
    for result in (primary, cross):
        got = result["index_76290"]["actual"]
        assert got["arb_scan"] and got["gauge"] == (DISAGREEMENT in result["classifications"]["actual"]["gauge"])
        assert got["joint"] == (got["gauge"] and got["J"][0] > forecast.CUT)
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
            print("1000个实际半码格的Hardy变号、四张混淆矩阵、全动量交集与第76290枚与逐号误差摘要全部通过")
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
        jobs = [(n, actual[n-FIRST], args.cross_check) for n in sorted(set(hits) | {DISAGREEMENT})]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            all_rows = list(pool.map(prior.matter, jobs))
        rows = [row for row in all_rows if row["n"] in hits]
        disagreement, = (row for row in all_rows if row["n"] == DISAGREEMENT)
        columns = estimates(forecast, expected, args.cross_check)
        metrics, table_hash = errors(actual, columns)
        classification = classify(forecast, expected, rows)
        result = {"route": "single-box" if args.cross_check else "batch-full", "prediction_commit": COMMIT,
                  "heights": header, "direct_gauge_cases": cases, "matter": rows, "errors": metrics,
                  "height_rows_ascii_sha256": table_hash, "classifications": classification,
                  "index_76290": focus(disagreement, actual, columns, expected, classification)}
        print("RESULT", json.dumps(result, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
