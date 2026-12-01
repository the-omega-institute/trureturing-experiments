"""在已揭盲的千枚段上求规范窗与固定零动量右手源投影的交集。"""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPORT = "ch39-next-thousand-gauge-yukawa.md"
FORECAST = "ch39-next-thousand-secant-forecast.md"
REVEAL = "ch39-next-thousand-secant-verification.md"
PINNED = {FORECAST: "828f14debb106434a89d513ddb903043facbecc800a5364bc41c195e5570810c",
          REVEAL: "f6df16837107c6ff618c759ca184322a1cdd819e2e62691a284f8ffda17c79e0",
          "ch39-full-catalog-gauge-yukawa-replay.py":
              "31f148bee6dc4ea04f8ca055f792772511ce93beb846742b2f05972a2e2399a1"}
PLACES = 15
CUT = 491960000000000
NAMES = ("actual", "smooth", "secant")


def load_gauge():
    for name, digest in PINNED.items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest
    base = import_module("ch39-catalog-smooth-gauge-comparison-count")
    forecast = base.manifest(FORECAST)
    reveal = base.manifest(REVEAL)
    assert forecast["inclusive_indices"] == reveal["inclusive_indices"] == [72153, 73152]
    assert not reveal["unresolved"]
    gauge = {"actual": set(reveal["score"]["actual_hits"])}
    for name in ("smooth", "secant"):
        gauge[name] = set(forecast["forecast"][name]["hits"])
    return forecast, reveal, gauge


def certified_heights(forecast, reveal):
    secant = import_module("ch39-catalog-prime-secant-gauge-count")
    verifier = import_module("ch39-next-thousand-secant-verification")
    actual, description = verifier.actual_heights()
    assert description == reveal["actual_heights"]
    secant.init_heights()
    rows = secant.height_rows((verifier.FIRST, verifier.LAST+1))
    smooth, corrected, _ = map(list, zip(*rows))
    for name, codes in (("smooth", smooth), ("secant", corrected)):
        assert secant.digest_codes(codes, 16, signed=True) == forecast["forecast"][name]["heights_i128be_sha256"]
    return dict(zip(NAMES, (actual, smooth, corrected)))


def summarize(rows, gauge):
    union = gauge["smooth"] | gauge["secant"]
    passed = {}
    for name in NAMES:
        subset = [r for r in rows if r["model"] == name]
        expected = gauge["actual"] if name == "actual" else union
        assert [r["index"] for r in subset] == sorted(expected)
        passed[name] = set()
        for r in subset:
            low, high = r["J"]
            assert 0 <= low <= high and (high < CUT or low > CUT)
            assert r["gauge_root"] == (r["index"] in gauge[name])
            assert r["above"] == (low > CUT)
            assert r["joint"] == (r["gauge_root"] and r["above"])
            if r["joint"]:
                passed[name].add(r["index"])
    actual = passed["actual"]
    out = {"joint_hits": {name: sorted(ids) for name, ids in passed.items()}}
    for name in ("smooth","secant"):
        pred = passed[name]
        out[name] = {"tp_fn_fp_tn": [len(actual&pred),len(actual-pred),len(pred-actual),1000-len(actual|pred)],
                     "fn": sorted(actual-pred), "fp": sorted(pred-actual)}
    return out


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--arb-check", action="store_true",
                        help="在每行使用原逐动量区间残差与正定性证书")
    parser.add_argument("--audit", action="store_true", help="快速复核规范清单、严格阈值和交叉计数")
    args = parser.parse_args()
    forecast, reveal, gauge = load_gauge()
    if args.audit:
        reader = import_module("ch39-catalog-smooth-gauge-comparison-count")
        info = reader.manifest(REPORT)
        for name, digest in info["files_sha256"].items():
            assert sha256((ROOT/name).read_bytes()).hexdigest() == digest
        result = info["result"]
        assert result["summary"] == summarize(result["rows"], gauge)
        assert all(r["arb_check"] for r in result["rows"])
        print("三列规范标签、各行严格区间分类及千枚联合计数通过")
        return
    assert args.workers > 0 and __debug__
    material = import_module("ch39-full-catalog-gauge-yukawa-replay")
    assert material.PLACES == PLACES and material.THRESHOLD == ".49196"
    heights = certified_heights(forecast, reveal)
    union = gauge["smooth"] | gauge["secant"]
    cases = [(name, n, heights[name][n-72153]) for name in NAMES
             for n in sorted(gauge["actual"] if name == "actual" else union)]
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = [(n, code, args.arb_check) for _,n,code in cases]
        for (name,n,code), raw in zip(cases, pool.map(material.score, jobs)):
            assert raw["classification"] in ("pass", "fail"), raw
            assert raw["index"] == n and raw["height_code"] == str(code)
            row = {"model": name, "index": n, "height_code": str(code), "J": raw["J"],
                   "higgs": raw["higgs_rep"], "fermion": raw["fermion_rep"], "branch": raw["branch"],
                   "gauge_root": n in gauge[name], "above": raw["classification"] == "pass",
                   "arb_check": raw.get("independent_arb_scan", False)}
            assert row["arb_check"] == args.arb_check
            # 原 score 的 gauge_roots 常数属于旧目录；新段各列从自己的全窗清单读取。
            row["joint"] = row["gauge_root"] and row["above"]
            rows.append(row)
    result = {"rows": rows, "summary": summarize(rows,gauge)}
    print("RESULT", json.dumps(result, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()

