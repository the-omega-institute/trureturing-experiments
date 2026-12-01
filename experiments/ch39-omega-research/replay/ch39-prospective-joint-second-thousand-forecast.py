"""在第73153–74152枚真实零点揭盲前，冻结三种高度的规范与物质联合预测。"""

from argparse import ArgumentParser
from contextlib import ExitStack
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
import sys
from unittest.mock import patch

from flint import acb, arb

ROOT = Path(__file__).resolve().parent
FIRST, LAST = 73153, 74152
NAMES = ("smooth", "secant", "gram")
REPORT = "ch39-prospective-joint-second-thousand-forecast.md"
CUT = 491960000000000


def bitmap(hits):
    result = bytearray((LAST-FIRST+1)//8)
    for n in hits:
        assert FIRST <= n <= LAST
        byte, bit = divmod(n-FIRST, 8)
        result[byte] |= 1 << (7-bit)
    return sha256(result).hexdigest()


def estimate(secant):
    secant.init_heights()
    rows = secant.height_rows((FIRST,LAST+1))
    smooth, raw, _ = map(list,zip(*rows))
    low = secant.rounded(arb.gram_point(FIRST-2))
    clipped = []
    for n, t in enumerate(raw,FIRST):
        high = secant.rounded(arb.gram_point(n-1))
        assert low < smooth[n-FIRST] < high and min(abs(t-low),abs(t-high)) > 1
        clipped.append(max(low,min(high,t)))
        low = high
    return dict(zip(NAMES,(smooth,raw,clipped)))


def check(result):
    union = set()
    for entry in result["columns"].values():
        hits = entry["gauge_hits"]
        assert hits == sorted(set(hits)) and bitmap(hits) == entry["gauge_bitmap_sha256"]
        union.update(hits)
    for name in NAMES:
        entry = result["columns"][name]
        assert [r["n"] for r in entry["candidate_strengths"]] == sorted(union)
        joint = []
        for r in entry["candidate_strengths"]:
            lo, hi = r["J"]
            assert 0 <= lo <= hi and (hi < CUT or lo > CUT)
            assert r["arb_scan"] and r["gauge"] == (r["n"] in entry["gauge_hits"])
            if r["gauge"] and lo > CUT:
                joint.append(r["n"])
        assert joint == entry["joint_hits"] and bitmap(joint) == entry["joint_bitmap_sha256"]


def predict():
    previous = import_module("ch39-next-thousand-secant-forecast")
    api = {"acb.zeta_zero(35)":0, "acb.zeta_zero(other)":0, "acb.zeta_zeros":0, "arb.zeta_nzeros":0}
    original = acb.zeta_zero
    def reference(n):
        if n != 35:
            raise RuntimeError(f"真实编号 {n} 禁止用于预测")
        api["acb.zeta_zero(35)"] += 1
        return original(n)
    def forbidden(*args):
        raise RuntimeError("禁止在预测中调用批量真实高度或计数")
    with ExitStack() as stack:
        stack.enter_context(patch.object(acb,"zeta_zero",staticmethod(reference)))
        stack.enter_context(patch.object(acb,"zeta_zeros",staticmethod(forbidden)))
        stack.enter_context(patch.object(arb,"zeta_nzeros",forbidden))
        sys.addaudithook(previous.source_only)
        secant = import_module("ch39-catalog-prime-secant-gauge-count")
        solver = import_module("ch39-decoded-catalog-gauge-first-hit-census")
        codes = estimate(secant)
        previous.initialize_gauge(secant,solver)
        distinct = sorted(set().union(*codes.values()))
        inside = secant.base.allowed(distinct,solver)
        hit_codes = set()
        for i in sorted(inside):
            _, yes = solver.precise_case((i,distinct[i-1]))
            if yes:
                hit_codes.add(distinct[i-1])
        columns = {}
        for name in NAMES:
            hits = [n for n,h in enumerate(codes[name],FIRST) if h in hit_codes]
            columns[name] = {"heights_i128be_sha256":secant.digest_codes(codes[name],16,signed=True),
                             "gauge_hits":hits, "gauge_bitmap_sha256":bitmap(hits)}
        print("三列规范候选", {k:v["gauge_hits"] for k,v in columns.items()},flush=True)
        material = import_module("ch39-full-catalog-gauge-yukawa-replay")
        assert material.PLACES == 15 and material.THRESHOLD == ".49196"
        union = sorted(set().union(*(v["gauge_hits"] for v in columns.values())))
        by_height = {}
        for name, entry in columns.items():
            strengths, joint = [], []
            for n in union:
                h = codes[name][n-FIRST]
                if h not in by_height:
                    raw = material.score((n,h,True))
                    assert raw["classification"] in ("pass","fail") and raw["independent_arb_scan"], raw
                    by_height[h] = {"code":str(h),"J":raw["J"],"higgs":raw["higgs_rep"],
                                    "fermion":raw["fermion_rep"],"arb_scan":True}
                strength = dict(by_height[h],n=n,gauge=n in entry["gauge_hits"])
                strengths.append(strength)
                if strength["gauge"] and strength["J"][0]>CUT:
                    joint.append(n)
            entry.update(candidate_strengths=strengths,joint_hits=joint,joint_bitmap_sha256=bitmap(joint))
        assert api["acb.zeta_zero(35)"] > 0
        return {"actual_api_calls":api,"distinct_height_codes":len(distinct),
                "direct_window_cases":len(inside),"distinct_material_cases":len(by_height),
                "gram_changed_indices":[n for n,(a,b) in enumerate(zip(codes["secant"],codes["gram"]),FIRST) if a!=b],
                "columns":columns}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--audit",action="store_true")
    args = parser.parse_args()
    assert __debug__
    if args.audit:
        base = import_module("ch39-catalog-smooth-gauge-comparison-count")
        info = base.manifest(REPORT)
        assert info["indices"] == [FIRST,LAST] and info["threshold_denominator"] == 10**15
        for name,digest in info["files_sha256"].items():
            assert sha256((ROOT/name).read_bytes()).hexdigest() == digest
        check(info["forecast"])
        print("三列六张位图、全部候选强度与区间判定通过")
        return
    result = predict()
    check(result)
    print("FORECAST",json.dumps(result,separators=(",",":")))


if __name__ == "__main__":
    main()

