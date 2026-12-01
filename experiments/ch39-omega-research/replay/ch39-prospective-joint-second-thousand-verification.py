"""用实际零点验真第二千枚的三列规范及汤川联合事前预测。"""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
FIRST, LAST = 73153, 74152
SCALE = 2**80
CUT = 491960000000000
FORECAST = "ch39-prospective-joint-second-thousand-forecast.md"
FORECAST_SHA = "b2287dc5fce46e8d52bdf1cc4b01901674ac477098e7fb3753732535a05e4b19"
PREDICTION_COMMIT = "0c8bcba32117255888fad00489dfeaa7dbf84ffc"
REPORT = "ch39-prospective-joint-second-thousand-verification.md"


def heights(individual):
    ctx.prec = 224 if individual else 192
    zeros = ([acb.zeta_zero(n) for n in range(FIRST,LAST+1)] if individual
             else acb.zeta_zeros(FIRST,LAST-FIRST+1))
    assert len(zeros) == 1000 and all(z.real == arb(1)/2 for z in zeros)
    heights = [z.imag for z in zeros]
    assert all(a < b for a,b in zip(heights,heights[1:]))
    counts = [int((heights[0].lower()-arb(1)/1024).zeta_nzeros().unique_fmpz()),
              int((heights[-1].upper()+arb(1)/1024).zeta_nzeros().unique_fmpz())]
    assert counts == [FIRST-1,LAST]
    codes = [int((h*SCALE+arb(1)/2).floor().unique_fmpz()) for h in heights]
    assert all((arb(2*c,1)/(2*SCALE)).contains(h) for c,h in zip(codes,heights))
    digest = sha256(b"".join(c.to_bytes(16,"big",signed=True) for c in codes)).hexdigest()
    return codes, {"height_i128be_sha256":digest,"endpoint_counts":counts,
                   "endpoint_codes":[str(codes[0]),str(codes[-1])]}


def gauge(codes, workers, cross_check):
    solver = import_module("ch39-decoded-catalog-gauge-first-hit-census")
    if cross_check:
        base = import_module("ch39-catalog-smooth-gauge-comparison-count")
        candidates = sorted(base.allowed(codes,solver))
    else:
        candidates = range(1, len(codes)+1)
    jobs = [(FIRST+i-1,codes[i-1]) for i in candidates]
    hits, failed = [], []
    with ProcessPoolExecutor(max_workers=workers,initializer=solver.initialize_worker) as pool:
        for (expected,_),(n,label) in zip(jobs,pool.map(solver.collect_case,jobs)):
            assert expected == n
            if isinstance(label,tuple):
                failed.append([n,label])
            elif label:
                hits.append(n)
    print("GAUGE",json.dumps({"direct_cases":len(jobs),"hits":hits,"unresolved":failed}),flush=True)
    assert not failed
    return hits


def matter(codes,hits,workers):
    native = import_module("ch39-full-catalog-gauge-yukawa-replay")
    assert native.THRESHOLD == ".49196" and native.PLACES == 15
    jobs = [(n,codes[n-FIRST],True) for n in hits]
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for (n,c,_),row in zip(jobs,pool.map(native.score,jobs)):
            assert row["classification"] in ("pass","fail") and row["independent_arb_scan"], row
            assert row["index"] == n and row["height_code"] == str(c)
            rows.append({"n":n,"code":str(c),"J":row["J"],"higgs":row["higgs_rep"],
                         "fermion":row["fermion_rep"],"arb_check":True})
    return rows


def pack(hits):
    buf = bytearray(125)
    for n in hits:
        assert FIRST <= n <= LAST
        i,b = divmod(n-FIRST,8)
        buf[i] |= 1 << (7-b)
    return {"hex":buf.hex(),"sha256":sha256(buf).hexdigest()}


def score(rows):
    assert sha256((ROOT/FORECAST).read_bytes()).hexdigest() == FORECAST_SHA
    reader = import_module("ch39-catalog-smooth-gauge-comparison-count")
    pre = reader.manifest(FORECAST)
    assert pre["indices"] == [FIRST,LAST] and pre["threshold_numerator"] == CUT
    assert pre["threshold_denominator"] == 10**15
    forecast = import_module("ch39-prospective-joint-second-thousand-forecast")
    forecast.check(pre["forecast"])
    actual = [r["n"] for r in rows]
    assert actual == sorted(set(actual))
    assert all(r["arb_check"] and 0<=r["J"][0]<=r["J"][1] and (r["J"][1]<CUT or r["J"][0]>CUT)
               for r in rows)
    truth = {"gauge":actual,"joint":[r["n"] for r in rows if r["J"][0]>CUT]}
    scores = {}
    for name,predicted in pre["forecast"]["columns"].items():
        scores[name] = {}
        for label,indices in truth.items():
            a,p = set(indices),set(predicted[label+"_hits"])
            scores[name][label] = {"tp_fn_fp_tn":[len(a&p),len(a-p),len(p-a),1000-len(a|p)],
                                   "fn":sorted(a-p),"fp":sorted(p-a)}
    return {"hits":truth,"bitmaps":{name:pack(indices) for name,indices in truth.items()},
            "scores":scores}


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--cross-check",action="store_true",help="用逐个实际零点和相位盒筛选另算")
    p.add_argument("--audit",action="store_true")
    args = p.parse_args()
    assert args.workers>0 and __debug__
    if args.audit:
        reader = import_module("ch39-catalog-smooth-gauge-comparison-count")
        info = reader.manifest(REPORT)
        assert info["prediction_commit"] == PREDICTION_COMMIT
        for name,digest in info["files_sha256"].items():
            assert sha256((ROOT/name).read_bytes()).hexdigest()==digest
        assert score(info["result"]["matter"]) == info["result"]["score"]
        print("冻结预测、真实位图、六张混淆矩阵与严格阈值通过")
        return
    codes,header = heights(args.cross_check)
    print("HEIGHTS",json.dumps(header),flush=True)
    hits = gauge(codes,args.workers,args.cross_check)
    rows = matter(codes,hits,args.workers)
    print("RESULT",json.dumps({"heights":header,"matter":rows,"score":score(rows)},separators=(",",":")))


if __name__ == "__main__":
    main()

