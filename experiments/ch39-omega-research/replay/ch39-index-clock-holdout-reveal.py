"""预注册推送后用区间 Schur 负惯性揭盲，对冻结的 CSV 评分。"""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import csv
import sys

ROOT = Path(__file__).resolve().parent
frozen = run_path(str(ROOT/"ch39-index-clock-holdout-forecast.py"))
acb, arb, ctx = (frozen[k] for k in ("acb","arb","ctx"))
closed = frozen["closed"]
PREDICTIONS = "5a4cbe440e100b37ba3a7d7a2f990deb5849b5ec6658196772a557229e0542d0"


def actual_matrix(base, coeff, edges, sites, a, b):
    position = {x:4*i for i,x in enumerate(sites)}
    m = base*1
    for (x,j), (p,q) in edges.items():
        source = position[x]
        target = position[closed["shift"](x,closed["STEPS"][j])]
        change = coeff[j]*(acb(0,int(p)*a+int(q)*b).exp()-1)
        for s in range(4):
            for t in range(4):
                m[source+s,target+t] += change[s,t]
                m[target+t,source+s] += change[s,t].conjugate()
    return m


def certify_family(name, edges, sites, targets):
    base,error,coeff = closed["base_candidate"](sites)
    inertia_gap = closed["prior"]["inertia_gap"]
    (negative,positive), gap = inertia_gap(base)
    assert negative == positive == len(sites)*2 and gap > error
    results = []
    for n,(a,b) in targets:
        m = actual_matrix(base,coeff,edges,sites,a,b)
        counts,gap = inertia_gap(m)
        assert gap > error and sum(counts) == 4*len(sites)
        value = counts[0]-negative
        # 报出可写成有理数、严格小于真实 Schur 隙的十进分数。
        lower = (gap-error).lower()
        power = next(k for k in range(1,18) if arb(1)/10**k < lower)
        results.append((value,power))
        print(name,n,counts,value,"严格隙 > 10^-"+str(power),file=sys.stderr,flush=True)
    return results


def reveal():
    path = ROOT/"ch39-index-clock-holdout-predictions.csv"
    assert sha256(path.read_bytes()).hexdigest() == PREDICTIONS
    with path.open() as stream:
        predictions = list(csv.DictReader(stream))
    assert [int(row["n"]) for row in predictions] == list(frozen["HOLDOUT"])
    ctx.prec = 128
    targets = []
    for n in frozen["HOLDOUT"]:
        h = acb.zeta_zero(n)
        assert h.real == arb(1)/2
        targets.append((n,frozen["angles"](h.imag)))
    actual_sets = []
    for name,(edges,sites) in zip(("open","closed"),frozen["geometries"]()):
        actual = certify_family(name,edges,sites,targets)
        values = [v for v,_ in actual]
        actual_sets.append(actual)
        for method in ("smooth","mode"):
            pred = [int(row[name+"_"+method]) for row in predictions]
            exact,absolute,tp,fp,fn,tn = frozen["score"](values,pred)
            print(name,method,"匹配",exact,"/24；绝对差之和",absolute,"平均",
                  Fraction(absolute,len(actual)),"TP/FP/FN/TN",tp,fp,fn,tn,file=sys.stderr,flush=True)
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow((*frozen["FIELDS"],"open_actual","closed_actual","open_gap_gt_10neg","closed_gap_gt_10neg"))
    for row,(a,ga),(b,gb) in zip(predictions,*actual_sets):
        writer.writerow((*(row[k] for k in frozen["FIELDS"]),a,b,ga,gb))


if __name__ == "__main__":
    reveal()
