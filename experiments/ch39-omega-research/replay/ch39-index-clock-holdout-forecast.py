"""冻结两套完整格净指数的平滑高度预报。真实零点入口只接受训练编号 1..48。"""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path
import csv
import os
import sys

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
             "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
closed = run_path(str(ROOT/"ch39-closed-five-link-three-clock38.py"))
source = closed["prior"]["search"]
TRAIN = range(1,49)
HOLDOUT = range(49,73)
FIELDS = ("n","open_smooth","closed_smooth","open_mode","closed_mode")


def smooth(n):
    # 相邻两个原生 Gram 点夹住 θ(t)=(n−3/2)π 的平滑中点。
    lo, hi = arb.gram_point(n-2).lower(), arb.gram_point(n-1).upper()
    target = (arb(n)-arb(3)/2)*arb.pi()
    def residual(t):
        return acb(arb(1)/4,t/2).lgamma().imag-t*arb.pi().log()/2-target
    assert residual(lo)<0<residual(hi)
    for _ in range(80):
        mid = ((lo+hi)/2).mid()
        r = residual(mid)
        if r > 0:
            hi = mid
        else:
            assert r < 0
            lo = mid
    return lo.union(hi)


def angles(t):
    ref = (1-arb(244)/1734).acos()
    return tuple(t*((1-arb(k)/1734).acos()-ref) for k in (724,804))


def training_angles(n):
    assert n in TRAIN
    return source["clocks"](n)


def geometries():
    all_edges, closed_sites = closed["paths"]()
    coord = {k:v for k,v in all_edges.items() if k[1] < 4}
    shape = closed["SHAPE"]
    open_sites = list(product(*(range(d) for d in shape)))
    return ((coord,open_sites),(all_edges,closed_sites))


def make_plan(edges, sites):
    ids = {x:i for i,x in enumerate(sites)}
    hops = np.array([(ids[x],ids[closed["shift"](x,closed["STEPS"][j])],j)
                     for x,j in edges])
    i,k,j = hops.T
    rows = 4*i[:,None,None]+np.arange(4)[None,:,None]
    cols = 4*k[:,None,None]+np.arange(4)[None,None,:]
    return rows, cols, j, np.array(list(edges.values()))


def baseline(counts):
    # 先比次数，再比绝对值，再按带符号整数的升序。
    return min(counts, key=lambda i: (-counts[i], abs(i), i))


def score(observed, predicted):
    assert len(observed) == len(predicted) == len(HOLDOUT)
    pairs = list(zip(observed, predicted))
    exact = sum(x==y for x,y in pairs)
    absolute_error = sum(abs(x-y) for x,y in pairs)
    true_positive = sum(x==3 and y==3 for x,y in pairs)
    false_positive = sum(x!=3 and y==3 for x,y in pairs)
    false_negative = sum(x==3 and y!=3 for x,y in pairs)
    true_negative = sum(x!=3 and y!=3 for x,y in pairs)
    return exact, absolute_error, true_positive, false_positive, false_negative, true_negative


def forecast():
    ctx.prec = 192
    green, coeff = source["free_model"]()
    train = [tuple(map(float,training_angles(n))) for n in TRAIN]
    test = [tuple(map(float,angles(smooth(n)))) for n in HOLDOUT]
    models = []
    for name, (edges,sites) in zip(("open","closed"),geometries()):
        base = source["base"](green,np.array(sites))
        assert source["negative_count"](base)==len(base)//2
        plan = make_plan(edges,sites)
        counts = Counter(source["evaluate"](base,coeff,plan,p) for p in train)
        winner = baseline(counts)
        print(name, "训练指数频数", sorted(counts.items()), "基线", winner, file=sys.stderr)
        models.append(([source["evaluate"](base,coeff,plan,p) for p in test], winner))
    (open_pred,open_mode),(closed_pred,closed_mode) = models
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(FIELDS)
    writer.writerows((n,x,y,open_mode,closed_mode) for n,x,y in zip(HOLDOUT,open_pred,closed_pred))


if __name__ == "__main__":
    forecast()
