"""在相同十九点壳及素数二窗口中直接用切比雪夫线性主项替代素数幂测度。"""
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

here = Path(__file__).resolve().parent
window = run_path(str(here/"ch39-all-pairs-finite-zero-window.py"))
model = run_path(str(here/"ch39-arc-relative-determinant.py"))


def verify():
    ctx.prec = 160
    s = arb(19)/160
    tau = window["B"]/s
    hyper = window["hyperbolic_window"](arb(1)/2)
    lo = ((arb(2).log()-tau*arb.pi()/2)/2).exp()*hyper
    hi = (arb(2).log()/2).exp()*hyper
    assert arb("1.15015") < lo < hi < arb("1.41422")
    chords = Counter(sum((x-y)**2 for x,y in zip(p,q))
                     for p,q in combinations(model["sites"],2))
    mean = sum(m*((arb(2).log()-tau*model["theta"](d))/2).exp()*hyper
               for d,m in chords.items())/sum(chords.values())
    assert arb("1.28987587113009") < mean < arb("1.28987587113011")
    theta0 = 2*(arb(1)/17).asin()
    arithmetic = 3*window["edge_weight"](theta0,s)/171
    relative = arithmetic/mean
    assert arb("2.56e-22") < relative < arb("2.57e-22")
    print("切比雪夫线性主项在所有壳上的两端",lo.str(16),hi.str(16))
    print("原壳的线性主项、带内素数权、两者之比",mean.str(18),arithmetic.str(16),relative.str(14))


if __name__=="__main__":
    verify()
