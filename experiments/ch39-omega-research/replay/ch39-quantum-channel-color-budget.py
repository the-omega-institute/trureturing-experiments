"""允许任意保迹量子信道时，第 39 枚逐模色谱所需的恒等算子放大。"""
from collections import defaultdict
from itertools import accumulate
from pathlib import Path
from runpy import run_path

from flint import arb

op = run_path(str(Path(__file__).with_name("ch39-operator-positive-color-budget.py")))
source = op["source"]
ticks = source["ticks"]
den = 10**10


def segments(reference,target):
    events = defaultdict(list)
    loss = 0
    for side,row in enumerate((reference,target)):
        for i,z in enumerate(row):
            rate,end = source["downward"](z),source["downward"](1/z)
            loss += ticks**2-rate*end
            events[end].append((side,i,rate))
    active = [[0]*len(reference) for _ in range(2)]
    last = max(events)
    out = []
    for end in sorted({0,*events},reverse=True):
        if last>end:
            sums = [list(accumulate(sorted(row,reverse=True),initial=0)) for row in active]
            out.append((last-end,*sums))
        for side,i,rate in events.get(end,()):
            active[side][i] = rate
        last = end
    return out, loss


def weight(data,loss,numerator):
    integral = 0
    for width,B,A in data:
        n = len(B)-1
        deficit = 0
        for k in range(1,n+1):
            j,r = divmod(min(k*numerator,n*den),den)
            available = den*B[j]
            if r:
                available += r*(B[j+1]-B[j])
            deficit = max(deficit,den*A[k]-available)
        integral += width*deficit
    return arb(integral)/(den*ticks**2) + arb(0,arb(loss)/ticks**2)


def verify():
    source["native"]["refresh_geometry"]()
    six = op["geometry"]["six"]
    ref = six["spectrum"](37257,35,())
    unit = (sum(v.log() for v in ref[:9])/9).exp()
    ref = [v/unit for v in ref]
    target = [v/unit for v in six["spectrum"](37257,39,())]
    data,loss = segments(ref,target)
    unital, unconstrained = [weight(data,loss,k*den) for k in (1,len(ref))]
    assert arb("1.13928") < unital < arb("1.13930")
    assert arb(".91443") < unconstrained < arb(".91444")
    lo,hi = den,len(ref)*den
    while hi-lo>1:
        middle = (lo+hi)//2
        value = weight(data,loss,middle)
        if value>1:
            lo = middle
        else:
            assert value<1
            hi = middle
    print("保单位算子信道及任意保迹信道的最少质量",unital.str(12),unconstrained.str(12))
    print("恒等算子放大率临界值的相邻有理端点",lo,hi,"/",den)
    assert (lo,hi)==(10872544825,10872544826)
    assert weight(data,loss,lo)>1 and weight(data,loss,hi)<1


if __name__=="__main__":
    verify()
