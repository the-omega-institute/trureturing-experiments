"""第 39 枚的整条质量轴共用一个量子信道：固定转移表与对偶窗。"""
from pathlib import Path
from runpy import run_path

from flint import arb

source = run_path(str(Path(__file__).with_name("ch39-common-color-background.py")))
q = 10**7
one = q
dual_rows = [
    [0,3799880,3783317,16590,0,0,0,0,0], [0]*9,
    [0,3427999,3413057,14967,0,0,0,0,0], [0,one,one,0,0,0,one,one,0],
    [0,one,one,0,0,0,one,one,0], [0,one,one,0,0,0,one,0,0],
    [0,one,one,8703344,8683609,8683613,0,0,0], [0,one,one,0,0,one,0,0,0],
    [0,one,one,one,one,0,0,0,0], [0,one,one,one,9985033,0,0,0,0],
    [0,one,one,one,one,0,0,0,0], [0,one,one,one,0,0,0,0,0],
    [4542777,one,one,0,0,0,0,0,0], [0,one,0,0,0,0,0,0,0],
    [0]*9,[0]*9,[0]*9,[one,0,0,0,0,0,0,0,0],
]
penalties = [0,3427999,3413057,14967,0,0,0,0,0]
transfer = [
    [610563,0,0,0,0,0,0,0,0], [0,76647,1000000,0,0,0,0,74532,0],
    [4944,923353,0,0,194634,0,0,28250,0], [280727,0,0,65053,805366,33,0,0,0],
    [103766,0,0,934947,0,0,0,0,0], [0,0,0,0,0,999967,0,0,0],
    [0,0,0,0,0,0,111508,755348,0], [0,0,0,0,0,0,888492,0,0],
    [0,0,0,0,0,0,0,141870,1000000],
]


def slices(reference, target, start):
    cuts = sorted([start,*[1/z for z in reference+target]],key=lambda x:x.mid())
    for l,r in zip(cuts,cuts[1:]):
        assert l<r
        t = (l+r)/2
        values = []
        for row in (reference,target):
            assert all(not (1-t*z).contains(0) for z in row)
            values.append([z if t*z<1 else arb(0) for z in row])
        yield r-l,*values


def verify():
    source["native"]["refresh_geometry"]()
    ref = source["six"]["spectrum"](37257,35,())
    unit = (sum(x.log() for x in ref[:9])/9).exp()
    ref = [v/unit for v in ref]
    target = [v/unit for v in source["six"]["spectrum"](37257,39,())]
    start = arb(3)/100000
    assert all(1/z<start for z in ref[9:]+target[9:])
    credit = arb(0)
    scores = [[arb(0) for _ in range(9)] for _ in range(9)]
    for (width,b,a),row in zip(slices(ref[:9],target[:9],start),dual_rows,strict=True):
        for i,value in enumerate(row):
            assert 0<=value<=q
            f = arb(value)/q
            credit += width*f*a[i]
            for j in range(9):
                scores[i][j] += width*f*b[j]
    y = [arb(v)/q for v in penalties]
    allowances = sum(max(0,max(scores[i][j]-y[i] for i in range(9))) for j in range(9))
    lower = (credit-allowances-1)/sum(y)
    assert min(min(row) for row in transfer)>=0
    assert all(sum(col)==10**6 for col in zip(*transfer))
    upper = arb(max(map(sum,transfer)))/10**6
    cost = arb(0)
    for width,b,a in slices(ref[:9],target[:9],arb(0)):
        for i,row in enumerate(transfer):
            cost += width*max(0,a[i]-sum(p*z for p,z in zip(row,b))/10**6)
    cost += sum(1-min(z,r)/max(z,r) for z,r in zip(target[9:],ref[9:]))
    print("全质量轴固定信道放大率的下界、达到上界及背景质量",
          lower.str(12),upper.str(12),cost.str(12))
    assert lower>arb("1.15117") and upper<arb("1.15119") and cost<1


if __name__=="__main__":
    verify()
