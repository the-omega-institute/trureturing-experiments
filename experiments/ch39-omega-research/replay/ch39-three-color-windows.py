"""三个固定逆平方质量窗排除单位共同背景；任意两个同类窗均不足。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb

source = run_path(str(Path(__file__).with_name("ch39-common-color-background.py")))
six = source["six"]
ticks = source["ticks"]


def best_two(events, loss):
    n = 12
    rates = [0]*(n*16)
    ref = [0]*n
    temporal = [0]*(n*16)
    baseline = [0]*n
    # F_i(t) 为从右端积至 t 的带号窗口面积。以整数记录所有可起窗断点。
    starts_one = [0]*len(rates)
    starts_two = [0]*len(rates)
    opt_one = opt_two = 0
    prev = max(events)
    for end in sorted([*events,0], reverse=True):
        width = prev-end
        if width:
            for i in range(n):
                baseline[i] += ref[i]*width
            for k, r in enumerate(rates):
                temporal[k] += r*width
            values = [total-baseline[k//16] for k,total in enumerate(temporal)]
            opt_one = max(opt_one, max(x+y for x,y in zip(values,starts_one)))
            opt_two = max(opt_two, max(x+y for x,y in zip(values,starts_two)))
            for k,x in enumerate(values):
                starts_one[k] = max(starts_one[k],-x)
                starts_two[k] = max(starts_two[k],opt_one-x)
        for i,h,rate in events.get(end,[]):
            if h:
                rates[16*i+h-1] += rate
            else:
                ref[i] += rate
        prev = end
    # 任一测试含至多两个窗，每窗自身的矩形面积误差至多 loss。
    return [(arb(cost) + arb(0,count*loss))/ticks**2
            for count,cost in enumerate((opt_one,opt_two),1)]


def three_windows(g):
    intervals = ((Fraction(54,100), Fraction(915,1000), 39),
                 (Fraction(915,1000), Fraction(181,100), 51),
                 (Fraction(255,100), Fraction(167,40), 39))
    rows = {h:six["spectrum"](g[0],h,g[1]) for h in (35,39,51)}
    unit = (sum(v.log() for v in rows[35][:9])/9).exp()
    def mass(row, lo, hi):
        return sum(max(arb(0), min(arb(1),hi*v/unit)-min(arb(1),lo*v/unit)) for v in row)
    results = []
    for left,right,h in intervals:
        lo,hi = (arb(x.numerator)/x.denominator for x in (left,right))
        results.append(mass(rows[h],lo,hi)-mass(rows[35],lo,hi))
    assert all(x > b for x,b in zip(results,map(arb,(".37517",".40010",".38913"))))
    return sum(results)


def verify():
    source["native"]["refresh_geometry"]()
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    events,loss = source["collect_events"](grids)
    one,two = best_two(events,loss)
    assert arb(".55138885") < one < arb(".55138888")
    assert arb(".94082562") < two < arb(".94082565")
    chosen = three_windows(grids[0])
    assert arb("1.16441") < chosen < arb("1.16443")
    print("任意一个或两个不交单端读数的最大强制色权",one.str(12),two.str(12))
    print("同一小壳三个有理窗在两个目标高度要求的总色权",chosen.str(12))


if __name__ == "__main__":
    verify()
