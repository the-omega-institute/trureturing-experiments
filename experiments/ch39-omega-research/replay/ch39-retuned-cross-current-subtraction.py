"""五窗全族相对解耦参考塔的真实左手跨谱一圈下界。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


def log_average(a,b):
    # 区间 [a,b] 上 log 的均值。本程序只在 0<a<b 处调用。
    assert 0<a<b
    return (b*b.log()-a*a.log())/(b-a)-1


def envelopes(x,t):
    readout = (1+x*t).log()
    if t==0 or t==1:
        return readout,readout,readout
    lower = log_average(1-t,1+x*t)-log_average(1-t,arb(1))
    upper = log_average((1+x)*t,1+x*t)-log_average(t,arb(1))
    return readout,lower,upper


def comparison_bounds(gain_cap,lo,hi):
    x_min = [gain_cap*v*v for v in lo]
    x_max = [gain_cap*v*v for v in hi]
    coeff = [arb(v)/333 for v in (67,-25,-25,67,-25,67)]
    mixing = arb(67)/222

    def at(t):
        return [(envelopes(x,t),(1+y*t).log()) for x,y in zip(x_max,x_min,strict=True)]

    def bounds(left,right):
        upper,lower = arb(0),arb(0)
        for c,(l,small_l),(r,small_r) in zip(coeff,left,right,strict=True):
            upper += c*(r[0] if c>0 else small_l)+mixing*(r[0]-l[1])
            lower += c*(small_l if c>0 else r[0])+mixing*(l[0]-r[2])
        return lower,upper

    subdivision = 128
    prev = at(arb(0))
    bottom,top = arb(0),arb(0)
    def absorb(t):
        nonlocal prev,bottom,top
        nxt = at(t)
        lower,upper = bounds(prev,nxt)
        bottom = min(bottom,lower.lower())
        top = max(top,upper.upper())
        prev = nxt
    for level in range(-48,0):
        for j in range(subdivision):
            absorb(arb(2)**level*(1+arb(j)/subdivision))
    absorb(arb(1))

    return bottom,top


def verify():
    ctx.prec = 192
    root = Path(__file__).resolve().parent
    data = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    order = (0,3,4,1,5,2)
    lo = [arb(data["CENTERS"][i])-arb(data["WIDTHS"][i]) for i in order]
    hi = [arb(data["CENTERS"][i])+arb(data["WIDTHS"][i]) for i in order]
    assert all(u<v for u,v in zip(hi[:-1],lo[1:],strict=True))
    # 两种曲率无关的欧氏图行列式余项由同一绝对收缩常数控制。
    spring = arb(1200000)
    length = arb("5.8154")
    loop = 16/(arb(2).exp()*length**2*spring**2)
    assert 3*loop/(1-loop)<arb("1e-12")
    error = arb("1e-10")
    cases = [(label,arb(".03")/lo[i]**2) for i,label in enumerate("udscbt") if i>0]
    cases.append(("只许粲顶",arb(27902)/(1271000*lo[-1]**2)))
    ceilings = map(arb,("3.56705","2.12332","1.25492",".80316",".005568",".004091"))
    for (label,gain_cap),ceiling in zip(cases,ceilings,strict=True):
        bottom,top = comparison_bounds(gain_cap,lo,hi)
        bound = (arb("4.5")*(top-bottom)+error)/(2*arb.pi())
        gap = arb("3.66403")-bound
        print(label,"标量包络",bottom.str(12),top.str(12),"允许的最大下降、剩余缺口",
              bound.str(14),gap.str(14))
        assert bound<ceiling and gap>arb(".09698")



if __name__=="__main__":
    verify()
