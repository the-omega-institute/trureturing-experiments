"""在全部允许的荷与热时间上隔离前十四枚的最大热占据。"""
from functools import lru_cache
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

source = run_path(str(Path(__file__).with_name("ch39-fourteen-thermal-occupation.py")))


def spectrum(charge,heights):
    levels = []
    for height in heights:
        eigen = source["shell"]["laplacian"](charge,height).eig(multiple=True)
        assert len(eigen)==19 and all(z.real>0 and z.imag.contains(0) for z in eigen)
        levels.extend(z.real for z in eigen)
    return levels


def certify_peak_region(levels,fourteenth_weight,threshold,window):
    """证明加权占据仅可能在 window 超出阈值，并在那里有严格凹的对数胜算。"""
    split = 14*19
    assert fourteenth_weight>=0 and fourteenth_weight<=1
    ground_gap = min(x.lower() for x in levels[:split])-min(x.upper() for x in levels[split:])
    assert ground_gap>0 and split*(-512*ground_gap).exp()<threshold/(1-threshold)

    @lru_cache(maxsize=256)
    def sums(t,order=0):
        weights = [(-arb(t)*x).exp() for x in levels]
        values = []
        for k in range(order+1):
            last = sum(weights[13*19:split])
            values.append((sum(weights[:13*19])+fourteenth_weight*last,
                           sum(weights[split:])+(1-fourteenth_weight)*last))
            if k<order:
                weights = [w*x for w,x in zip(weights,levels,strict=True)]
        return values

    def exclude(left,right):
        inside = sums(left)[0][0]
        outside = sums(right)[0][1]
        if inside/(inside+outside)<threshold:
            return
        mid = (left+right)/2
        assert mid!=left and mid!=right
        exclude(left,mid)
        exclude(mid,right)

    def log_odds_derivatives(left,right):
        lo,hi = sums(right,2),sums(left,2)
        mean,variance = [],[]
        for g in (0,1):
            z,first,second = [lo[k][g].union(hi[k][g]) for k in range(3)]
            mu = first/z
            mean.append(mu)
            variance.append(second/z-mu**2)
        return mean[1]-mean[0],variance[0]-variance[1]

    def concave(left,right):
        if log_odds_derivatives(left,right)[1]<0:
            return
        mid = (left+right)/2
        assert mid!=left and mid!=right
        concave(left,mid)
        concave(mid,right)

    if window is None:
        exclude(0,512)
    else:
        left,right = window
        exclude(0,left)
        exclude(right,512)
        concave(left,right)
    return sums,log_odds_derivatives


def verify():
    ctx.prec = 160
    heights = [z.imag for z in acb.zeta_zeros(1,36)]
    threshold = arb(".4525")
    # 中性荷各高度的热迹之比至少为 4/5，见同谱的星图与扰动证书。
    assert arb(14)/(14+22*arb(4)/5) < threshold
    for charge in (1,-4,2,-3,6):
        sums,derivatives = certify_peak_region(spectrum(charge,heights),arb(1),threshold,
                                               (3,4) if charge==2 else None)
        if charge!=2:
            continue
        # 两个端点是精确有理数，用字符串传给 Arb。
        left,right = "3.405836519380","3.405836519383"
        assert derivatives(left,left)[0]>0 and derivatives(right,right)[0]<0
        inside_lo,outside_lo = sums(right)[0]
        inside_hi,outside_hi = sums(left)[0]
        floor = inside_lo/(inside_lo+outside_hi)
        ceiling = inside_hi/(inside_hi+outside_lo)
        assert floor>arb(".452813334469") and ceiling<arb(".452813334472")
        print("唯一取等的荷和热时间，最大占据的严格区间",charge,(left,right),
              (floor.lower().str(15),ceiling.upper().str(15)))


if __name__=="__main__":
    verify()
