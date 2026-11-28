"""在热迹混合的凸包中求离十四枚等权态最近的分布。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

peak = run_path(str(Path(__file__).with_name("ch39-fourteen-thermal-maximum.py")))


def profile(levels,t):
    weights = [(-t*x).exp() for x in levels]
    z = [sum(weights[j:j+19]) for j in range(0,len(weights),19)]
    total = sum(z)
    p = [value/total for value in z]
    energy = [sum(x*w for x,w in zip(levels[j:j+19],weights[j:j+19],strict=True))
              for j in range(0,len(weights),19)]
    mean = sum(energy)/total
    return p,[prob*mean-e/total for prob,e in zip(p,energy,strict=True)]


def verify():
    ctx.prec = 160
    heights = [z.imag for z in acb.zeta_zeros(1,36)]
    levels = peak["spectrum"](2,heights)
    left,right = arb("1.1804220068296"),arb("1.1804220068301")
    low,_ = profile(levels,left)
    high,_ = profile(levels,right)
    cap = arb(1)/14
    assert low[13]<cap<high[13]
    p,derivative = profile(levels,left.union(right))
    assert all(x<cap for x in p[:13]) and derivative[13]>0
    alpha = -sum(derivative[:13])/derivative[13]
    assert arb(".393382920")<alpha<arb(".393382923")
    distance = 1-sum(p[:13])-cap
    assert arb(".578003353265")<distance<arb(".578003353268")
    threshold = arb(".3785")
    assert sum(p[:13])+alpha*cap>threshold
    # t<=20 用中性谱的逐项 Weyl 界，t>=20 用精确零模和 1/2 谱隙。
    ratio = arb(999)/1000
    assert (-20*arb("1e-5")).exp()>ratio and 1/(1+18*(-arb(10)).exp())>ratio
    assert (13+alpha)/(1+35*ratio)<threshold
    for charge in (2,1,-4,-3,6):
        spectrum = levels if charge==2 else peak["spectrum"](charge,heights)
        peak["certify_peak_region"](spectrum,alpha,threshold,(1,1.5) if charge==2 else None)
    print("最小总变差距离、唯一热时间、第十四项的对偶权",
          distance.str(13),left.union(right).str(13),alpha.str(12))


if __name__=="__main__":
    verify()
