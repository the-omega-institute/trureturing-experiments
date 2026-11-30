"""四次平滑窗的前九谐波。任意固定延迟的逐带非相干功率对十一处平方谱力的锐误差。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

here = Path(__file__).parent
inv = run_path(str(here/"ch39-rh-prime-two-clock-inversion.py"))
joint = run_path(str(here/"ch39-smoothed-prime-common-source.py"))


def dot(z, w):
    return (z*w.conjugate()).real


def verify():
    model = inv["pair"]["charged"]["equal"]["shell"]()[0]
    bands = inv["band_table"](model)
    [(a,b)] = [(v[41][1],v[43][1]) for axis in bands for v in axis if len(v)>1]
    contrast = 2*a*b/(a*a+b*b)
    assert arb(".017801") < contrast < arb(".017803")
    delta = (arb(43)/41).log()
    clocks = {h:acb(0,acb.zeta_zero(h).imag*delta).exp() for h in joint["heights"]}
    rates = {h:arb(1) for h in clocks}
    for h,(_,ratio) in joint["gw"]["returns"]["expected_ratios"].items():
        rates[h] = arb(ratio,arb(".000001"))**2
    high,other,low = 2183,236,5457
    # 两个最大值相等确定圆盘边界上的方向。一个固定延迟即可达到此方向。
    difference = clocks[high]-clocks[other]
    tangent = difference/abs(difference)
    normal = -1j*tangent
    if normal.real > 0:
        normal = -normal
    v = contrast*normal
    g = {h:r*(1+dot(v,clocks[h])) for h,r in rates.items()}
    assert all(g[h] < g[high] for h in g if h not in (high,other))
    assert all(g[h] > g[low] for h in g if h != low)
    k = g[high]/g[low]
    err = (k-1)/(k+1)
    # 两个最大行的凸组合在此切线上的方向导数等于最小行乘 k。
    alpha = dot(tangent,k*rates[low]*clocks[low]-clocks[other])/abs(difference)
    assert 0 < alpha < 1
    support = clocks[other]+alpha*difference-k*rates[low]*clocks[low]
    assert dot(normal,support)<0
    assert arb(".089827") < err < arb(".089831")
    print("41/43功率对比度",contrast.str(9),"最优归一最坏误差",err.str(7),
          "支持系数",alpha.str(5),"极值编号",high,other,low)


if __name__ == "__main__":
    verify()
