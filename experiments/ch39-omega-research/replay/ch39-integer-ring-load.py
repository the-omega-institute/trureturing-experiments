"""大圆 Berry 频格上的无耗散标量结点负载与五个实际零点窗。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def scaled_floor(value):
    return int((10**8*value).lower().floor().unique_fmpz())


def single_pole_strips(needed, h, eps, pole):
    # A=(K-m*p²)/p。每条分支分别包住 A 的常数、质量系数与振子权系数。
    lo, hi = h-eps, h+eps
    bands = None
    for i in range(32):
        t = (lo+2*eps*i/32).union(lo+2*eps*(i+1)/32)
        values = [t*x/pole for x in needed(t)]
        bands = values if bands is None else [a.union(b) for a,b in zip(bands,values,strict=True)]

    def coefficients(t):
        diff = (t-pole)*(t+pole)
        return diff/pole, -t*t/(pole*diff)

    low_coeffs, high_coeffs = coefficients(lo), coefficients(hi)
    return [(tuple(scaled_floor(x) for x in (band,*low_coeffs)),
             tuple(-scaled_floor(-x) for x in (band,*high_coeffs))) for band in bands]


def feasible(strips, *, weight_min=None, weight_max=None):
    # 消去同一自由截距。所得 a*m+b*w<=c 连同 m,w>=0 只含整数。
    upper_w, lower_w, one_variable = [], [(0,-1,0)], [(-1,0)]
    if weight_min is not None:
        numerator, denominator = weight_min
        lower_w.append((0,-denominator,-numerator))
    if weight_max is not None:
        numerator, denominator = weight_max
        upper_w.append((0,denominator,numerator))
    for (low,_),(_,high) in product(strips, repeat=2):
        a, b, c = low[1]-high[1], low[2]-high[2], high[0]-low[0]
        if b > 0:
            upper_w.append((a,b,c))
        elif b < 0:
            lower_w.append((a,b,c))
        else:
            one_variable.append((a,c))
    for p,q,r in upper_w:
        for a,b,c in lower_w:
            one_variable.append((q*a-b*p,q*c-b*r))

    # 用交叉相乘比较有理数，分母始终取正。
    low, high = (0,1), None
    for a,c in one_variable:
        if a == 0:
            if c < 0:
                return False
        elif a > 0:
            if c*low[1] < low[0]*a:
                return False
            if high is None or c*high[1] < high[0]*a:
                high = (c,a)
        else:
            if high is not None and (-c)*high[1] > high[0]*(-a):
                return False
            if (-c)*low[1] > low[0]*(-a):
                low = (-c,-a)
    return True


def verify():
    root = Path(__file__).resolve().parent
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    data = run_path(str(root/"ch39-uniform-port-resonances.py"))["branch_data"]
    centers = {n: acb.zeta_zero(n).imag for n in range(11428,11435)}
    eps = arb(".005")
    interval = (centers[11431]-eps).union(centers[11432]+eps)
    assert arb("11089.5") < interval < arb("11090.5")
    assert centers[11431]+eps < 11090 < centers[11432]-eps

    def needed(t):
        c, s, labels = data(modes, t)
        assert not s.contains(0)
        return [(lam-c)/s for lam in labels]

    for n, sign in ((11431,-1),(11432,1)):
        lo = centers[n]-eps
        for k in range(16):
            t = (lo+eps*k/8).union(lo+eps*(k+1)/8)
            assert all(sign*x > 0 for x in needed(t))
    prefixes = [()]
    for n in range(11429,11433):
        strips = single_pole_strips(needed, centers[n], eps, 11090)
        prefixes = [(*prefix,s) for prefix in prefixes for s in strips if feasible((*prefix,s))]
        print(n, "仅有整数模 11090 时仍可能的分支前缀数", len(prefixes))
    assert not prefixes

    def residuals(t):
        x = arb(5543850)/t-arb(".045")*t
        for pole, weight in ((11090,arb("1.4")), (11089,arb(".85"))):
            assert not (t-pole).contains(0)
            x += weight*t/((t-pole)*(t+pole))
        return [x-target for target in needed(t)]

    for n, label in ((11429,4),(11430,5),(11431,4),(11432,2),(11433,5)):
        h = centers[n]
        lo, hi = (residuals(t)[label] for t in (h-eps,h+eps))
        assert lo*hi < 0
        print(n, "五窗构造同分支两端", lo.str(9), hi.str(9))
    for n in (11428,11434):
        lo = centers[n]-eps
        for i in range(32):
            t = (lo+eps*i/16).union(lo+eps*(i+1)/16)
            assert all(not x.contains(0) for x in residuals(t))
        print(n,"整窗排除")


if __name__ == "__main__":
    verify()
