"""真实壳角的可分割质量源与任意圆周对称跳跃的统一上界。"""
from fractions import Fraction
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

shell = run_path(str(Path(__file__).with_name("ch39-shell-shortest-flux.py")))


def construction():
    walk = (14, 6, 7, 8, 14, 9, 6, 13, 14)
    a, b = shell["path_phase"](walk)
    n = isqrt(a*a + 3*b*b)
    assert n*n == a*a+3*b*b
    cosine = arb(a)/n
    assert arb(".999999") < cosine < 1
    r = 4*cosine**2
    s = (r-1)**2

    def residual(x):
        return 1-x**s-3*(x-x**r)

    lo, hi = arb(1)/3, arb(2)/5
    assert 3 < r < 4 and residual(lo) > 0 and residual(hi) < 0
    for _ in range(120):
        mid = (lo+hi)/2
        value = residual(mid)
        assert not value.contains(0)
        if value > 0:
            lo = mid
        else:
            hi = mid
    x = lo.union(hi)
    amplitude = (1-x**s)/2
    ref = x-amplitude/3
    assert (ref-x**r-amplitude/3).contains(0)
    u = 1/(2*(1+cosine))
    v = (1+2*cosine)**2*u
    plus_half = amplitude*(1+ref)/(2*(x**u-ref*x**v))
    minus_half = plus_half*x**v+amplitude/2
    assert 0 < ref < 1 and 0 < plus_half < 1 and 0 < minus_half < 1
    positive = [-x.log()/(2*(1-cosine**2)), -plus_half.log()/2]
    reference = [-2*ref.log()/3, -minus_half.log()/2]
    assert min(*positive, *reference)>0
    cheb = [arb(1),cosine]
    for _ in range(5):
        cheb.append(2*cosine*cheb[-1]-cheb[-2])
    for q, c, dim in zip((1,4,2,3,6),(3,-1,1,-1,-2),(6,3,3,2,1)):
        parity = 1-(-1)**q
        tplus = (-positive[0]*(1-cheb[q])-positive[1]*parity).exp()
        tminus = (-reference[0]*(0 if q%3==0 else arb(3)/2)-reference[1]*parity).exp()
        assert abs(tminus-tplus+amplitude*c/dim) < arb("1e-25")
    assert arb(".49996260") < amplitude < arb(".49996261")
    print("八步闭路实部、可达倍率", Fraction(a,n), amplitude.str(16))


def universal_bound():
    # 假设 a≥0.499963，逐步传播 T₊(2) 的严格下界，最终得到 T₋(6)>1。
    trial = arb(499963)/1000000
    lower = trial/3
    for step in range(1,9):
        fourth = trial/3+lower**4
        sixth = 2*trial+lower**9
        if step == 8:
            assert sixth > 1
        else:
            assert 0 < fourth < 1 and 0 < sixth < 1
            lower = (trial/3+(-((-fourth.log()).sqrt()+(-sixth.log()).sqrt())**2).exp()).lower()
    print("对任意圆周跳跃，倍率 0.499963 会迫使六荷参考乘子大于一", sixth.str(12))


if __name__ == "__main__":
    ctx.prec = 320
    construction()
    universal_bound()
