"""实际零点向平滑中点作连续位移时，原壳素数二单窗的一阶响应与非线性余项。"""
import json
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

here = Path(__file__).resolve().parent
midpoint = run_path(str(here/"ch39-smooth-midpoints-global-shell.py"))
base = midpoint["window"]


def verify():
    ctx.prec = 160
    heights = (here/"ch39-prime-two-zero-heights.u96be").read_bytes()
    codes = json.loads((here/"ch39-prime-two-frequencies.json").read_text())
    assert len(heights)//12==72152 and sum(n for _,n,_ in codes)==171
    rows = [(arb(q)/2**100+arb(0,arb(1)/2**101),n) for _,n,q in codes]
    shift = sum(base["nonprime"](f)*n for f,n in rows)/171
    baseline = smooth_end = shift
    slope = arb(0)
    position_moment = arb(0)
    max_displacement = arb(0)
    # 固定前72151对，位置在真实谱与上升支平滑中点之间作仿射插值。
    for n in range(1,72152):
        k = int.from_bytes(heights[12*(n-1):12*n],"big")
        t = arb(k)/2**80+arb(0,arb(1)/2**81)
        g = midpoint["first_midpoint"]() if n==1 else midpoint["control"]["smooth"](n)
        displacement = abs(g-t)
        position_moment += displacement**22
        max_displacement = max(max_displacement,displacement.upper())
        x = t/384
        sinc = x.sinc()
        weight = 2*sinc**12
        weight_prime = sinc**11*(x.cos()-sinc)/(16*x)
        cos_sum = sum(m*(f*t).cos() for f,m in rows)/171
        sin_sum = sum(m*f*(f*t).sin() for f,m in rows)/171
        baseline -= weight*cos_sum
        slope -= (g-t)*(weight_prime*cos_sum-weight*sin_sum)
        smooth_end -= 2*(g/384).sinc()**12*sum(m*(f*g).cos() for f,m in rows)/171
    change = smooth_end-baseline
    nonlinear = change-slope
    fraction = slope/change
    # 实轴上 G 为带限测度的傅里叶积分，22 阶导数模受 2(log2+B)^22 控制。
    frequency_bound = arb(2).log()+arb(1)/32
    taylor_error = 2*frequency_bound**22*position_moment/factorial(22)
    assert max_displacement < 1 and taylor_error < arb("3.3e-24")
    print("72151 枚的最大位移及任意插值基点的二十一次余项界",
          max_displacement.str(12),taylor_error.str(12))
    assert arb(".4649664") < slope < arb(".4649666")
    assert arb(".5374393") < change < arb(".5374394")
    assert arb(".07247") < nonlinear < arb(".07248")
    assert arb(".8651") < fraction < arb(".8653")
    print("同编号位置扰动的一阶项、真实改变量、超出一次项的余量及一次占比",
          *(x.str(13) for x in (slope,change,nonlinear,fraction)))


if __name__=="__main__":
    verify()
