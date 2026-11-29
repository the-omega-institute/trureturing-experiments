"""迹刚度归一后的轨道响应，以及匹配任意有限弱场阶数的正磁面作用。"""
from fractions import Fraction as Q
from math import gcd, prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

spectrum = run_path(str(Path(__file__).with_name("ch39-eleventh-order-orbital-response.py")))


def moments(stiffness, count):
    return [sum(value*k**(2*j) for k,value in stiffness.items()) for j in range(count)]


def matched(count, first):
    ks = [1]+list(range(first,first+count))
    signed = {k:Q(1,prod(k*k-l*l for l in ks if l!=k)) for k in ks}
    positive = {k:v for k,v in signed.items() if signed[k]*signed[1]>0}
    negative = {k:-v for k,v in signed.items() if signed[k]*signed[1]<0}
    for measure in (positive,negative):
        total = sum(measure.values())
        for k in measure:
            measure[k] /= 2*total
        for k in (first,first+1):
            measure[k] = measure.get(k,0)+Q(1,4)
    return positive,negative


def verify():
    unit = Q(1,60)
    assert spectrum["four_step"](unit) == Q(80000,17493)
    with ctx.workprec(160):
        lower,upper = spectrum["clock_bounds"](unit)
        assert arb("2.91931")<lower and upper<arb("7.70960")
        values = [spectrum["coefficient"](acb.zeta_zero(n).imag,unit) for n in range(2346312,2346345)]
        assert all(arb("3.01524")<v<arb("7.53886") for v in values)
        print("书中强弱与超荷比归一后双钟全相位系数界", lower, upper)
    for count in range(1,15):
        for first in (2,3,7,19):
            a,b = matched(count,first)
            assert moments(a,count) == moments(b,count) and sum(a.values()) == 1
            assert min(a)==1 and min(b)>=first
            assert min(a.values())>0 and min(b.values())>0
            assert gcd(*a)==gcd(*b)==1
    a,b = matched(2,2)
    assert a=={1:Q(5,16),2:Q(1,4),3:Q(7,16)}
    assert b=={2:Q(3,4),3:Q(1,4)}
    assert moments(a,2)==[1,Q(21,4)]
    print("二、四阶均相同的面作用，本原谐波刚度权分别为 5/16 和 0。")


if __name__=="__main__":
    verify()
