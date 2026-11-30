"""由有理端点计数和有限素数 Euler–Maclaurin 符号恢复两个目标及参考零点。"""
from fractions import Fraction as F
from functools import cache
from math import isqrt
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
DEN = 2**48


def exact(q):
    return arb(q.numerator)/q.denominator


def sieve(cutoff):
    factors=list(range(cutoff+1))
    for p in range(2,isqrt(cutoff)+1):
        if factors[p]==p:
            for k in range(p*p,cutoff+1,p):
                if factors[k]==k:
                    factors[k]=p
    return factors


def isolate(edges, first_number, cutoff, order, hardy, b):
    factors=sieve(cutoff)
    logs={p:arb(p).log() for p in range(2,cutoff+1) if factors[p]==p}
    tmax=exact(edges[-1])
    # |(s)_(2M)| 在本段上随正 t 增；该数统一控制全部试探点的 EM 余项。
    smax=acb(arb(1)/2,tmax)
    rising=acb(1)
    for k in range(2*order):
        rising*=smax+k
    tail=abs(b[order-1])*abs(rising)*arb(cutoff)**(arb(1)/2-2*order)/(2*order-arb(1)/2)
    margin=arb(1)
    @cache
    def sign(q):
        nonlocal margin
        value=hardy(exact(q),order,cutoff=cutoff,prime_logs=logs)
        assert value>0 or value<0
        margin=min(margin,abs(value).lower())
        return 1 if value>0 else -1

    lower=exact(edges[0]).zeta_nzeros().unique_fmpz()
    upper=exact(edges[-1]).zeta_nzeros().unique_fmpz()
    assert lower==first_number-1 and upper==lower+len(edges)-1
    intervals={}
    with patch.dict(hardy.__globals__,{"N":cutoff,"spf":factors}):
        signs=[sign(t) for t in edges]
        assert all(x*y==-1 for x,y in zip(signs,signs[1:]))
        for n,(left,right) in enumerate(zip(edges,edges[1:]),first_number):
            while (right-left)*DEN>1:
                mid=(left+right)/2
                if sign(mid)==sign(left):
                    left=mid
                else:
                    right=mid
            assert (right-left)*DEN==1 and sign(left)*sign(right)==-1
            assert (left*DEN).denominator==1
            intervals[n]=(left,right)
    print("端点计数",lower,upper,"粗网格符号",signs,"素数个数、末个素数、截止和阶数",
          len(logs),max(logs),cutoff,order,"复用后实际符号次数",sign.cache_info().currsize,
          "尾上界",tail.upper().str(11),"全部符号绝对值下界",margin.str(12))
    return intervals


def verify():
    source=run_path(str(ROOT/"ch39-prime-hardy-gram-gauge.py"))
    ctx.prec=256
    args=source["hardy"],source["berns"]
    data=isolate([F(223,2),F(112)],35,64,32,*args)
    data.update(isolate([F(39046),F(156185,4),F(78093,2)],48067,10240,48,*args))
    theta0=(1-arb(244)/1734).acos()
    speeds=[(1-arb(d)/1734).acos()-theta0 for d in (724,804)]
    for n,(left,right) in data.items():
        height=exact(left).union(exact(right))
        angles=[]
        for speed in speeds:
            angle=speed*height
            turns=(angle/(2*arb.pi())+arb(1)/2).floor().unique_fmpz()
            assert turns is not None
            phase=angle-2*arb.pi()*int(turns)
            assert -arb.pi()<phase<arb.pi()
            angles.append(phase)
        midpoints=[v.mid() for v in angles]
        # 误差以相位盒内任一点到真实中心的最坏距离计，故用直径。
        widths=[2*v.rad().upper() for v in angles]
        assert max(widths)<arb("1.67e-15") and max(v.upper() for v in speeds)<arb(".47")
        if n != 35:
            for radius in ("1e-8","0.00000221","0.00002082","0.006"):
                assert max(widths)+arb(radius)*arb(".9999998")<arb(radius)
        print(n,"高度左分子",int(left*DEN),"分母",DEN,"双角中点",*[v.str(19) for v in midpoints],
              "双角直径上界",*[v.str(12) for v in widths])
    return data


if __name__=="__main__":
    with patch.object(acb,"zeta_zero",side_effect=AssertionError("编号高度已禁用")),\
         patch.object(acb,"zeta_zeros",side_effect=AssertionError("编号高度批量入口已禁用")),\
         patch.object(acb,"zeta",side_effect=AssertionError("符号必须来自有限素数求和")):
        verify()
