"""从首枚起，以有限素数符号和全动量认证找首次费米与希格斯不一致。"""
from fractions import Fraction
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent


def verify():
    # 旧矩阵模块在导入时建立第35枚的默认参考，此次不取用该参考。
    probe = acb.zeta_zero

    def reference_only(index):
        assert index == 35
        return probe(index)

    with patch.object(acb,"zeta_zero",reference_only), patch.object(acb,"zeta_zeros",side_effect=AssertionError):
        scan = run_path(str(ROOT/"ch39-overlap-10995-intermediate-momentum.py"))
    with patch.object(acb,"zeta_zero",side_effect=AssertionError), patch.object(acb,"zeta_zeros",side_effect=AssertionError):
        verify_boxes(scan)


def verify_boxes(scan):
    grid = run_path(str(ROOT/"ch39-holdout64-finite-prime-dyadic-ground.py"))
    hardy = run_path(str(ROOT/"ch39-prime-hardy-gram-gauge.py"))
    ctx.prec = 192
    assert hardy["N"]==4096 and hardy["M"]==32

    @cache
    def sign(q):
        return hardy["sign"](grid["real"](q))

    assert grid["count"](10)==0 and grid["count"](51)==10
    depth, boxes = grid["initial_boxes"](10,51,10,sign)
    assert len(boxes)==10
    rates=scan["higgs"]["regge"]["native"]
    a,b=rates["a"],rates["b"]
    assert 8*(a+b)<8
    trig=[(2*arb.pi()*j/13).sin_cos() for j in range(13)]
    modes=[(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
           if k<=tuple(-i%13 for i in k)]
    floors=(".100",".14",".106",".109",".176",".119",".104",".122",".131",".099")
    print("整数网格二分深度",depth,flush=True)
    for n,(lo,hi) in enumerate(boxes,1):
        while hi-lo>Fraction(1,2**30):
            mid=(lo+hi)/2
            if sign(lo)==sign(mid):
                lo=mid
            else:
                hi=mid
        assert sign(lo)*sign(hi)<0 and hi-lo==Fraction(1,2**30)
        label,k,gap,margin,_ = grid["certify"](lo,hi,a,b,trig,modes)
        assert label!="zero" and gap>0 and margin>0
        fermion=k if n<10 else (4,5,9,8)
        center=grid["real"]((lo+hi)/2)
        radius=grid["real"]((hi-lo)/2)
        best,others=scan["scan"](center,radius,{fermion},arb(floors[n-1]))
        print(n,"希格斯与费米最低动量、费米最低上界与其他下界",
              k,fermion,best.str(11),others.str(11),flush=True)
        if n==10:
            assert k==(3,9,9,4) and fermion!=k
            terms=scan["source"]["noncommuting_terms"](center)
            for j in (k,fermion):
                bot,top=scan["exact"](j,terms)
                print("第10枚候选奇异值整盒区间",j,(bot-1000*radius).str(15),(top+1000*radius).str(15))
            assert gap>0 and best<arb(".02404") and others>arb(".09899")
            print("第10枚的区间分子、共同分母、希格斯峰隙与凝聚余量",
                  lo*2**30,hi*2**30,2**30,gap.str(13),margin.str(13),flush=True)
    print("有限素数Hardy符号调用总数",sign.cache_info().currsize,flush=True)


if __name__=="__main__":
    verify()
