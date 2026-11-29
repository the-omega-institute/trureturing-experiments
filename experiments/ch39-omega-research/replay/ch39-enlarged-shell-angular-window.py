"""按每个整数球壳自己的最短弧与截止弧检验三射线统一窗口。"""
from itertools import combinations
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq


def points(n):
    radius2 = 3*n*n
    out = []
    for x in range(isqrt(radius2)+1):
        for y in range(isqrt(radius2-x*x)+1):
            z2 = radius2-x*x-y*y
            z = isqrt(z2)
            if z*z == z2:
                out.append((x,y,z))
    return out


def angle_ratio(n,sites):
    radius2 = 3*n*n
    limit = (804*n*n)//289
    short,longest,edges = 2*radius2,0,0
    for (x,y,z),(a,b,c) in combinations(sites,2):
        d = 2*(radius2-x*a-y*b-z*c)
        if d<=limit:
            assert d>0
            short,longest,edges = min(short,d),max(longest,d),edges+1
    assert longest>0
    def angle(d):
        return (1-arb(d)/(2*radius2)).acos()
    return (angle(longest)/angle(short))**2,(short,longest,edges)


def verify():
    ctx.prec = 224
    certificate = run_path(str(Path(__file__).with_name("ch39-arbitrary-conductance-crossing-exclusion.py")))
    one = fmpq(1)
    windows = ((490,300,fmpq(3,4)),(1400,385,fmpq(73,100)),(7600,481,fmpq(71,100)))
    for R,N,t in windows:
        count,boundary,lhs,max_scale,alpha = certificate["certify"](
            one,t,site_count=N,radius_sq=R,max_energy="1e17")
        assert boundary<lhs and max_scale<arb("1e13") and alpha<arb(".1171")
        print("角尺度平方下界、站数上限、投影余量",R,N,(lhs-boundary).str(11))
    R17,data17 = angle_ratio(17,points(17))
    assert data17 == (12,804,135) and arb("72.84816")<R17<arb("72.84817")
    tested = 0
    for n in range(1,226):
        sites = points(n)
        N = len(sites)
        if N<109:
            continue
        R,data = angle_ratio(n,sites)
        assert any(N<=cap and R>=floor for floor,cap,_ in windows)
        tested += 1
        if n in (75,225):
            print("球壳参数、站数、最短与最长平方弦和边数、原生角尺度平方",n,N,data,R.str(13))
        if n==75:
            assert N==148 and data==(12,15636,9195)
            assert arb("1418.17820")<R<arb("1418.17821")
            _,_,_,mu,alpha = certificate["certify"](one,fmpq(73,100),site_count=N,radius_sq=1400)
            assert mu<arb("6.278e12") and alpha<arb(".104036")
        if n==225:
            assert N==481 and data[:2]==(20,140820)
            assert arb("7664.2454")<R<arb("7664.2455")
    assert tested==79


if __name__=="__main__":
    verify()
