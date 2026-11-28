"""二十与三十周期格的守恒单边时间反射在整个正方差区间内均含负方向。"""
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import arb, arb_mat, ctx

finite = run_path(str(Path(__file__).with_name("ch39-regge-diagonal-time-reflection.py")))
source = finite["source"]


def finite_inertia(p,g,period,seats):
    # 二阶差分后的零动量为零，避免对原协方差的零模作任何赋值。
    terms = []
    for j in range(1,period):
        t = 2*arb.pi()*j/period
        xx = (1-t.cos())/2
        assert not p(xx).contains(0)
        terms.append((t,(80*xx*g(xx)/p(xx)).real/period))
    cov = {n:sum(weight*(n*t).cos() for t,weight in terms) for n in range(4,2*seats+3)}
    matrix = arb_mat([[cov[i+j] for j in range(2,seats+2)] for i in range(2,seats+2)])
    last, positive = arb(1),0
    for size in range(1,seats+1):
        minor = arb_mat([[matrix[i,j] for j in range(size)] for i in range(size)]).det()
        assert not minor.contains(0)
        positive += int(minor*last>0)
        last = minor
    return positive,seats-positive


def verify():
    c,x,ell,alpha=sp.symbols("c x ell alpha",real=True)
    P,C = source["source_fraction"](c,x,ell)
    source["check_continuation"](x,ell,P,C)
    disc = sp.expand(sp.discriminant(P,x).subs(ell,sp.I*alpha))
    assert sp.Poly(sp.gcd(sp.re(disc),sp.im(disc)),alpha).monic().as_expr()==alpha**4
    bare = sp.cancel(80*x*C.subs(ell,0)/P.subs(ell,0))
    assert sp.cancel(bare-80*x+1280-32000/(x+25))==0
    ctx.prec=1024
    area=4-2*arb(3).sqrt()
    scale=4*arb(5).sqrt()-2*arb(15).sqrt()
    original=area*(1-area)/(8*arb.pi()*scale*arb(5).sqrt())
    for eta in (original,original/100):
        p,g=[source["ball_poly"](poly,x,ell,eta) for poly in (P,C)]
        middle = finite_inertia(p,g,20,7)
        full = finite_inertia(p,g,30,12)
        assert min(middle)>0 and full==(6,6)
        print("系数、二十周期七阶与三十周期十二阶惯性",eta.str(12),middle,full)


if __name__=="__main__":
    verify()
