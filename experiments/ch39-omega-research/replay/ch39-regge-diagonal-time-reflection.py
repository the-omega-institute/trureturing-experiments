"""十二周期格上掩码三边的三片反射见证，含方差系数的首次变号。"""
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import arb, ctx

source = run_path(str(Path(__file__).with_name("ch39-regge-bernoulli-static-pole.py")))


def complex_parts(expr, ell, y):
    # 在 ell=i*eta 下分离实部与除去 eta 的虚部，y=eta^2。
    terms = sp.Poly(expr,ell).terms()
    return [sum((-1)**((i-j)//2)*coef*y**((i-j)//2)
                for (i,),coef in terms if i%2==j) for j in (0,1)]


def reflection_polynomials(P,C,x,ell,y):
    pr,pi = complex_parts(P,ell,y)
    cr,ci = complex_parts(C,ell,y)
    num = 80*x*(cr*pr+y*ci*pi)
    den = pr**2+y*pi**2
    domain = sp.QQ.frac_field(y)
    def poly(expr):
        return sp.Poly(expr,x,domain=domain)
    # j=1,5 的两个不等价 x 是这个有理二次式的共轭根。
    pair = poly(x**2-x+sp.Rational(1,16))
    rem = (poly(num).rem(pair)*poly(den).rem(pair).invert(pair)).rem(pair)
    total = -2*(rem.nth(1)+2*rem.nth(0))
    nodes = ((sp.Rational(1,4),2),(sp.Rational(1,2),-2),(sp.Rational(3,4),2),(sp.S.One,1))
    for node,weight in nodes:
        total += weight*sp.cancel(num.subs(x,node)/den.subs(x,node))
    return [sp.Poly(v,y) for v in sp.cancel(total/12).as_numer_denom()]


def verify():
    ctx.prec=192
    c,x,ell,y=sp.symbols("c x ell y",real=True)
    P,C=source["source_fraction"](c,x,ell)
    num,den=reflection_polynomials(P,C,x,ell,y)
    cap=sp.Rational(1,250)**2
    assert (num.degree(),den.degree())==(22,23)
    assert num.eval(0)/den.eval(0)==sp.Rational(160,71737662789)
    assert num.count_roots(0,cap)==1 and den.count_roots(0,cap)==0
    left,right=[sp.Rational(i,10**14)**2 for i in (65287323367,65287323368)]
    assert num.eval(left)/den.eval(left)>0 and num.eval(right)/den.eval(right)<0

    area=4-2*arb(3).sqrt()
    scale=4*arb(5).sqrt()-2*arb(15).sqrt()
    eta=area*(1-area)/(8*arb.pi()*scale*arb(5).sqrt())
    assert arb("0.00065287323368")<eta<arb(1)/250
    p,g=[source["ball_poly"](poly,x,ell,eta) for poly in (P,C)]
    form=arb(0)
    for j in range(1,12):
        xx=(1-(2*arb.pi()*j/12).cos())/2
        assert not p(xx).contains(0)
        form+=(-1)**j*(80*xx*g(xx)/p(xx)).real/12
    assert arb("-3.016366e-7")<form<arb("-3.016365e-7")
    print("零方差反射二次型",num.eval(0)/den.eval(0))
    print("三片见证唯一变号系数 (0.00065287323367, 0.00065287323368)")
    print("原系数与三片反射二次型",eta.str(15),form.str(16))


if __name__=="__main__":
    verify()
