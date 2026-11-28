"""在同片的原始三角铰链上，直接读取角亏的有限时间反射二次型。"""
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import arb, ctx

root = Path(__file__).parent
time = run_path(str(root/"ch39-regge-reflection-inertia.py"))
source = time["source"]


def curvature_fraction(c,x,ell):
    stars,weights=source["deficit_rows"]()
    face=(4,8)
    row=sp.zeros(15,1)
    for (idx,e),coef in stars[face].items():
        assert coef==stars[face].get((idx,-e),0)
        row[idx]+=coef*sp.chebyshevt(abs(e),c)
    gauge=sp.Matrix(15,4,lambda a,j:source["level"](a+1)*(((a+1)>>j)&1))
    assert (row.T*gauge).applyfunc(sp.expand)==sp.zeros(1,4)
    orbits=[(3,), (4,8), (7,11), (12,), (15,), (5,6,9,10), (13,14)]
    even=sp.Matrix(15,7,lambda a,b:int(a+1 in orbits[b]))
    operator=source["static"]["static_hessian"](c)+ell*source["variance_matrix"](c)
    block=even.T*operator*even
    v=even.T*row
    bordered=block.row_join(v).col_join(v.T.row_join(sp.zeros(1)))
    result=sp.cancel(weights[face]*bordered.det(method="domain-ge")/block.det(method="domain-ge"))
    keep=source["KEEP"]
    q=row.extract(keep,[0]).subs(c,0)
    direct=operator.subs({c:0,ell:sp.I/250}).extract(keep,keep).inv(method="DM")
    assert sp.cancel(result.subs({c:0,ell:sp.I/250})+weights[face]*(q.T*direct*q)[0])==0
    return sp.cancel(result.subs(c,sp.sqrt(1-x)))


def nonzero_on_range(expr,ell,alpha):
    value=sp.expand(expr.subs(ell,sp.I*alpha))
    common=sp.Poly(sp.gcd(sp.re(value),sp.im(value)),alpha)
    assert not common.is_zero
    a=sp.Poly(alpha,alpha)
    while common.eval(0)==0:
        common=common.exquo(a)
    assert common.count_roots(0,sp.Rational(1,250))==0


def verify():
    c,x,ell,alpha=sp.symbols("c x ell alpha",real=True)
    response=curvature_fraction(c,x,ell)
    num,den=response.as_numer_denom()
    P,C=source["source_fraction"](c,x,ell)
    source["check_continuation"](x,ell,P,C)
    Q=sp.cancel(den/P)
    assert sp.degree(Q,x)==2 and sp.Poly(Q,x).LC()==268800*ell**3
    assert sp.degree(num,x)==sp.degree(den,x)==5
    tests=[sp.discriminant(P,x),sp.discriminant(Q,x),sp.resultant(P,Q,x),
           sp.resultant(P,Q.subs(ell,-ell),x),sp.resultant(Q,Q.subs(ell,-ell),x),
           sp.resultant(num,P,x),sp.resultant(num,Q,x)]
    for expr in tests:
        nonzero_on_range(expr,ell,alpha)
    ctx.prec=256
    area=4-2*arb(3).sqrt()
    scale=4*arb(5).sqrt()-2*arb(15).sqrt()
    eta=area*(1-area)/(8*arb.pi()*scale*arb(5).sqrt())
    for coupling,low,high in ((arb(0),"1.368014730e-10","1.368014733e-10"),
                              (eta,"-5.266391992e-9","-5.266391988e-9")):
        n,d=[source["ball_poly"](v,x,ell,coupling) for v in (num,den)]
        form=arb(0)
        for j in range(1,16):
            xx=(1-(2*arb.pi()*j/16).cos())/2
            assert not d(xx).contains(0)
            form+=(-1)**j*xx**2*(n(xx)/d(xx)).real
        assert arb(low)<form<arb(high)
        print("系数、原三角角亏在十六周期格上的反射二次型",coupling.str(12),form.str(14))


if __name__=="__main__":
    verify()
