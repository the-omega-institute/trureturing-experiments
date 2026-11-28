"""由五十条原角亏 Fourier 行复算有限伯努利铰链的静态单边源复极点。"""
from collections import defaultdict
from itertools import permutations
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import acb, acb_poly, arb, ctx

HERE = Path(__file__).resolve().parent
flat = run_path(str(HERE / "ch39-regge-flat-cell.py"))
static = run_path(str(HERE / "ch39-regge-shear-contact-range.py"))
KEEP = [m-1 for m in range(1,16) if m not in (1,2,5,9)]


def level(mask):
    return (mask & 1) - ((mask >> 1) & 1)


def deficit_rows(level_fn=level):
    edges = flat["EDGES"]
    q = sp.Matrix([sp.Rational((j-i)*(5-j+i),5) for i,j in edges])
    # q^T 乘原面积梯度给原面积；原局部 Hessian 已除以 √5。
    parts = [(face, 25 if cosine == 0 else sp.Rational(100,3), list(q.T*block))
             for face,cosine,block in flat["canonical"]()]
    stars = defaultdict(lambda: defaultdict(int))
    weights = {}
    for order in permutations(range(4)):
        vertices = [sum(1 << k for k in order[:j]) for j in range(5)]
        for (i,j,k), factor, angle in parts:
            face = vertices[j]-vertices[i], vertices[k]-vertices[j]
            assert weights.setdefault(face, factor) == factor
            for (a,b), value in zip(edges, angle):
                shift = level_fn(vertices[a])+level_fn(vertices[b])-2*level_fn(vertices[i])
                stars[face][vertices[b]-vertices[a]-1,shift] += value
    assert len(stars)==50
    return stars, weights


def variance_matrix(c):
    stars, weights = deficit_rows()
    coeff = defaultdict(int)
    for face, row in stars.items():
        for (a,r), f in row.items():
            for (b,t), g in row.items():
                coeff[a,b,t-r] += weights[face]*f*g
    assert all(value == coeff[a,b,-e] for (a,b,e),value in list(coeff.items()))
    W = sp.zeros(15)
    for (a,b,e),value in coeff.items():
        W[a,b] += value*sp.chebyshevt(abs(e),c)
    return W


def source_fraction(c, x, ell):
    W = variance_matrix(c)
    H = static["static_hessian"](c)
    gauge = sp.Matrix(15,4,lambda a,j: level(a+1)*(((a+1)>>j)&1))
    assert gauge.extract([0,1,4,8],range(4)).det() != 0
    for matrix in (H,W):
        assert (matrix*gauge).applyfunc(sp.expand) == sp.zeros(15,4)
        for order in ((1,0,2,3),(0,1,3,2)):
            rows = [sum(1 << order[j] for j in range(4) if m & (1<<j))-1
                    for m in range(1,16)]
            assert matrix.extract(rows,rows) == matrix
    wdet = W.extract(KEEP,KEEP).det(method="domain-ge")
    assert sp.factor(wdet-399532621824*(1-c*c)**12*(9-2*c*c)*(35-8*c*c)) == 0

    # 掩码 3 源在两次交换下均为偶，取轨道常量并以 (1,2) 轨道固定规范。
    orbits = [(3,), (4,8), (7,11), (12,), (15,), (5,6,9,10), (13,14)]
    even = sp.Matrix(15,7,lambda a,b: int(a+1 in orbits[b]))
    system = even.T*(H+ell*W)*even
    ratio = sp.cancel(-system[1:,1:].det(method="domain-ge")/system.det(method="domain-ge"))
    response = sp.cancel(ratio.subs(c**2,1-x))
    num,den = sp.fraction(response)
    P, C = sp.cancel(den/x), num/5
    assert sp.cancel(num.subs(x,0)/P.subs(x,0)) == sp.Rational(9,5)
    assert sp.cancel(response.subs(ell,0)-sp.Rational(9,5)/x-sp.Rational(16,5)/(x+25)) == 0
    assert (-P.diff(ell)/P.diff(x)).subs({x:-25,ell:0}) == -sp.Rational(16750,3)
    # 在整个十一维规范商上独立重算一个有理方差系数的单边源响应。
    full = (H+ell*W).subs({c:0,ell:sp.I/250}).extract(KEEP,KEEP)
    direct = -full.inv(method="DM")[KEEP.index(2),KEEP.index(2)]
    assert sp.cancel(response.subs({x:1,ell:sp.I/250})-direct)==0
    return P,C


def check_continuation(x, ell, P, C):
    h,alpha = sp.symbols("h alpha",real=True)
    terms = sp.Poly(P,ell)
    assert terms.degree()==4 and sp.Poly(P,x).LC() == 23040000*ell**4
    real = terms.nth(4)*h*h-terms.nth(2)*h+terms.nth(0)
    imag = terms.nth(1)-terms.nth(3)*h
    result = sp.Poly(sp.cancel(sp.resultant(real,imag,x)/h**2),h)
    assert result.count_roots(0,sp.Rational(1,62500)) == 0
    res = sp.expand(sp.resultant(P,C,x).subs(ell,sp.I*alpha))
    assert sp.Poly(sp.gcd(sp.re(res),sp.im(res)),alpha).monic().as_expr() == alpha**6


def ball_poly(expr, x, ell, eta):
    values = []
    for coefficient in reversed(sp.Poly(expr,x).all_coeffs()):
        value = acb(0)
        for term in sp.Poly(coefficient,ell).all_coeffs():
            value = value*acb(0,eta)+arb(int(term.p))/int(term.q)
        values.append(value)
    return acb_poly(values)


def verify():
    c,x,ell = sp.symbols("c x ell",real=True)
    P,C = source_fraction(c,x,ell)
    check_continuation(x,ell,P,C)
    ctx.prec = 192
    area = 4-2*arb(3).sqrt()
    scale = 4*arb(5).sqrt()-2*arb(15).sqrt()
    eta = area*(1-area)/(8*arb.pi()*scale*arb(5).sqrt())
    assert 0 < eta < arb(1)/250
    p,g = (ball_poly(poly,x,ell,eta) for poly in (P,C))
    roots = p.roots(arb("1e-30"))
    assert len(roots)==3 and sum(z.imag > 0 for z in roots)==2
    pole = next(z for z in roots if z.imag < 0)
    assert arb("-4.759237") < pole.real < arb("-4.759236")
    assert arb("-6.444384") < pole.imag < arb("-6.444383")
    response = 5*g(1)/p(1)
    assert arb("0.3683689") < response.imag < arb("0.3683691")
    print("伯努利系数、掩码三原极点的延续、x=1 单边源响应",
          eta.str(13), pole.str(15), response.str(15))


if __name__=="__main__":
    verify()
