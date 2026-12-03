"""Exact six-observation collision using SymPy and python-flint's real balls."""
from flint import arb, ctx
import sympy as sp

ctx.prec = 256
z, p, q, r = sp.symbols("z p q r")
g = sp.Poly.from_list([82944,-414720,714688,-483808,120828,-12208,407,1], z)
q_ints = [-77000470718976, 375029756580096, -615234210207968,
          371036689265408, -66700638464182, 4344750719457, -122637559003]
q_den = 92101432012
q_poly = sp.Poly.from_list(q_ints, z, domain=sp.QQ) / q_den

def trace_middle(p, q, r):
    trace = (r + p - 2*p*q) / (1 + q - 2*p*p)
    return trace, 2*(trace*p - q)

def square_third(p, q):
    return 4*p*p*q - 3*p*p - 2*q**3 - 2*q*q + q + 1

def advance(h, trace, middle):
    return trace*(h[-1]+h[-3]) - middle*h[-2] - h[-4]

def collision_remainders():
    t, m = trace_middle(p, q, r)
    h = [1, p, q, r]
    for sign in (-1, 1, -1):
        h.append(sp.cancel(advance(h, t, m)))
        residual = sp.together(h[-1] - sign*h[-1].subs(r, -r)).as_numer_denom()[0]
        if sign == 1:
            residual = sp.cancel(residual/r)
        polynomial = sp.Poly(residual, r)
        assert all(i % 2 == 0 for (i,), _ in polynomial.terms())
        residual = sum(c*square_third(p, q)**(i//2) for (i,), c in polynomial.terms())
        polynomial = sp.Poly(residual, p)
        assert all(i % 2 == 0 for (i,), _ in polynomial.terms())
        residual = sum(c*z**(i//2) for (i,), c in polynomial.terms())
        exact = sp.rem(residual.subs(q, q_poly), g.as_expr(), z)
        assert exact == 0
    return [0, 0, 0]

def root_ball():
    lower, upper = sp.Rational(76571038,10**9), sp.Rational(76571046,10**9)
    assert g.count_roots(lower,upper) == 1
    a, b = sp.refine_root(g.as_expr(), lower, upper, eps=sp.Rational(1,10**45))
    return (arb(int(a.p))/int(a.q)).union(arb(int(b.p))/int(b.q))

def model(p, q, r):
    t, m = trace_middle(p, q, r)
    s, product = t/2, (m-2)/4
    delta = (s*s-4*product).sqrt()
    x, y = (s-delta)/2, (s+delta)/2
    weight = (y-p)/(y-x)
    assert -1 < x and x < p and p < y and y < 1 and 0 < weight and weight < 1
    h = [1,p,q,r]
    for _ in range(4):
        h.append(advance(h,t,m))
    tx, ty = [arb(1),x], [arb(1),y]
    for k in range(2,8):
        tx.append(2*x*tx[-1] - tx[-2])
        ty.append(2*y*ty[-1] - ty[-2])
        assert (weight*tx[k]+(1-weight)*ty[k]).overlaps(h[k])
    return x,y,weight,h[-1]

if __name__ == "__main__":
    print("exact collision remainders for lags 4, 5 and 6", collision_remainders())
    root = root_ball()
    first = root.sqrt()
    second = arb(0)
    for coefficient in q_ints:
        second = second*root + coefficient
    second /= q_den
    third = square_third(first, second).sqrt()
    assert 1+second-2*root > 0 and third > 0
    absolute = []
    for sign in (1,-1):
        x,y,weight,h7 = model(first,second,sign*third)
        print("sign, plane cosines, first weight, signed h7", sign, x, y, weight, h7)
        absolute.append(abs(h7))
    assert absolute[1] > arb(676)/1000 and absolute[1] < arb(677)/1000
    assert absolute[0] > arb(60)/1000 and absolute[0] < arb(61)/1000
    print("six absolute lags agree and the seventh separates")
