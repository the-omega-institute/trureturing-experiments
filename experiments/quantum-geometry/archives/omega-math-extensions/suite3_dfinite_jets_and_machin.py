from fractions import Fraction as Q
from math import factorial

import sympy as sp
from flint import arb

from certification import Records, ball


def coefficients(n):
    exp = [Q(1)]
    cosine, sine = [Q(1),Q(0)], [Q(0),Q(1)]
    atan = [Q(0),Q(1)]
    for k in range(1,n+1):
        exp.append(exp[-1]/k)
    for k in range(2,n+1):
        cosine.append(-cosine[k-2]/(k*(k-1)))
        sine.append(-sine[k-2]/(k*(k-1)))
        atan.append(-atan[k-2]*Q(k-2,k))
    for k in range(n+1):
        assert exp[k] == Q(1,factorial(k))
        assert cosine[k] == (Q((-1)**(k//2),factorial(k)) if k % 2 == 0 else 0)
        assert sine[k] == (Q((-1)**(k//2),factorial(k)) if k % 2 == 1 else 0)
        assert atan[k] == (Q((-1)**(k//2),k) if k % 2 == 1 else 0)
    return exp,cosine,sine,atan


def evaluate(coefs, at):
    value = 0
    for c in reversed(coefs):
        value = value*at+c
    return value


def jet_identities(records):
    eta,a,b = sp.symbols("eta a b")
    for n in (8,12):
        domain = sp.QQ[a,b]
        modulus = sp.Poly(eta**(n+1),eta,domain=domain)
        def reduce(expr):
            return sp.rem(sp.Poly(expr,eta,domain=domain),modulus).as_expr()

        e,c,s,t = coefficients(n)
        exp, cos, sin, atan = [evaluate(v,eta) for v in (e,c,s,t)]
        cayley_cos = (1-eta**2)*sum((-eta**2)**k for k in range(n//2+1))
        cayley_sin = 2*eta*sum((-eta**2)**k for k in range(n//2+1))
        symbolic = reduce(evaluate(e,a*eta)*evaluate(e,b*eta)-evaluate(e,(a+b)*eta))
        assert symbolic == 0
        def compose(v, at):
            value = 0
            for coeff in reversed(v):
                value = reduce(value*at+coeff)
            return value
        remainders = {
            "exp_inverse":reduce(exp*exp.subs(eta,-eta)-1),
            "exp_addition_symbolic":symbolic,
            "exp_addition_rational":reduce(evaluate(e,eta/2)*evaluate(e,eta/3)-evaluate(e,5*eta/6)),
            "pythagorean":reduce(cos*cos+sin*sin-1),
            "atan_derivative":sp.rem(sp.Poly((1+eta**2)*atan.diff(eta)-1,eta),
                                     sp.Poly(eta**n,eta)).as_expr(),
            "cayley_cos":reduce(compose(c,2*atan)-cayley_cos),
            "cayley_sin":reduce(compose(s,2*atan)-cayley_sin),
        }
        for key, remainder in remainders.items():
            assert remainder == 0
            records.exact(f"jet.{n:02}.{key}", remainder)
        for key, values in zip(("exp","cos","sin","atan"), (e,c,s,t)):
            records.exact(f"jet.{n:02}.coefficients.{key}", values)

    point = Q(1,2)
    expected = (Q(3,5),Q(4,5))
    assert ((1-point**2)/(1+point**2),2*point/(1+point**2)) == expected
    records.exact("cayley.at_half.exact_point", expected)
    for n in (2,4,6,8,12):
        _,c,s,t = coefficients(n)
        atan = evaluate(t,eta)
        angle = 2*evaluate(t,point)
        for label, coefs, exact in zip(("cos","sin"),(c,s),expected):
            # Compute both evaluation after truncation and unrestricted composition
            # of the two finite polynomials at the rational sample point.
            projected = 0
            modulus = sp.Poly(eta**(n+1),eta,domain=sp.QQ)
            for coeff in reversed(coefs):
                projected = sp.rem(sp.Poly(2*atan*projected+coeff,eta,domain=sp.QQ),
                                   modulus).as_expr()
            for mode, val in (("jet",Q(projected.subs(eta,point))),("nested",evaluate(coefs,angle))):
                key = f"cayley.at_half.{n:02}.{label}.{mode}"
                value = ball(val)
                error = ball(val-exact)
                assert (value-ball(exact)).overlaps(error)
                records.exact(key,(val,val-exact))
                records.interval(key,value)
                records.interval(f"{key}.error",error)


def add(u,v):
    return (u+v)/(1-u*v)


def subtract(u,v):
    return (u-v)/(1+u*v)


def atan_bounds(x, terms):
    partial = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(terms))
    next_term = (-1)**terms*x**(2*terms+1)/(2*terms+1)
    return min(partial,partial+next_term),max(partial,partial+next_term)


def machin(records):
    t1 = Q(1,5)
    t2 = add(t1,t1)
    t4 = add(t2,t2)
    t_final = subtract(t4,Q(1,239))
    assert (t2,t4,t_final) == (Q(5,12),Q(120,119),1)
    records.exact("machin.rational_tangent_chain",(t1,t2,t4,t_final))
    previous = 1
    pi = arb.pi()
    records.interval("machin.arb_pi_crosscheck",pi)
    for m in (1,2,4,6,8,17):
        lo5,hi5 = atan_bounds(t1,m)
        lo239,hi239 = atan_bounds(Q(1,239),m)
        lo,hi = 16*lo5-4*hi239,16*hi5-4*lo239
        width = hi-lo
        assert 0 < width < previous and ball(lo) < pi < ball(hi)
        previous = width
        key = f"machin.bracket.{m:02}"
        records.exact(key,(lo,hi,width))
        for name, value in (("lo",lo),("hi",hi),("width",width)):
            records.interval(f"{key}.{name}",ball(value))


if __name__ == "__main__":
    records = Records("suite3")
    jet_identities(records)
    machin(records)
    records.write()
