"""Independent finite supporting checks of the integrated period obstruction.

Written mathematics and directed finite arithmetic, not Lean acceptance and
not acquisition of any physical root. The analytic proof supplies the Cauchy
and complete-source BBLS radii used below.
"""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import json
import math
import time

from flint import acb, arb, ctx
from sympy import Function, I as SI, Symbol, bernoulli, diff, log, pi as spi, simplify

ctx.prec = 640
HERE = Path(__file__).resolve().parent
counts = Counter()
pi = arb.pi()
I = acb(0, 1)
kappa = (2*pi).log()-arb.const_euler()


def check(ok, key):
    assert ok, key
    counts[key] += 1


def rat(x):
    x = Fraction(x)
    return arb(x.numerator)/x.denominator


def divs(n):
    return sum(n % k == 0 for k in range(1, n+1))


def complete_phi(x):
    x = Fraction(x) % 1
    q = x.denominator
    result = arb(0)
    for j in range(1, q+1):
        u = (j*x) % 1
        b = u*u-u+Fraction(1, 6)
        result += rat(b)*arb(2).zeta(rat(Fraction(j, q)))
    return result/q**2


def bbls(delta):
    d = rat(delta)
    main = d.log()+kappa-1-d/2
    err = 7*pi*pi*d*d/81
    return main, err


def g_coefficients(K):
    # The exact Bettin--Conrey a_m formula at printed page 220,
    # converted independently from psi to g_0.
    def b(n):
        return rat(Fraction(bernoulli(n)))*arb(n).zeta()/n
    bb = {n: b(n) for n in range(2, K+1)}
    rr = [arb(-1), arb(-1)/2]
    for n in range(2, K+1):
        aa = rat(Fraction(1, n*(n+1)))+2*bb[n]
        aa += 2*sum((math.comb(n-1,j)*bb[j+2]
                     for j in range(n-1)), arb(0))
        rr.append((-1)**n*aa)
    combined = [kappa-1]
    combined.extend(rr[n]+rat(Fraction((-1)**(n+1), n))
                    for n in range(1, K+1))
    return [sum(((-1)**(n-j)*combined[j] for j in range(n+1)), arb(0))/pi
            for n in range(K+1)]


def elementary_tests():
    for j in range(-64,65):
        t = rat(Fraction(j,4))
        s = acb(-arb(1)/2, t)
        chi = acb(2)**s * acb(pi)**(s-1)*(pi*s/2).sin()*(1-s).gamma()
        check((abs(chi)**2).overlaps((t*t+arb(1)/4)/(4*pi*pi)),
              'exact_chi_modulus')
        check(s.zeta().overlaps(chi*(1-s).zeta()), 'functional_equation')
        check(abs((pi*s).sin()).overlaps((pi*t).cosh()), 'vertical_sine')
    aa = 2*pi/3
    for T in [rat(Fraction(j,4)) for j in range(1,81)]:
        tail = 27/(pi*pi)*(-aa*T).exp()*((T+arb(1)/2)/aa+1/(aa*aa))
        check(tail > 0, 'explicit_mellin_tail_positive')
        check(tail < 27/(pi*pi)*((arb(1)/2)/aa+1/(aa*aa)),
              'mellin_tail_below_total')
    check(27/(pi*pi)*((arb(1)/2)/aa+1/(aa*aa)) < arb(3)/2,
          'disk_majorant_below_three_halves')
    for K in range(0,257):
        theta = Fraction(2,3)
        tail = Fraction(9,2)*theta**(K+1)
        dtail = Fraction(9,4)*theta**(K+1)/(K+2)
        direct = sum((Fraction(3,2)*Fraction(4,3)**n*Fraction(1,2)**n
                      for n in range(K+1,K+65)),Fraction())
        ddirect = sum((Fraction(3,2)*Fraction(4,3)**n*Fraction(1,2)**(n+1)/(n+1)
                       for n in range(K+1,K+65)),Fraction())
        check(direct < tail, 'geometric_g_tail')
        check(ddirect < dtail, 'geometric_primitive_derivative_tail')
    for n in range(1,201):
        H = sum((Fraction(1,j) for j in range(1,n+1)),Fraction())
        divisor_sum = sum((Fraction(divs(j),j) for j in range(1,n+1)),Fraction())
        check(divisor_sum <= H*H, 'divisor_harmonic_square')
        check(rat(H) <= 1+arb(n).log(), 'harmonic_log_bound')
    check((-2*pi/5).exp() < arb(1)/3, 'top_edge_geometric_ratio')
    for j in range(101):
        s = Fraction(1)+Fraction(j,200)
        y = Fraction(j,200)
        check(Fraction(1,2)/(s*s+Fraction(1,4)) >= Fraction(1,5),
              'horizontal_reciprocal_height')
        check(y/(s*s+y*y) >= Fraction(2,5)*y,
              'vertical_reciprocal_height')
        check((s-1)**2+Fraction(1,4) <= Fraction(1,2),
              'contour_inside_mellin_disk')


def period_tests(gc):
    K = len(gc)-1
    for w in [acb(0,arb(1)/8),acb(0,arb(1)/4),acb(arb(1)/8,arb(1)/4)]:
        z = 1+w
        gp = sum((acb(gc[n])*w**n for n in range(K+1)), acb(0))
        tail = arb(9)/2*(arb(2)/3)**(K+1)
        gp += acb(arb(0,tail),arb(0,tail))
        def S(zz):
            N = 320
            value = sum((divs(n)*(2*pi*I*n*zz).exp()
                         for n in range(1,N+1)),acb(0))
            r = (-2*pi*zz.imag).exp()
            err = r**(N+1)*((N+1)/(1-r)+r/(1-r)**2)
            check(err < arb('1e-70'), 'interior_direct_divisor_tail')
            return value+acb(arb(0,err),arb(0,err))
        direct = S(z)-S(-1/z)/z
        correction = (1-1/z)/4+((2*pi*z).log()-arb.const_euler())/(2*pi*I*z)+I*gp/2
        check(direct.overlaps(correction), 'primary_period_identity')
    return K


def signed_primitive_tests(gc):
    u = Symbol('u', positive=True)
    gamma = Symbol('gamma', real=True)
    G = Function('G')(u)
    L = log(2*spi*u)-gamma
    A = u*u/8-(u*log(u)-u)/4+u*(L*L-2*L+2)/(4*spi*SI)+SI*G/2
    P = Fraction(1,4)-1/(4*u)+L/(2*spi*SI*u)+SI*diff(G,u,2)/2
    check(simplify(diff(A,u,2)-P)==0, 'exact_twice_primitive_identity')
    b = acb(1)+I/2
    c, x, z = map(rat,[Fraction(3,4),Fraction(1),Fraction(5,4)])
    h0, delta = x-c,z-x
    def contribution(K,R):
        def GG(t):
            return sum((acb(gc[n])*(t-1)**(n+2)/((n+1)*(n+2))
                        for n in range(K+1)),acb(0))
        gp = sum((acb(gc[n])*(b-1)**(n+1)/(n+1)
                  for n in range(K+1)),acb(0))
        signed = GG(z)-(1+R)*GG(x)+R*GG(c)
        return (2*I*((delta-R*h0)*gp-signed)/delta).real
    for K in [4,8,16,32]:
        for R in [Fraction(0),Fraction(1,3),Fraction(1),Fraction(2),Fraction(7)]:
            rr=rat(R)
            error=contribution(K,rr)-contribution(96,rr)
            B=lambda n: arb(9)/4*(arb(2)/3)**(n+1)/(n+2)
            if R == 1:
                check(error.contains(0),'real_signed_G_cancels_at_w_one')
            else:
                check(abs(error) < 2*abs(1-rr*h0/delta)*(B(K)+B(96)),
                      'signed_primitive_no_gap_amplification')


def slope_at_one(N,gc):
    b = 1+I/2
    K = len(gc)-1
    Gprime = sum((acb(gc[n])*(b-1)**(n+1)/(n+1)
                  for n in range(K+1)),acb(0))
    gerr = arb(9)/4*(arb(2)/3)**(K+1)/(K+2)
    Gprime += acb(arb(0,gerr),arb(0,gerr))
    def Aprime(z,G):
        L = (2*pi*z).log()-arb.const_euler()
        return z/4-z.log()/4+L*L/(4*pi*I)+I*G/2
    dp = Aprime(acb(1),acb(0))-Aprime(b,Gprime)
    dn = [divs(n) for n in range(1,N+1)]
    def f(y,_):
        u = 1+I*y
        source = sum((dn[n-1]*(-2*pi*I*n/u).exp()
                      for n in range(1,N+1)),acb(0))
        return I*source/u
    dual = acb.integral(f,acb(arb(1)/2),acb(0),abs_tol=arb('1e-30'),
                        rel_tol=arb('1e-30'),eval_limit=30000)
    check(dual.is_finite(), 'finite_reciprocal_vertical_integral')
    slope = -4*(dp+dual).real
    check(abs(slope) < 14+(5/pi)*(1+arb(N).log())**2,
          'derived_slope_bound_at_rational_cusp')
    return slope,dn


def truncated_secant(N,delta,slope,dn):
    d=rat(delta)
    def f(v,_):
        u=1+d*v
        source=sum((dn[n-1]*(-2*pi*I*n/u).exp()
                    for n in range(1,N+1)),acb(0))
        realP=acb(arb(1)/4)-1/(4*u)
        return (1-v)*(source/u+realP)
    integ=acb.integral(f,acb(0),acb(1),abs_tol=arb('1e-30'),
                       rel_tol=arb('1e-30'),eval_limit=30000)
    check(integ.is_finite(), 'finite_reciprocal_secant_integral')
    value=slope-4*d*integ.real
    cap=14+(5/pi)*(1+arb(N).log())**2
    check(abs(value) < cap, 'truncated_secant_bound')
    actual,err=bbls(delta)
    A=(1/d).log()
    check(abs(actual)-err > A-3,'complete_cusp_lower_bound_support')
    return {'N':N,'delta':str(delta),'truncated_secant':value.str(35),
            'complete_BBLS_center':actual.str(35),'complete_BBLS_radius':err.str(20),
            'error_lower_bound':(abs(actual-value)-err).str(25),
            'necessary_log_N':(((pi/5)*(A-18)).sqrt()-1).str(25)
                              if A>18 else None}


def main():
    started=time.monotonic()
    elementary_tests()
    for q in [2,3,5,7,11,17,29,101]:
        d=Fraction(1,q)
        actual=(complete_phi(d)-complete_phi(Fraction(0)))/rat(d)
        center,err=bbls(d)
        check(abs(actual-center) < err,'complete_Hurwitz_BBLS_control')
    gc=g_coefficients(96)
    check(gc[0].overlaps((kappa-1)/pi),'g_zero_coefficient')
    period_tests(gc)
    signed_primitive_tests(gc)
    examples=[]
    for N in [1,4,16]:
        slope,dn=slope_at_one(N,gc)
        for d in [Fraction(1,100),Fraction(1,10**8),Fraction(1,10**30)]:
            examples.append(truncated_secant(N,d,slope,dn))
    out={'status':'passed','assertions':sum(counts.values()),'counts':dict(counts),
         'examples':examples,'elapsed_seconds':time.monotonic()-started,
         'evidence_scope':'Directed finite arithmetic and source checks; no Lean compilation or physical endpoints.'}
    (HERE/'independent_period_review.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out))


if __name__=='__main__':
    main()
