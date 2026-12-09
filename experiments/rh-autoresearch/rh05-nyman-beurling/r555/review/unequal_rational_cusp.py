"""Independent rational-cusp and original-equation algebra diagnostics.

No tested point is asserted to be a root of the physical graph. Complete
source evaluations use finite cotangent or Hurwitz identities, not truncation.
"""
from collections import Counter
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import json
import time
from flint import arb, ctx

ctx.prec = 192
counts = Counter()
here = Path(__file__).resolve().parent


def check(condition, label):
    assert condition, label
    counts[label] += 1


def frac(x):
    return x - x.numerator // x.denominator


def b(x):
    u = frac(x)
    return u*u-u+F(1, 6)


def ball(x):
    return arb(x.numerator)/x.denominator


def complete_phi(x):
    p, q = x.numerator, x.denominator
    out = arb(1)/(36*q*q)
    for j in range(1, (q-1)//2+1):
        out += ball(b(F(p*j,q)))/(q*q*(arb.pi()*j/q).sin()**2)
    if q % 2 == 0:
        out += ball(b(F(p,2)))/(2*q*q)
    return arb.pi()**2*out


def hurwitz_phi(x):
    p, q = x.numerator, x.denominator
    return sum((ball(b(F(p*j,q)))*arb(2).zeta(arb(j)/q)/q**2
                for j in range(1,q+1)), arb(0))


def sym_c(p,q,n):
    return 2*frac(F(p*n,q))-1+(n % q == 0)


def drift(p,q):
    cot = arb.pi()/q*sum((ball(frac(F(p*r,q))-F(1,2))
                            *(arb.pi()*r/q).cot()
                            for r in range(1,q)),arb(0))
    digamma = -sum((ball(sym_c(p,q,r))*(arb(r)/q).digamma()/q
                    for r in range(1,q+1)),arb(0))
    check(cot.overlaps(digamma),'cotangent_digamma_complete_drift')
    return cot


def physical_weight(y):
    v = (1000*y+1)/(2001*y+2)
    w = arb(1000)/2001
    c = lambda z:(z.sqrt()+1/z.sqrt())/2
    K = 2*((1000*y+1)*(2001*y+2))**arb('1.5')
    return (c(w)-c(v))*K


def main():
    started = time.monotonic()
    C = (2*arb.pi()).log()-arb.const_euler()-1
    fixtures = []
    negative_controls = []
    for q in range(2,22):
        for p in range(1,q):
            if gcd(p,q) != 1:
                continue
            coefficients = [2*frac(F(p*n,q))-1+F(1,q)
                            for n in range(1,q+1)]
            check(sum(coefficients)==0,'exact_subtracted_source_period_mean')
            for t in [F(0),F(1,17),F(-7,13),F(23,5)]:
                total = sum(b(F(p*n,q)+t)-b(q*t)/q**2
                            for n in range(1,q+1))
                check(total==0,'exact_shifted_bernoulli_multiplication')
            for k in [2,5,11]:
                h=F(1,k*q*q)
                M=k*q
                head=sum((b(F(p*n,q)+n*h)-b(F(p*n,q))
                          -(b(q*n*h)-b(F(0)))/q**2)/n**2
                         for n in range(1,M+1))
                linear=h*sum((2*frac(F(p*n,q))-1+F(1,q))/n
                             for n in range(1,M+1))
                check(head==linear,'exact_common_universal_subtracted_head')
            T=drift(p,q)
            partial=sum(sym_c(p,q,n)/n for n in range(1,100*q+1))
            check(abs(T-ball(partial))<arb(2*q)/(100*q),
                  'complete_centered_periodic_drift_tail')
            if p==1 and q<=9:
                B=(C+2*arb(q).log())/q
                for k in [2,8,64]:
                    for sign in [-1,1]:
                        h=F(sign,k*q*q)
                        t=abs(h)
                        ell=ball(t)*(1/ball(t)).log()
                        increment=complete_phi(F(p,q)+h)-complete_phi(F(p,q))
                        remainder=increment+ell/q-T*ball(h)-B*ball(t)
                        check(abs(remainder)<ball(30*q*q*h*h),
                              'complete_rational_quadratic_cusp_remainder')
                        fixtures.append({'q':q,'h':str(h),
                                         'remainder_per_q_squared_h_squared':
                                         str(remainder/ball(q*q*h*h))})
                h=F(1,512*q*q)
                omission=(complete_phi(F(p,q)+h)-complete_phi(F(p,q))
                          +ball(h)*(1/ball(h)).log()/q-T*ball(h))
                check(abs(omission)>ball(30*q*q*h*h),
                      'omitting_absolute_linear_term_breaks_quadratic_bound')
                negative_controls.append({'q':q,'h':str(h),
                    'omitted_term_residual_per_h':str(omission/ball(h)),
                    'full_absolute_linear_coefficient':str(B)})
    for q in range(2,15):
        for p in range(1,q):
            if gcd(p,q)==1:
                check(complete_phi(F(p,q)).overlaps(hurwitz_phi(F(p,q))),
                      'independent_complete_Hurwitz_normalization')
    phi0=arb.pi()**2/36
    for m in [2,3,5,8,16,32,64,128,256]:
        t=F(1,m)
        error=complete_phi(t)-phi0+ball(t)*arb(m).log()-C*ball(t)
        check(abs(error)<ball(F(17,4)*t*t),
              'complete_universal_cusp_BV_constant')
    for q in range(2,15):
        for Q in range(2,15):
            if q==Q:
                continue
            a=F(1,q)
            B=F(1,Q)
            if a>=B:
                continue
            delta=B-a
            k=delta*q*Q
            radius=F(1,2*max(q,Q)**2)
            check(k.denominator==1 and k>=1,'exact_cross_denominator_gap_integer')
            check(radius==delta*min(F(q,Q),F(Q,q))/(2*k),
                  'exact_linear_gap_radius_ratio')
            for h,e,W in [(radius/11,radius/17,F(7,5)),
                          (-radius/11,radius/13,F(3,2))]:
                for N in [1,4,19]:
                    V=lambda x:sum(b(n*x)/n**2 for n in range(1,N+1))
                    x1,x2=a+h,B+h+e
                    slope=(V(x2)-V(x1))/(x2-x1)
                    S=lambda x:V(x1)+slope*(x-x1)
                    graph=lambda x:S(x)-V(x)
                    direct=W*graph(a)-graph(B)
                    increments=W*(V(a+h)-V(a))-(V(B+h)-V(B))
                    relative=V(B+h+e)-V(B+h)
                    expected=slope*(e-(W-1)*h)+increments-relative
                    check(direct==expected,'exact_fixed_weight_original_equations_algebra_control')
    weight_controls=[]
    for n in range(2,81):
        a=1+F(1,n+1)
        B=1+F(1,n)
        delta=B-a
        q,Q=n+1,n
        R=physical_weight(ball(B))/physical_weight(ball(a))-1
        chi=(1+R)/q-arb(1)/Q
        check(R>0,'literal_physical_weight_positive_increment')
        check(R/ball(delta)<arb(3)/ball(a)*(3*ball(delta)/ball(a)).exp(),
              'literal_physical_weight_log_derivative_envelope')
        check((chi/ball(delta)).overlaps(-1+R*n),
              'physical_weight_unmatched_cusp_exact_sign_identity')
        check(chi<0,'unmatched_cusp_can_be_negative_despite_positive_R')
        check(F(1,2*(n+1)**2)/delta==F(n,2*(n+1)),
              'neighbor_denominator_radius_attains_linear_gap_order')
        if n in [2,8,32,80]:
            weight_controls.append({'n':n,'chi_per_delta':str(chi/ball(delta)),
                                    'radius_per_gap':str(F(n,2*(n+1)))})
    result={'assertions':sum(counts.values()),'by_label':dict(counts),
            'precision_bits':ctx.prec,'seconds':time.monotonic()-started,
            'universal_constant':str(C),'source_fixtures':fixtures,
            'omitted_absolute_term_controls':negative_controls,
            'literal_weight_controls':weight_controls,
            'scope':'Finite exact identities and complete directed rational-source controls only; no actual physical endpoint containment or Lean acceptance.'}
    (here/'unequal_rational_cusp.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items()
                      if k not in ['source_fixtures','omitted_absolute_term_controls']}))


if __name__=='__main__':
    main()
