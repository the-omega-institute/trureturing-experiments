"""Independent exact and directed checks of rational paired-source drift.

These finite checks do not assert actual original-root containment or Lean
acceptance. The universal estimate is justified by the block proof.
"""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from math import gcd
import json
import time
from flint import arb, ctx

ctx.prec = 192
HERE = Path(__file__).resolve().parent
checks = Counter()

def ck(test, label):
    assert test, label
    checks[label] += 1

def frac(x):
    return x - x.numerator // x.denominator

def bern(x):
    v = frac(x)
    return v*v - v + F(1, 6)

def ar(x):
    return arb(x.numerator)/x.denominator

def phi(x):
    p, q = x.numerator, x.denominator
    out = arb(1)/(36*q*q)
    for r in range(1, (q-1)//2 + 1):
        out += ar(bern(F(p*r,q))) / (q*q*(arb.pi()*r/q).sin()**2)
    if q % 2 == 0:
        out += ar(bern(F(p,2)))/(2*q*q)
    return arb.pi()**2*out

def phi_hurwitz(x):
    p,q=x.numerator,x.denominator
    return sum((ar(bern(F(p*r,q)))*arb(2).zeta(arb(r)/q)/q**2
                for r in range(1,q+1)),arb(0))

def drift(p, P, q):
    out = arb(0)
    psi = arb(0)
    for r in range(1,q):
        c = 2*(frac(F(p*r,q))-frac(F(P*r,q)))
        out += ar(c)*(arb.pi()*r/q).cot()
        psi -= ar(c)*(arb(r)/q).digamma()/q
    out *= arb.pi()/(2*q)
    ck(out.overlaps(psi),'finite_cotangent_digamma_drift')
    return out

def main():
    start = time.monotonic()
    fixtures = []
    for q in range(2,23):
        units = [p for p in range(1,q) if gcd(p,q)==1]
        for p in units:
            P = units[(units.index(p)+1)%len(units)]
            c = [2*(frac(F(p*r,q))-frac(F(P*r,q))) for r in range(1,q+1)]
            ck(sum(c)==0,'exact_period_zero')
            for t in [F(0),F(1,7),F(3,2),F(-5,11)]:
                ds = sum(bern(F(p*r,q)+t)-bern(F(P*r,q)+t)
                         -bern(F(p*r,q))+bern(F(P*r,q)) for r in range(1,q+1))
                ck(ds==0,'exact_shifted_complete_block_zero')
            for k in [2,3,7]:
                for sign in [-1,1]:
                    h = F(sign,k*q*q)
                    M = k*q
                    exact = sum((bern(F(p*n,q)+n*h)-bern(F(P*n,q)+n*h)
                                -bern(F(p*n,q))+bern(F(P*n,q)))/n**2
                                for n in range(1,M+1))
                    linear = h*sum(2*(frac(F(p*n,q))-frac(F(P*n,q)))/n
                                   for n in range(1,M+1))
                    ck(exact==linear,'exact_no_crossing_head')
            d = drift(p,P,q)
            T = q*100
            ds = sum(2*(frac(F(p*n,q))-frac(F(P*n,q)))/n for n in range(1,T+1))
            ck(abs(d-ar(ds)) < arb(2*q)/T,'complete_periodic_drift_tail')
            if q<=11 and p==1:
                for k in [2,8,32]:
                    for sign in [-1,1]:
                        h = F(sign,k*q*q)
                        rem = phi(F(p,q)+h)-phi(F(P,q)+h)-phi(F(p,q))+phi(F(P,q))-d*ar(h)
                        bound = ar(28*q*q*h*h)
                        ck(abs(rem)<bound,'complete_source_quadratic_remainder')
                        fixtures.append({'q':q,'p':p,'P':P,'h':str(h),
                                         'normalized_remainder':str(rem/ar(q*q*h*h))})
    for q in range(2,16):
        for p in range(1,q):
            if gcd(p,q)==1:
                ck(phi(F(p,q)).overlaps(phi_hurwitz(F(p,q))),
                   'complete_Hurwitz_normalization')
    for q in range(4,33,2):
        c=[2*(frac(F(r,q))-frac(F(2*r,q))) for r in range(1,q+1)]
        ck(sum(c)==1,'nonunit_nonzero_period_countercontrol')
    for q in range(3,50):
        for p in range(1,q):
            if gcd(p,q)!=1: continue
            for P in range(p+1,q):
                if gcd(P,q)!=1: continue
                delta=F(P-p,q)
                ck(F(1,2*q*q)<=delta*delta/2,'same_denominator_squared_gap_domain')
                if q & (q-1)==0:
                    ck(F(1,2*q*q)<=delta*delta/8,'dyadic_squared_gap_domain')
    # The common and relative offset decomposition is exact for every finite
    # Bernoulli source, independently of its later infinite-tail estimate.
    for q in range(3,13):
        p,P=1,q-1
        r1,r2=F(p,q),F(P,q)
        for m in [1,3,11,31]:
            V=lambda x:sum(bern(n*x)/n**2 for n in range(1,m+1))
            for h,e in [(F(1,97*q*q),F(1,101*q*q)),(F(-1,97*q*q),F(1,83*q*q))]:
                W=F(7,5)
                U1=V(r1+h)-V(r1)
                common=V(r1+h)-V(r2+h)-V(r1)+V(r2)
                relative=V(r2+h+e)-V(r2+h)
                direct=W*(V(r1+h)-V(r1))-(V(r2+h+e)-V(r2))
                ck(direct==(W-1)*U1+common-relative,'exact_common_relative_source_identity')
                # Tune an affine S solely as an algebra control. This S is
                # never identified with the original physical smooth source.
                x1,x2=r1+h,r2+h+e
                slope=(V(x2)-V(x1))/(x2-x1)
                S=lambda x:V(x1)+slope*(x-x1)
                Fgraph=lambda x:S(x)-V(x)
                numerator=W*Fgraph(r1)-Fgraph(r2)
                smooth=W*(S(x1)-S(r1))-(S(x2)-S(r2))
                ck(numerator+smooth-(W-1)*U1-common+relative==0,
                   'exact_fixed_weight_two_root_algebra_control')
    result={'assertions':sum(checks.values()),'by_label':dict(checks),
            'precision_bits':ctx.prec,'seconds':time.monotonic()-start,
            'complete_source_fixtures':fixtures,
            'scope':'Exact finite/block and directed complete-source checks only; no original-root acquisition or Lean acceptance.'}
    (HERE/'paired_rational_drift.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='complete_source_fixtures'}))

if __name__=='__main__':
    main()
