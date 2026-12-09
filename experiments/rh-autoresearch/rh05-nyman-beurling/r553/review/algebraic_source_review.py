"""Independent exact cyclotomic and directed Hurwitz checks of complete Phi.

Finite supporting evidence only; no Lean/kernel acceptance and no original
physical-root containment follows from these tests.
"""
from collections import Counter
from fractions import Fraction
from math import gcd
from pathlib import Path
import json
import time
from flint import arb, ctx, fmpq, fmpq_poly, fmpz_poly
ctx.prec=160
HERE=Path(__file__).resolve().parent
checks=Counter()
def ck(test,label):
    assert test,label
    checks[label]+=1

def rat(x):
    return arb(x.numerator)/x.denominator

def bern(j,q):
    j%=q
    return Fraction(j*j,q*q)-Fraction(j,q)+Fraction(1,6)

def substitute(poly,a,mod):
    out=fmpq_poly([])
    for k,c in enumerate(poly):
        if c:
            term=fmpq_poly([0]*(a*k)+[c])%mod
            out=(out+term)%mod
    return out

def exact_values(q):
    mod=fmpq_poly(fmpz_poly.cyclotomic(q))
    weights=[]
    for r in range(1,q):
        xr=fmpq_poly([0]*r+[1])%mod
        g,inv,_=(fmpq_poly([1])-xr).xgcd(mod)
        ck(g==1,'cyclotomic_denominator_coprime')
        ck(((fmpq_poly([1])-xr)*inv)%mod==1,'exact_inverse')
        w=(-4*xr*inv*inv)%mod
        ck(all(c.denominator==1 for c in q*q*w),'integral_weight_multiplier')
        weights.append(w)
    values={}
    for p in range(1,q):
        if gcd(p,q)!=1:
            continue
        out=fmpq_poly([fmpq(1,36*q*q)])
        for r,w in enumerate(weights,1):
            b=bern(p*r,q)
            out+=fmpq(b.numerator,b.denominator)*w/(2*q*q)
        out%=mod
        ck(all(c.denominator==1 for c in 36*q**6*out),'integral_source_multiplier')
        values[p]=out
    for p,out in values.items():
        ck(out==values[q-p],'exact_even_conjugates')
        for a in range(1,q):
            if gcd(a,q)!=1:
                continue
            ck(substitute(out,a,mod)==values[(p*pow(a,-1,q))%q], 'exact_galois_action')
    for p,out in values.items():
        if p in (1,q-1):
            continue
        gamma=(36*q**6*(values[1]-out))%mod
        norm=mod.resultant(gamma)
        ck(norm.denominator==1 and abs(norm)>=1,'nonzero_integral_norm_separation')
    distinct={str(v) for v in values.values()}
    ck(len(distinct)==len(values)//2,'full_real_cyclotomic_orbit')
    return len(distinct)

def main():
    start=time.monotonic()
    degrees={str(q):exact_values(q) for q in range(3,33)}
    for q in range(1,81):
        pisq=arb.pi()**2
        ws=[(arb.pi()*r/q).sin()**-2 for r in range(1,q)]
        hurwitz=[arb(2).zeta(arb(r)/q)/q**2 for r in range(1,q+1)]
        vals={}
        for p in range(1,q+1):
            if gcd(p,q)!=1:
                continue
            alpha=arb(1)/(36*q*q)
            for r,w in enumerate(ws,1):
                alpha+=rat(bern(p*r,q))*w/(2*q*q)
            direct=sum((rat(bern(p*r,q))*h for r,h in enumerate(hurwitz,1)),arb(0))
            ck((alpha*pisq).overlaps(direct),'complete_symmetric_Hurwitz_formula')
            if q==1:
                ck(alpha.overlaps(arb(1)/36),'exact_boundary_q_one')
            else:
                ck(alpha>-arb(1)/72 and alpha<arb(1)/36,'complete_source_range')
            vals[p]=alpha*pisq
        if q>=5:
            for p,val in vals.items():
                if p in (1,q-1):
                    continue
                gap=vals[1]-val
                theta=arb.pi()/q
                explicit=pisq/q**2*rat(bern(1,q)-bern(2,q))*(theta.sin()**-2-(2*theta).sin()**-2)
                ck(gap>=explicit or gap.overlaps(explicit),'strict_rearrangement_explicit_gap')
                ck(gap>arb(q-3)/(2*q*q),'coarse_gap_q_minus_three')
                ck(gap>arb(1)/(5*q),'coarse_one_over_five_q_gap')
    result={'assertions':sum(checks.values()),'by_label':dict(checks),'exact_degrees_q3_to32':degrees,
      'exact_cyclotomic_q_range':[3,32],'directed_Hurwitz_q_range':[1,80],
      'precision_bits':ctx.prec,'seconds':time.monotonic()-start,
      'scope':'Finite exact/directed checks; not Lean acceptance or actual-root transport.'}
    (HERE/'algebraic_source_review.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))
if __name__=='__main__':
    main()
