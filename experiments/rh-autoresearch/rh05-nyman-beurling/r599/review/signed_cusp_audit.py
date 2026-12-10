"""Independent signed weighted cusp audit.

Closed primitives are compared with independently integrated convergent
binomial series. Native source identities are checked without acquiring
new finite data. These are finite controls, not a kernel proof.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import hashlib,json,sys
import sympy as sp
from flint import arb,ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
COUNT=Counter()
def ck(x,k):
    assert x,k
    COUNT[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator
def bounds(x):return [x.lower().str(70,more=True),x.upper().str(70,more=True)]
def K(h,B):
    if not h:return (ab(B).log()-1)/(2*ab(B)**2)
    H,V=ab(h),ab(B)
    return (1/(2*(V+H)**2)-1/(2*V**2))*abs(H).log()+(V+H).log()/(2*V**2)-1/(2*V*(V+H))
def primitive(h,B):
    return arb(0) if not h else (1 if h>0 else -1)*(K(h,B)-K(Q(0),B))
def series_cusp(r,B,side):
    if not r:return arb(0)
    R,V=ab(r),ab(B)
    L=(1/R).log();v=ab(Q(r/B))
    acc=arb(0);N=64;power=arb(1)
    ck(0<v<1,'rigorous_binomial_series_domain')
    for k in range(N):
        acc+=(-side)**k*comb(k+2,2)*power*(L/(k+1)+ab(Q(1,(k+1)**2)))
        power*=v
    # For j>=0, binom(N+j+2,2) <= (N+2)^2*binom(j+2,2).
    # Thus the complete absolute tail is bounded without subtracting
    # nearly equal exact rationals with 300000-bit denominators.
    tail=(N+2)**2*power/(1-v)**3
    ck(tail>0,'rigorous_positive_upper_binomial_tail')
    err=R/V**3*(L+1)*tail
    return R/V**3*acc+arb(0,err.upper())

def main():
    ctx.prec=4096
    h,B=sp.symbols('h B',real=True,positive=True)
    F=(1/(2*(B+h)**2)-1/(2*B**2))*sp.log(h)+sp.log(B+h)/(2*B**2)-1/(2*B*(B+h))
    ck(sp.simplify(sp.diff(F,h)+sp.log(h)/(B+h)**3)==0,'positive_primitive_symbolic_derivative')
    k=sp.symbols('k',positive=True)
    Fnegative=(1/(2*(B-k)**2)-1/(2*B**2))*sp.log(k)+sp.log(B-k)/(2*B**2)-1/(2*B*(B-k))
    ck(sp.simplify(sp.diff(Fnegative,k)-sp.log(k)/(B-k)**3)==0,'negative_primitive_symbolic_derivative')
    s,t=sp.symbols('s t',positive=True)
    Phi=sp.Function('Phi');J=sp.Function('J')
    alpha=sp.symbols('alpha',positive=True)
    source=-t**3*Phi(1/t-alpha)
    ck(sp.simplify(sp.diff(source,t)-(-3*t**2*Phi(1/t-alpha)+t*sp.Subs(sp.Derivative(Phi(k),k),k,1/t-alpha)))==0,'complete_cubic_source_derivative')
    original=ROOT/'r519/input.json'
    src=ROOT/'r597/native_child.json'
    finite=ROOT/'r597/refined_source.json'
    native=json.loads(src.read_text());fin=json.loads(finite.read_text())
    ck(sha(original)==native['input_sha256']==fin['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_source_hash')
    ck(len(fin['error_components'])==9,'nine_debits_present_unchanged')
    row=next(x for x in native['centers'] if x['stage']==2803)
    q,qp=int(row['q']),int(row['qprev']);alpha=Q(qp,q);B=3+alpha
    ck(3<B<4,'full_native_weight_parameter')
    ck(q.bit_length()==4793,'full_parent_denominator')
    # The principal primitive is checked against a separately integrated
    # absolutely convergent power series, with an exact whole-tail bound.
    for rr in (Q(1,10),Q(1,100),Q(1,1000),Q(1,10**10),Q(1,10**50),Q(1,10**200)):
        for side in (-1,1):
            closed=primitive(side*rr,B)
            series=series_cusp(rr,B,side)
            ck(closed.overlaps(series),'closed_primitive_matches_independent_series')
            ck(closed>0,'principal_cusp_primitive_positive_on_both_sides')
        ck(primitive(rr,B)-primitive(-rr,B)<0,'equal_radius_crossing_has_negative_weighted_main')
    intervals=0
    for magnitude in (2,4,10,50,200):
        ell=Q(1,10**magnitude)
        for theta in (Q(0),Q(1,100),Q(1,4),Q(1,2),Q(3,4),Q(99,100),Q(1)):
            a,b=theta*ell,(1-theta)*ell
            t2,t1=3-a,3+b
            w1,w2=1/(alpha+t1),1/(alpha+t2)
            d=w2-w1
            ck(d==ell*w1*w2,'crossing_exact_actual_mass')
            ck(ell==d/(w1*w2),'crossing_actual_reciprocal_width')
            closed=(primitive(b,B)-primitive(-a,B))/ab(d)
            independent=(series_cusp(b,B,1)-series_cusp(a,B,-1))/ab(d)
            ck(closed.overlaps(independent),'signed_crossing_main_including_ties')
            if theta==0:ck(closed>0,'negative_endpoint_tie_positive_main')
            if theta==1:ck(closed<0,'positive_endpoint_tie_negative_main')
            if theta==Q(1,2):ck(closed<0,'balanced_crossing_negative_main')
            intervals+=1
        for side in (-1,1):
            hh=(side*ell,side*ell/2)
            h2,h1=min(hh),max(hh)
            d=1/(B+h2)-1/(B+h1)
            num=primitive(h1,B)-primitive(h2,B)
            ck(num*side>0,'same_side_signed_main')
            ck(d>0,'same_side_actual_mass_positive')
            intervals+=1
    # A strict finite counterexample to b>a => positive weighted cusp.
    a=Q(1,100);b=a+a*a/(2*B)
    counter=primitive(b,B)-primitive(-a,B)
    ck(b>a,'asymmetric_counterexample_right_radius_larger')
    ck(counter<0,'larger_right_radius_does_not_force_positive_weighted_main')
    out={
      'scope':'independent signed weighted principal-cusp controls, conditional physical dictionary; not Lean',
      'program_sha256':sha(Path(__file__)),
      'literal_input_sha256':sha(original),
      'native_source_sha256':sha(src),'finite_source_sha256':sha(finite),
      'weight_parameter_B':bounds(ab(B)),
      'native_parent_q_bits':q.bit_length(),
      'closed_primitive':'A_B(h)=sgn(h)*(K_B(h)-K_B(0)), with continuous h=0 convention',
      'exact_main_average':'(A_B(t1-3)-A_B(t2-3))/d, d=1/(alpha+t2)-1/(alpha+t1)',
      'crossing_equal_radii_main_sign':'negative',
      'larger_right_radius_counterexample':{'a':'1/100','b':'a+a^2/(2*B)','signed_main_numerator':bounds(counter)},
      'conditional_physical_dictionary':'T_W=p+epsJ-L-3*Avg(u^2*Phi)+2*T_G, requiring genuine Phi AC and Phi-prime=-W+2G',
      'actual_interval_fixtures':intervals,
      'full_physical_F_transport_verified':False,
      'fixed_T0_root_exclusion_claimed':False,'new_digit_or_height_sign_claimed':False,
      'Lean_acceptance_claimed':False,'verified_metric_delta':0,
      'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'signed_cusp_audit.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
