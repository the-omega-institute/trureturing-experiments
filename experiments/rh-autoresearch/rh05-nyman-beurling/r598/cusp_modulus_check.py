"""Exact branch correspondence and directed constants for a Wilton increment bound.

Finite checks support the written measure-theoretic proof; they neither
certify its infinite series nor supply Lean or original-root acceptance.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, math, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
COUNT=Counter()
def ck(p,k):
    assert p,k
    COUNT[k]+=1
def ab(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def pair(x):return [str(x.numerator),str(x.denominator)]
def bounds(x):return [x.lower().str(80,more=True),x.upper().str(80,more=True)]

def cf(x):
    ds=[]
    while x:
        x=1/x
        a=x.numerator//x.denominator
        ds.append(a)
        x-=a
    return ds

def phase(x,k):
    x=x%1
    beta=Q(1)
    for _ in range(k):
        assert x
        beta*=x
        x=(1/x)%1
    return beta,x

def wilton(x):
    """Finite rational convention, used only in algebraic FE consistency checks."""
    x=Q(x)%1
    beta=Q(1); sign=1; total=arb(0)
    while x:
        total+=sign*ab(beta)*(1/ab(x)).log()
        beta*=x
        x=(1/x)%1
        sign=-sign
    return total

def main():
    ctx.prec=384
    constants={
        'pi_exponential_moment_upper':bounds(arb.pi()),
        'same_side_constant_majorant':bounds(8+16*(8*arb.pi()).log()),
        'opposite_side_entropy_minimum':bounds(1-(arb(4)/3).log()-arb(2).log()),
    }
    ck(8+16*(8*arb.pi()).log()<64,'same_side_64_constant')
    ck(17<64,'same_side_log_coefficient')
    ck(1-(arb(4)/3).log()>arb(2).log(),'crossing_128_constant')
    ck(1-(arb(4)/3).log()>0,'full_two_sided_rhs_positive')
    # Pairwise beta decay is exact for every rational test orbit.
    for den in range(2,65):
        for num in range(1,den):
            x=Q(num,den)
            y=(1/x)%1
            ck(x*y<=Q(1,2),'gauss_pair_product_bound')
            beta=Q(1);z=x;k=0
            while z:
                beta*=z;k+=1
                ck(beta<=Q(1,2**(k//2)),'fibonacci_free_beta_decay')
                z=(1/z)%1
    t_values=[Q(1,1000),Q(1,19),Q(1,4),Q(49,100),Q(51,100),Q(3,5),Q(199,300)]
    branch_samples=0
    for den in range(2,31):
        for num in range(1,den):
            if math.gcd(num,den)!=1:continue
            r=Q(num,den);ds=cf(r);K=len(ds)
            pp,p,qp,q=1,0,0,1
            for d in ds:pp,p,qp,q=p,d*p+pp,q,d*q+qp
            alpha=Q(qp,q);eps=(-1)**K
            ck(Q(p,q)==r and q==den and ds[-1]>=2,'canonical_reduced_rational')
            ck(0<alpha<=Q(1,2),'canonical_previous_denominator_bound')
            ck(pp*q-p*qp==eps,'continuant_orientation')
            for sign in (-1,1):
                for t in t_values:
                    u=sign*t;x=r+eps*u/(q*q)
                    beta,z=phase(x,K)
                    D=1-alpha*u;s=u/D
                    ck(0<x<1 and D>0,'both_sides_in_physical_fractional_domain')
                    ck(beta==D/q and z==s%1,'same_depth_exact_terminal_correspondence')
                    exact=ab(D)*wilton(s)-sign*(1/ab(t)).log()
                    if sign==1:
                        ck(0<s<1,'canonical_tail_below_one')
                        smooth=-ab(alpha)*ab(t)*(1/ab(t)).log()+ab(D)*ab(D).log()
                        split=smooth-ab(t)*wilton(1/t-alpha)
                        ck(exact.overlaps(split),'canonical_wilton_remainder_identity')
                    else:
                        a=alpha;b=1-a;Db=1-b*t
                        v=t/Db
                        transformed=ab(Db)*wilton(v)+ab(1+a*t)*(ab(Db)/ab(1+a*t)).log()-(1/ab(t)).log()
                        ck(exact.overlaps(-transformed),'opposite_wilton_two_step_identity')
                        if v<=1:
                            smooth=-ab(b*t)*(1/ab(t)).log()+ab(Db)*ab(Db).log()+ab(1+a*t)*(ab(Db)/ab(1+a*t)).log()
                            split=smooth-ab(t)*wilton(1/t-b)
                            ck(transformed.overlaps(split),'opposite_near_cusp_remainder_identity')
                        else:
                            ck(t>Q(1,2) and v<2,'opposite_far_branch_threshold')
                    branch_samples+=1
    # The integer cut is the exact K=0 specialization, not an alternate carrier.
    for sign in (-1,1):
        for t in t_values:
            u=sign*t
            ck(phase(3+u,0)==(1,u%1),'actual_integer_cut_depth_zero')
    source=json.loads((ROOT/'r597/native_child.json').read_text())
    original=json.loads((ROOT/'r519/input.json').read_text())
    ck(sha(ROOT/'r519/input.json')==source['input_sha256'],'original_input_hash_unchanged')
    ck(source['both_original_equations_and_literal_N_preserved'],'both_roots_and_literal_N_retained')
    stage=next(row for row in source['centers'] if row['stage']==2803)
    r=Q(*map(int,stage['r']));q=int(stage['q']);qp=int(stage['qprev']);a=Q(qp,q)
    lo,hi=[Q(*map(int,z)) for z in source['original_root_band']]
    # stage 2803 is odd: w=q^2(r-x), t=1/w-alpha.
    tlo=1/(q*q*(r-lo))-a
    thi=1/(q*q*(r-hi))-a
    ck(tlo<3<thi,'same_reciprocal_tube_crosses_third_child')
    ck(Q(74,25)<tlo<3<thi<Q(313,100),'reciprocal_tube_outer_bounds')
    ck(max(3-tlo,thi-3)<Q(1,8),'integer_cut_modulus_domain')
    c3=r-Q(1,q*(3*q+qp));q3=3*q+qp
    ck(c3.denominator==q3 and lo<c3<hi,'unchanged_full_physical_third_child')
    ck(q3*q3*max(abs(lo-c3),abs(hi-c3))<Q(1,7),'physical_cut_modulus_domain')
    # Exact mass and reciprocal-width identities for many actual subintervals.
    for j in range(1,30):
        w1=Q(1,4)+Q(j,10000);w2=w1+Q(j,10**9)
        d=w2-w1;s1=1/w1-a;s2=1/w2-a
        ell=s1-s2
        ck(ell==d/(w1*w2),'actual_reciprocal_interval_width')
        ck(1/(a+s2)-1/(a+s1)==d,'actual_weighted_mass')
        ck(w2**3*ell/d==w2*w2/w1,'no_inverse_gap_in_primitive_increment_transport')
    out={
        'scope':'finite exact/directed supporting checks for written uncompiled modulus',
        'program_sha256':sha(Path(__file__)),
        'prior_source_sha256':sha(ROOT/'r597/native_child.json'),
        'input_sha256':source['input_sha256'],
        'same_side_written_constant':64,'two_sided_written_constant':128,
        'constants':constants,'small_rational_branch_samples':branch_samples,
        'native_chart':{
            'stage':2803,'physical_third_child_denominator_bits':q3.bit_length(),
            'physical_scaled_radius':bounds(ab(q3*q3*max(abs(lo-c3),abs(hi-c3)))),
            'reciprocal_actual_tube': [bounds(ab(tlo)),bounds(ab(thi))],
            'reciprocal_cut':3,'reciprocal_cut_depth':0,'reciprocal_cut_denominator':1,
            'reciprocal_containing_radius':bounds(ab(max(3-tlo,thi-3))),
            'both_original_equations_and_literal_N_preserved':True,
            'all_source_debits_preserved_by_reference':True,
            'original_pair_exclusion_claimed':False,
            'height_sign_acquired':False,
        },
        'infinite_measure_theorem_computationally_certified':False,
        'Lean_verification_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),
    }
    (HERE/'cusp_modulus_check.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
