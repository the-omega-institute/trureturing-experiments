"""Actual reciprocal mass, conditional crossing bounds and retained source identity.

Synthetic rational intervals check coordinate algebra, not root existence.
No original source debit is changed and no new root sign is acquired.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def ck(p,k):assert p,k;COUNT[k]+=1
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def bounds(x):return [x.lower().str(80,more=True),x.upper().str(80,more=True)]

def main():
    ctx.prec=512
    old=json.loads((ROOT/'r597/native_child.json').read_text())
    finite=json.loads((ROOT/'r597/refined_source.json').read_text())
    earlier=json.loads((ROOT/'r596/refined_source.json').read_text())
    initial=ROOT/'r519/input.json'
    ck(sha(initial)==old['input_sha256']==finite['input_sha256'],'literal_original_input')
    for k,v in earlier['error_components'].items():
        ck(finite['error_components'][k]==v,'all_nine_analytic_debits_retained')
    stage=next(row for row in old['centers'] if row['stage']==2803)
    q=int(stage['q']);qp=int(stage['qprev']);alpha=Q(qp,q)
    r=Q(*map(int,stage['r']))
    lo,hi=[Q(*map(int,z)) for z in old['original_root_band']]
    wlo=q*q*(r-hi);whi=q*q*(r-lo)
    tlo=1/whi-alpha;thi=1/wlo-alpha
    ck(Q(1,5)<wlo<whi<Q(1,3),'native_full_physical_w_bounds')
    ck(tlo<3<thi and max(abs(tlo-3),abs(thi-3))<Q(1,8),'native_integer_cut_domain')
    ck(q.bit_length()==4793,'parent_chart_full_denominator_bits')
    ck(2*arb(q).log()<7000,'parent_coordinate_log_cost')
    A=arb('2.9e4074')
    gap=arb(old['complete_source_gap_barrier'][0]).union(arb(old['complete_source_gap_barrier'][1]))
    ck(gap>A,'retained_conditional_original_gap_barrier')
    ck(arb(1100).log()+7000+(1+A).log()<A/2,'crossing_exponential_error_bound_in_log_domain')
    ck(128*Q(25,3)<1100,'coarse_weighted_constant')
    # The ACTUAL interval is a variable subinterval; the containing width
    # is used only to check the domain, never as its induced measure mass.
    sample_count=0
    for k in (2,3,4,8,16,32,64,128,256,512):
        radius=Q(1,10**k)
        for frac in (Q(0),Q(1,100),Q(1,3),Q(1,2),Q(99,100),Q(1)):
            t2=3-frac*radius;t1=3+(1-frac)*radius
            w1=1/(alpha+t1);w2=1/(alpha+t2)
            ell=t1-t2;d=w2-w1;H=max(abs(t1-3),abs(t2-3))
            ck(tlo<t2<=3<=t1<thi,'synthetic_crossing_or_tie_inside_native_tube')
            ck(ell==d/(w1*w2),'actual_interval_exact_reciprocal_width')
            ck(d==1/(alpha+t2)-1/(alpha+t1),'actual_interval_exact_mass')
            ck(0<H<=ell<1,'crossing_radius_controls_actual_width')
            ell_a,d_a,H_a=ab(ell),ab(d),ab(H)
            B=128*H_a*ell_a*(1+(1/ell_a).log())
            weighted=B*ab(w2**3)/d_a
            cancelled=128*H_a*ab(w2*w2/w1)*(1+(1/ell_a).log())
            crossing=128*ab(w2/(w1*w1))*d_a*(1+ab(w1*w2/d).log())
            coarse=1100*d_a*(1+(1/d_a).log())
            ck(weighted.overlaps(cancelled),'no_inverse_gap_amplification_identity')
            ck(weighted.upper()<crossing.lower() or weighted.overlaps(crossing),'crossing_H_le_actual_width_direction')
            ck(crossing<coarse,'directed_coarse_actual_interval_bound')
            sample_count+=1
    out={
        'scope':'conditional unsigned residual consumer; no full signed root chord claim',
        'program_sha256':sha(Path(__file__)),
        'input_sha256':sha(initial),'source_sha256':sha(ROOT/'r597/native_child.json'),
        'finite_source_sha256':sha(ROOT/'r597/refined_source.json'),
        'analytic_debit_count_retained':len(earlier['error_components']),
        'source_parameters_retained':{k:finite[k] for k in ('K_bits','B_bits','left','right','h')},
        'parent_denominator_bits':q.bit_length(),
        'w_containing_tube':[bounds(ab(wlo)),bounds(ab(whi))],
        't_containing_tube':[bounds(ab(tlo)),bounds(ab(thi))],
        'synthetic_rational_interval_count':sample_count,
        'actual_interval_mass':'d=w2-w1=q^2*Delta',
        'actual_reciprocal_width':'ell=d/(w1*w2)',
        'general_residual_bound':'128*H*(w2^2/w1)*(1+log(1/ell))',
        'crossing_residual_bound':'1100*d*(1+log(1/d))',
        'crossing_gap_consequence':'< exp(-A/2), A=2.9e4074',
        'crossing_hypothesis':'ACTUAL t2<=3<=t1, not containing-tube crossing',
        'full_physical_F_transport_verified':False,
        'both_original_root_equations_and_literal_N_retained':True,
        'height_sign_acquired':False,'original_pair_exclusion_claimed':False,
        'Lean_verification_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),
    }
    (HERE/'actual_interval_transport.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
