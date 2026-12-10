"""Measure the remaining sign-box floor without changing a source debit.

Python >=3.12, python-flint. The zero-arithmetic midpoint calculation is
an error-budget diagnostic, not an attainable original-source countermodel.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNTS=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,k):assert x,k;COUNTS[k]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v):return v.str(150,more=True)
def out(v):return [st(v.lower()),st(v.upper())]
def main():
    ctx.prec=22000
    d=read(HERE/'refined_source.json');old=read(ROOT/'r596/refined_source.json')
    native=read(HERE/'native_child.json');inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
    ck(native['source_sha256']==sha(HERE/'refined_source.json'),'current_source_identity')
    ck(d['error_components']==old['error_components'],'all_nine_analytic_debits_unchanged')
    analytic=sum((arb(v).upper() for v in d['error_components'].values()),arb(0))
    finite=arb(d['finite_grid'])
    ck(finite.rad()/analytic<arb('0.0055'),'finite_radius_below_point_55_percent_analytic_radius')
    row=next(v for v in native['centers'] if v['stage']==2803)
    r=Q(*map(int,row['r']));q=int(row['q']);qp=int(row['qprev']);c=r-Q(1,q*(3*q+qp))
    ck(c.denominator==3*q+qp,'literal_third_child_full_denominator')
    Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    yc=Q(int(inp['y_num']),int(inp['y_den']));h=ab(abs(c-yc))
    ck(abs(arb(sm['original_window_coordinate'])+Y*ab(c-yc))<1,'original_physical_domain')
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    physical_error=green+h*(14-h.log()+arb(3)/2)
    midpoint_affine=smooth-finite.mid()+Y*ab(c-yc)
    ideal=midpoint_affine+arb(0,(analytic+physical_error).upper())
    ck(ideal.lower()<0<ideal.upper(),'analytic_box_straddles_even_at_exact_finite_midpoint')
    ck(-arb('3.32e-257')<midpoint_affine<-arb('3.31e-257'),'measured_third_child_nominal_margin')
    ck(analytic>arb('6.226e-257'),'retained_analytic_box_exceeds_margin')
    # Independently serialized finite and complete balls can round by
    # different amounts. The physical consumer retains their outer union.
    rebuilt=finite+arb(0,analytic.upper())
    envelope=rebuilt.union(arb(d['complete_source']))
    ck(envelope.contains(rebuilt) and envelope.contains(arb(d['complete_source'])),
       'physical_outer_union_preserves_both_serialized_balls')
    result={'scope':'same-source radius diagnosis; no arbitrary-error realization or root exclusion',
        'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
        'finite_radius':st(finite.rad()),'analytic_radius':st(analytic),
        'finite_to_analytic_radius_ratio':st(finite.rad()/analytic),
        'physical_outer_union_radius':st(envelope.rad()),
        'third_child_affine_at_exact_finite_midpoint':out(midpoint_affine),
        'third_child_box_with_zero_finite_arithmetic_radius':out(ideal),
        'analytic_debits':d['error_components'],'all_original_debits_retained':True,
        'analytic_errors_claimed_independently_attainable':False,
        'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,
        'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'radius_floor.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='analytic_debits'},indent=2))
if __name__=='__main__':main()
