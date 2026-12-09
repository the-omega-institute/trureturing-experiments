"""Conditional literal-source cusp/root certificates on the unchanged physical box.

Python >=3.12 and python-flint. Saved complete source intervals are reused;
no new quadrature, physical analytic supplier proof or Lean check is implied.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
COUNTS=Counter()

def check(ok,label):
    assert ok,label
    COUNTS[label]+=1

def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ball(x):
    x=F(x)
    return arb(x.numerator)/x.denominator

def outer(x):
    return [x.lower().str(65),x.upper().str(65)]

def physical():
    ctx.prec=20000
    folder=ROOT/'r519'
    inp,sm,src,prior=[read(folder/x) for x in
        ('input.json','smooth.json','source704.json','anchor_exclusion.json')]
    check(src['input_sha256']==sm['input_sha256']==sha(folder/'input.json'),
          'same_original_input_digest')
    check(prior['source_sha256']==sha(folder/'source704.json'),
          'same_complete_source_digest')
    check((inp['b'],inp['d'],inp['sigma'])==(1000,2001,1),
          'same_unfitted_physical_parent')
    check(len(src['error_components'])==4,'all_four_source_error_components')
    finite=arb(src['approximation'])
    check(finite.rad()>=arb(src['arithmetic_radius']).upper(),
          'original_arithmetic_error_retained_in_serialized_ball')
    rad=max(arb(src['analytic_radius']).upper(),
            sum((arb(x).upper() for x in src['error_components'].values()),arb(0)).upper())
    check(rad>0,'complete_source_error_is_positive')
    source=finite+arb(0,rad)
    scale=arb(10)**sm['smooth_floor_places']
    index=int(sm['smooth_floor'])
    smooth=arb(2*index+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    check(smooth.overlaps(arb(sm['Csm'])),'original_complete_smooth_floor')
    green=max(arb(sm['complete_Green_error']).upper(),
        sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
    R=smooth-source
    f0=R+arb(0,green)
    check(f0<0 and f0.overlaps(arb(prior['F'])),'negative_original_anchor')
    Y=(arb(sm['log10_Y'])*arb(10).log()).exp()
    BJ=2/Y*(3+(Y/2).log())
    D=BJ+24/Y+4/Y**2
    check(green<4/Y**2,'complete_Green_error_covered')
    old_v=-R+arb(0,D.upper())
    c=F(int(inp['s_num']),int(inp['s_den']))
    yc=F(int(inp['y_num']),int(inp['y_den']))
    q=yc.denominator
    qc,rc,pn,pv,mi=(int(inp[k]) for k in
         ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
    check(pv*qc-pn*rc==1,'original_chart_determinant')
    check(yc==mi+(pn+pv*c)/(qc+rc*c),'full_physical_coordinate')
    check(q==int(inp['S']) and q==qc*c.denominator+rc*c.numerator,
          'full_reduced_physical_denominator')
    cp=F(*(int(x) for x in prior['surviving_root_candidate_odd_chart']['anchor']))
    yp=mi+(pn+pv*cp)/(qc+rc*cp)
    qp=yp.denominator
    gap=yp-yc
    check(gap==F(1,q*qp),'adjacent_full_physical_rationals')
    vgap=Y*ball(gap)
    w0=arb(sm['original_window_coordinate'])
    wp=w0+vgap
    check(abs(w0)<1,'negative_anchor_in_same_original_physical_window')
    check(abs(wp)<1,'positive_anchor_in_same_original_physical_window')
    fp=R+vgap+arb(0,D.upper())
    check(fp>0 and fp.overlaps(arb(prior['surviving_root_candidate_odd_chart']
                ['F_anchor_from_complete_transport'])),'same_positive_anchor_with_full_transport')
    radius0=1/(2*arb(q)**2)
    radiusp=1/(2*arb(qp)**2)
    old_eta=old_v/Y
    old_zeta=ball(gap)-old_eta
    check(old_eta>radius0,'surviving_root_box_outside_negative_cusp_radius')
    check(old_zeta>0 and old_zeta<radiusp,
          'all_surviving_roots_inside_positive_anchor_cusp_domain')
    C0=2*arb(q).log()+arb(17)/4
    Cp=2*arb(qp).log()+arb(17)/4
    m=Y.lower()-14
    M=Y.upper()+14
    check(m>C0 and m>Cp,'strict_complete_smooth_slope_margin')
    check(-f0*q>1,'negative_anchor_exceeds_global_left_cusp_gain')
    # At cplus the SAME fixed source is positive, and left-root distances
    # zeta satisfy A-zeta*(d-log(1/zeta)/qp+e)=0, |e|<=Cp.
    Amin=fp.lower(); Amax=fp.upper()
    coarse_lower=Amin/(M+Cp)
    Lmax=(1/coarse_lower).log()
    denom=m-Cp-Lmax/qp
    check(coarse_lower>0 and denom>0,'positive_left_root_inverse_denominator')
    lower=Amin/(M+Cp-(1/radiusp).log()/qp)
    upper=Amax/denom
    check(0<lower and lower<upper and upper<radiusp,
          'explicit_positive_anchor_left_root_bracket')
    # Subtract only physical offsets; avoid catastrophic y~Y cancellation.
    new_lower=ball(gap)-upper
    new_upper=ball(gap)-lower
    check(new_lower>0,'new_root_band_is_right_of_negative_anchor')
    cusp_budget=upper*Cp
    cusp_log_budget=upper*Lmax/qp
    slope_budget=14*upper
    pair_denom=m-(1/lower).log()/qp
    pair_diameter=2*Cp*upper/pair_denom
    check(pair_denom>0,'same_source_pair_slope_gap_positive')
    check(pair_diameter<upper-lower,'pair_bound_improves_single_anchor_band')
    uncertainty=fp.rad()
    check(cusp_budget<uncertainty and cusp_log_budget<cusp_budget,
          'complete_cusp_acquisition_below_saved_anchor_uncertainty')
    # The exact R3 identity consumes the whole Volterra tail.
    check(arb(220)/(81*(Y.lower()-1))<1,
          'complete_Kosc_derivative_less_than_one')
    out={'scope':'conditional written mathematics, not Lean/kernel acceptance',
        'input_sha256':sha(folder/'input.json'),
        'source_sha256':sha(folder/'source704.json'),
        'smooth_sha256':sha(folder/'smooth.json'),
        'all_four_source_errors':src['error_components'],
        'source_radius_used':rad.str(65),'anchor_Green_radius':green.str(65),
        'positive_anchor_transport_radius':D.str(65),
        'physical_denominator_digits':len(str(q)),
        'physical_q':arb(q).str(40),'physical_qplus':arb(qp).str(40),
        'original_window_coordinate':w0.str(45),
        'positive_anchor_window_coordinate':wp.str(45),
        'Y':Y.str(40),'negative_F':f0.str(40),'positive_F':fp.str(40),
        'negative_cusp_radius':radius0.str(40),'positive_cusp_radius':radiusp.str(40),
        'negative_anchor_margin_times_q':(-f0*q).str(40),
        'old_root_distance_over_negative_radius':(old_eta/radius0).str(40),
        'old_root_distance_over_positive_radius':(old_zeta/radiusp).str(40),
        'Cq':C0.str(40),'Cqplus':Cp.str(40),
        'positive_left_root_distance_bounds':[lower.lower().str(65),upper.upper().str(65)],
        'root_offset_from_negative_anchor_bounds':[new_lower.lower().str(65),new_upper.upper().str(65)],
        'new_physical_band_width_upper':(upper-lower).upper().str(45),
        'complete_cusp_error_bound':cusp_budget.upper().str(45),
        'cusp_logarithmic_part_bound':cusp_log_budget.upper().str(45),
        'smooth_slope_error_bound':slope_budget.upper().str(45),
        'conditional_actual_root_pair_diameter_upper':pair_diameter.upper().str(65),
        'pair_bound_over_anchor_band_width':(pair_diameter/(upper-lower)).upper().str(45),
        'anchor_interval_radius':uncertainty.str(45),
        'new_source_grid':False,'actual_root_acquired':False,
        'actual_root_uniqueness':False,'Lean_verification':False,
        'analytic_suppliers_compiled':False,'assertions':dict(COUNTS)}
    return out

@lru_cache(None)
def rational_phi(t):
    t=F(t)%1
    q=t.denominator
    value=arb(0)
    for j in range(1,q+1):
        u=(j*t)%1
        b=u*u-u+F(1,6)
        value+=ball(b)*arb(2).zeta(ball(F(j,q)))/(q*q)
    return value

def directed_controls():
    ctx.prec=192
    for q in range(1,13):
        for a in range(q):
            c=F(a,q)
            if c.denominator!=q:continue
            C=arb(2) if q==1 else 2*arb(q).log()+arb(17)/4
            for k in (1,3):
                eta=F(1,2*q*q*k)
                e=ball(eta);L=(1/e).log()
                u=rational_phi(c)
                for sign in (-1,1):
                    v=rational_phi(c+sign*eta)
                    check(abs(v-u+e*L/q)<=e*C,'complete_Hurwitz_cusp_control')
                    # A family of fixed affine S with positive and negative anchors.
                    for A in (arb(-3),arb(3)):
                        slope=arb(100)
                        val=A+sign*slope*e-(v-u)
                        lo=A+sign*slope*e+e*L/q-e*C
                        hi=A+sign*slope*e+e*L/q+e*C
                        check(val>=lo and val<=hi,'same_affine_source_signed_root_envelope')
    c,r=F(1,2),F(3,5)
    fc=rational_phi(r)-rational_phi(c)+100*ball(c-r)
    C2=2*arb(2).log()+arb(17)/4
    C5=2*arb(5).log()+arb(17)/4
    check(fc<-arb(19)/2,'literal_Phi_countercontrol_negative_anchor')
    check(-fc>1/(2*arb(1).exp()),'countercontrol_left_exclusion_margin')
    check(100>C2,'countercontrol_positive_slope_margin')
    epsilon=arb(2)**-1024
    L=1024*arb(2).log()
    check(L>5*(100+C5),'rational_zero_strict_local_minimum_certificate')
    check(epsilon<ball(F(1,100)),'second_zero_IVT_interval_is_nonempty')
    fpositive=40+rational_phi(r)-rational_phi(F(1))
    check(fpositive>arb(79)/2,'same_control_positive_integer_anchor')
    check(F(1,2)<r<F(1),'both_zeros_in_positive_anchor_left_cusp_disk')
    return {'F_at_half':fc.str(45),
        'S':'S(t)=100*(t-3/5)+Phi(3/5)',
        'positive_anchor_F_at_one':fpositive.str(45),
        'positive_anchor_left_cusp_disk':'(1/2,1)',
        'rational_root':'3/5','left_positive_offset':'2^-1024',
        'positive_value_lower_bound':(epsilon*(L/5-100-C5)).lower().str(45),
        'conclusion':'a second zero exists in (1/2,3/5-2^-1024) by continuity; not a physical source'}

if __name__=='__main__':
    result=physical()
    result['literal_source_nonuniqueness_control']=directed_controls()
    result['assertions']=dict(COUNTS)
    result['total_assertions']=sum(COUNTS.values())
    (HERE/'cusp_root_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'assertions':result['total_assertions'],
        'band_width':result['new_physical_band_width_upper'],
        'negative_radius_ratio':result['old_root_distance_over_negative_radius'],
        'positive_radius_ratio':result['old_root_distance_over_positive_radius']}))
