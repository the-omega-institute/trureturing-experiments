"""Conditional one-sided exclusion from a complete Bernoulli source modulus.

Directed arithmetic certifies finite hypotheses. The universal argument is the
mean value theorem plus omega(t)/t monotonicity; physical realization and Lean
acceptance remain separate obligations.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = Counter()

def ck(v, label):
    assert v, label
    C[label] += 1

def rd(p):
    return json.loads((ROOT/p).read_text())

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator

def st(v):
    return v.str(180, more=True)

def main():
    ctx.prec = 60000
    prev = rd('r722/negative_collar.json')
    point = rd('r721/signed_cutoff_tail.json')
    src = rd('r696/refined_source.json')
    for obj in [prev, point]:
        for p, digest in obj['dependency_sha256'].items():
            ck(sha(ROOT/p) == digest, 'fixed_inherited_dependency')
    components = src['error_components']
    ck(len(components) == 20 and components == prev['all_twenty_original_components']
       == point['all_twenty_original_components'], 'all_twenty_original_occurrences')
    ck(prev['sixteen_other_allowances'] == point['sixteen_untargeted_components'],
       'sixteen_unsigned_allowances_byte_exact')
    ck(prev['signed_occurrences_retained'] == ['left','omitted_r632_cutoff_increment',
        'omitted_r608_cutoff_increment','omitted_r602_cutoff_increment'],
       'four_signed_complete_contributions_retained')
    ck(point['finite_radius_retained'] == src['serialized_finite_radius'] and
       point['reverse_conversion_explicit_radius_retained'] == src['reverse_conversion_explicit_radius'],
       'finite_and_reverse_conversion_radii_retained')
    for obj in [point, prev]:
        ck(obj['literal_N'] == 'ceil(1/(2Delta))' and obj['both_original_equations_retained']
           and obj['both_anchored_errors_retained'] and not obj['shift61_used'],
           'original_pair_N_anchors_chart_retained')
    cc = rd('r611/native_child.json')['centers'][-1]
    q,q0 = int(cc['q']), int(cc['qprev'])
    U0 = Q(*map(int,cc['r']))*q
    ck(U0.denominator == 1, 'original_native_numerator')
    U0 = int(U0)
    U1,rem = divmod(U0*q0+1,q)
    ck(rem == 0 and U1*q-U0*q0 == 1, 'unimodular_original_chart')
    D,E = 166884076*q+34305871*q0,2768313*q+569074*q0
    P,R = 166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(D>0 and E>0 and P*E-R*D == -1, 'negative_full_denominator_determinant')
    x = lambda v: (P*Q(v)+R)/(D*Q(v)+E)
    delta = Q(1,2**14)
    center,a,b = x(Q(1)),x(1-delta),x(1+delta)
    H = delta/((D+E)*(D*(1-delta)+E))
    ck(a-center == H and 0<center-b<H, 'asymmetric_collar_reaches_retained')
    ck(str(H) == prev['exact_maximum_displacement'], 'unchanged_exact_Hdelta')
    ck((len(str(center.denominator)),len(str(((1000*center+1)/(2001*center+2)).denominator)))
       == (1464,4099), 'physical_denominators_not_reduced_to_native')
    Y = arb(rd('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(Y>arb('4e2631') and Y.rad()<1, 'absolute_precision_Y_retained')
    smooth = rd('r519/smooth.json')
    inp = rd('r519/input.json')
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    sc = arb(smooth['original_window_coordinate'])+Y*ab(center-yc)
    sa,sb = sc+Y*ab(H),sc-Y*ab(center-b)
    ck(-arb('.072')<sb and sa<-arb('.071'), 'whole_collar_in_original_convex_window')
    tleft=(1+sc)/Y
    tright=(1-sc)/Y
    diameter=2/Y
    ck(0<tleft<diameter and 0<tright<diameter and diameter<arb(1)/2,
       'whole_original_window_displacements_in_modulus_domain')
    h=ab(H)
    m=Y-1-5/Y
    M=Y+1+5/Y
    cH=arb(3)/2-h.log()
    omegaH=h*cH
    budget=M*h+omegaH
    ck(0<h<tleft and h<arb(1)/2, 'both_small_and_large_displacement_pieces_nonempty')
    ck(cH<6750 and m>arb('4e2631') and m>cH, 'strict_one_sided_slope_beats_complete_modulus')
    ck(budget<arb('1.605e-299'), 'complete_small_displacement_budget')
    lo,hi=map(arb,point['complete_parent_level_bounds'])
    ck(hi<arb('-4.765391285341663e-296'), 'retained_complete_point_negative_margin')
    upper=hi+budget
    display='-4.763786285341663e-296'
    ck(upper<arb(display)<0, 'outward_uniform_left_window_upper_bound')
    # Universal large-t implication: log(1/t)<=log(1/H), hence
    # -m*t+omega(t)<=-(m-cH)*t<0. The following directed checks are
    # diagnostics across scales and endpoints, not a sampled substitute.
    for e in range(1,993,31):
        t=h*(2**e)
        if t<tleft:
            ck(arb(3)/2-t.log()<=cH, 'large_displacement_modulus_ratio')
            ck(-m*t+t*(arb(3)/2-t.log())<0, 'strict_large_displacement_decrease')
    for t in [h,2*h,tleft,diameter]:
        ck(0<t<arb(1)/2, 'large_displacement_diagnostic_domain')
        ck(-m*t+t*(arb(3)/2-t.log())<0, 'large_displacement_endpoint_decrease')
    # The smaller physical reach of the v=1+delta collar endpoint does
    # not cover all t<=H; use the direct symmetric same-window bound.
    ck(center-b<H and M*h+omegaH< -hi,
       'direct_small_t_patch_avoids_wrong_collar_reach')
    # Exact order test supports the all-positive-v determinant identity.
    for v in [Q(1,2),1-delta,1,1+delta,Q(3,2),Q(2)]:
        ck(x(v)-a == -(v-(1-delta))/((D*v+E)*(D*(1-delta)+E)),
           'full_denominator_edge_orientation_identity')
        ck((x(v)<=a)==(v>=1-delta), 'legal_positive_chart_root_side')
    out={
      'scope':'conditional written exclusion of W intersect (-infinity,x60(1-delta)]',
      'dependency_sha256':{p:sha(ROOT/p) for p in ['r722/negative_collar.json',
        'r721/signed_cutoff_tail.json','r696/refined_source.json','r611/native_child.json',
        'r519/input.json','r519/smooth.json','r558/joint_supplier.json']},
      'program_sha256':sha(Path(__file__)),
      'delta':str(delta),'exact_Hdelta_sha256':hashlib.sha256(str(H).encode()).hexdigest(),
      'Hdelta':st(h),'Y':st(Y),'m':st(m),'modulus_ratio_at_Hdelta':st(cH),
      'slope_minus_ratio':st(m-cH),'whole_window_diameter':st(diameter),
      'center_window_coordinate':st(sc),'left_window_distance':st(tleft),
      'right_window_distance':st(tright),'edge_window_coordinate':st(sa),
      'smaller_collar_left_physical_reach':st(ab(center-b)),
      'small_displacement_budget':st(budget),
      'complete_point_bounds_retained':point['complete_parent_level_bounds'],
      'uniform_upper_bound':st(upper.upper()),'displayed_outward_upper_bound':display,
      'conditional_original_pair_side':'0 < l < h < 1-delta when both original roots are in W',
      'conditional_excluded_set':'W intersect (-infinity,x60(1-delta)]',
      'twenty_component_names':list(components),'all_twenty_occurrences_byte_exact':True,
      'physical_denominator_digits':[1464,4099],'literal_N':point['literal_N'],
      'both_original_equations_retained':True,'both_anchored_errors_retained':True,
      'full_denominators_retained':True,'retained_gap_barrier':point['retained_gap_barrier'],
      'gap_barrier_needed_for_side_selection':False,'shift61_used':False,
      'original_pair_excluded':False,'whole_original_region_excluded':False,
      'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,
      'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'left_window.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['m','modulus_ratio_at_Hdelta','whole_window_diameter',
      'left_window_distance','small_displacement_budget','uniform_upper_bound','total_checks']},indent=2))

if __name__=='__main__':
    main()
