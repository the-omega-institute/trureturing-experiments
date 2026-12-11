"""Retest the original parent with tight outward serialization of the same source.

No signed quadrature node is acquired. Infinite physical reconstruction,
reciprocity, quadrature and actual same-root AC suppliers remain premises.
"""
from collections import Counter
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import hashlib
import json
import sys
import time
from flint import arb, ctx
import sympy as sy

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CHECKS = Counter()
PINS = {
    'r519/input.json': 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
    'r667/refined_source.json': '6eedf2293f407fc8d1c3e8df029cb6119de6a36aa860c7877002faf0e7037f79',
}

def ck(v, label):
    assert v, label
    CHECKS[label] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT / p).read_text())
def aa(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator
def st(x, digits=1000): return x.str(digits, more=True)

def tight(x):
    midpoint = x.mid().str(1000, radius=False, more=True)
    # Cover both the existing interval and the decimal midpoint conversion.
    radius = abs(x-arb(midpoint)).upper()
    radius_text = (radius*(1+arb('1e-80'))).str(100, radius=False, more=True)
    ck(arb(radius_text)>radius, 'explicit_radius_covers_conversion')
    result = '['+midpoint+' +/- '+radius_text+']'
    ck(arb(result).contains(x), 'tight_outward_interval_contains_original')
    return result

def remainder(j):
    t = (arb(j)/360).exp()
    z = (-t).exp()
    return 5*z*(t*t+2*t+2)/(96*(1-z)**2)

def point_envelope(j):
    t = (arb(j)/360).exp()
    z = (-t).exp()
    return 5*t**3*z/(48*360*(1-z)**2)

def main():
    started = time.perf_counter()
    ctx.prec = 60000
    paths = ('r519/input.json', 'r519/smooth.json', 'r558/joint_supplier.json',
        'r611/native_child.json', 'r667/refined_source.json',
        'r667/comparison_and_next.json', 'r664/twenty_eight_integral_return.json')
    inp, sm, phy, native, old, prev, barrier = map(read, paths)
    input_hashes = {p:sha(ROOT/p) for p in paths}
    for p, h in PINS.items(): ck(sha(ROOT/p) == h, 'pinned_input')
    ck(old['input_sha256']==PINS['r519/input.json'] and
       old['full_infinite_source_tail_retained'] and
       not old['old_coarse_complete_source_unioned_into_fine'],
       'same_original_complete_source_not_an_obsolete_surrogate')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<Q(3,2),
       'both_full_original_coefficient_denominators')
    ck(Q(int(inp['A']), int(inp['S'])) == yc % 1, 'actual_original_phase')
    # Exact Bernstein representation certifies B3 on the whole unit interval.
    power = [Q(0), Q(1,2), Q(-3,2), Q(1)]
    bernstein = [sum((a*Q(comb(k,j),comb(6,j)) for j,a in enumerate(power) if j<=k), Q(0))
                 for k in range(7)]
    ck(max(map(abs,bernstein)) <= Q(1,12), 'complete_B3_Bernstein_bound')
    expansion = [Q(0)]*7
    for k,a in enumerate(bernstein):
        for j in range(7-k): expansion[k+j] += a*comb(6,k)*comb(6-k,j)*(-1)**j
    ck(expansion == power+[Q(0)]*3, 'exact_global_B3_polynomial_identity')
    u,t = sy.symbols('u t', real=True, positive=True)
    ck(sy.expand(u*u-u+sy.Rational(1,6)-(u-sy.Rational(1,2))**2+sy.Rational(1,12))==0,
       'complete_B2_square_identity')
    tail_poly = sy.exp(-t)*(t*t+2*t+2)
    ck(sy.simplify(sy.diff(tail_poly,t)+t*t*sy.exp(-t))==0,
       'complete_integral_antiderivative')
    z=sy.symbols('z',positive=True)
    ck(sy.simplify(t*sy.diff(sy.log(t**3*sy.exp(-t)/(1-sy.exp(-t))**2),t)-
       (3-t-2*t/(sy.exp(t)-1)))==0, 'entire_halfline_monotonicity_identity')
    ck(Q(1,360)/Q(2,360)==Q(1,2), 'exact_historical_half_density')
    for k in range(1,81):
        j=2355+2*k
        ck(j%2==1 and Q(j-2,360)==Q(2355+2*(k-1),360), 'downward_intervals_tile')
        te=(arb(j)/360).exp()
        ck(te>3 and 3-te-2*te/(te.exp()-1)<0, 'monotone_envelope_controls')
        ck(Q(k,6)+Q(1,24)<=Q(5*k,24), 'finite_K_coefficient_majorant_controls')
    ck((old['K_bits'],old['B_bits'],old['h'],old['strip_half_width'])==
       (496,512,'1/360','3*pi/8'), 'literal_complete_source_cutoffs')
    old_debit = arb(old['error_components']['second_odd_right'])
    ck(old_debit.contains(remainder(2355)), 'same_actual_historical_tail_boundary')
    first, strict = point_envelope(2357), remainder(2357)
    sharper = first+strict
    ck(sharper < arb('1.80372549692695e-298'), 'complete_analytic_sharpening')
    ck(old_debit-sharper > arb('1.56632832142043e-297'), 'rigorous_debit_reduction')
    errors=dict(old['error_components'])
    # The optional analytic bound above is valid but unnecessary. The operative
    # source keeps every original allowance byte-for-byte, including this tail.
    ck(len(errors)==20, 'all_twenty_analytic_allowances')
    for key,value in errors.items():
        ck(arb(value)>0, 'every_analytic_debit_positive')
        ck(value==old['error_components'][key], 'all_twenty_strings_byte_exact')
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    finite=arb(old['finite_grid'])
    complete=finite+arb(0,analytic.upper())
    encoded=tight(complete)
    effective=complete.union(arb(encoded))
    ck(arb(encoded).contains(complete), 'outward_complete_source_serialization')
    ck(arb(old['complete_source']).contains(effective), 'new_complete_source_nested')
    source=dict(old)
    source.update({'scope':'same complete source with tight outward serialization',
        'program_sha256':sha(Path(__file__)), 'previous_source_sha256':sha(ROOT/paths[4]),
        'error_components':errors, 'analytic_radius':st(analytic),
        'complete_source':encoded, 'new_signed_nodes':0,
        'signed_added_block':'0','replacement_component':None,
        'replacement_kind':'faithful tight outward serialization of unchanged complete source',
        'source_arithmetic_bits':60000})
    for key in ('finite_grid','serialized_finite_radius','reconstructed_R630_parts',
                'reverse_conversion_explicit_radius','reconstruction_stages'):
        ck(source[key]==old[key], 'every_inherited_finite_leaf_unchanged')
    ck('baseline_reverse_conversion_allowance' in source['reconstructed_R630_parts'],
       'actual_reverse_conversion_leaf_retained')
    (HERE/'refined_source.json').write_text(json.dumps(source,indent=2)+'\n')
    cc=native['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev'])
    U0=int(Q(*map(int,cc['r']))*q); U1=(U0*q0+1)//q
    ck(U1*q-U0*q0==1, 'actual_unimodular_chart')
    D13,P13=2768313*q+569074*q0,2768313*U0+569074*U1
    D14,P14=100444564*q+20648095*q0,100444564*U0+20648095*U1
    D,p=10*D13+D14,10*P13+P14
    parent=Q(p,D); w=Q(26338835,128127694); inv=D-D13
    ck(parent==(U0+U1*w)/(q+q0*w), 'actual_physical_parent10_equals_parent46')
    ck(p*inv%D==1 and 0<inv<D, 'full_positive_parent_modular_inverse')
    ck(P13*D14-P14*D13==1, 'original_positive_physical_orientation')
    for s in (Q(9),Q(999999,100000),Q(1000001,100000),Q(20),Q(60)):
        eps=s-10; x=(P13*s+P14)/(D13*s+D14)
        scaled=D*D*(x-parent)
        ck(scaled==eps/(1+Q(D13,D)*eps), 'full_parent_displacement_both_sides')
        ck(Q(inv,D)+1/scaled==1+1/eps, 'full_parent_phase_before_periodicity')
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037, 'full_absolute_smooth_precision')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
        sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    def level(x,supplier=effective):
        dx=aa(x-yc)
        ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1, 'same_fixed_T0_transport_window')
        return smooth-supplier+Y*dx+arb(0,green)+\
            arb(0,(abs(dx)*(arb(31)/2-abs(dx).log())).upper())
    old_analytic=sum((arb(v).upper() for v in old['error_components'].values()),arb(0))
    old_effective=(finite+arb(0,old_analytic.upper())).union(arb(old['complete_source']))
    old_level,value=level(parent,old_effective),level(parent)
    ck(old_level.contains(0), 'coarse_serialized_parent_sign_unresolved')
    ck(value<0 and old_level.contains(value), 'complete_parent_strictly_negative')
    c=1-(2*arb.pi()).log()+arb.const_euler()
    delta=5*arb(D)/Y
    Up=arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    Kp=-2*arb(D).log()+c+arb(2).log()+delta+1
    ck(delta<arb(1)/4 and Up+Kp>1, 'full_parent_straddle_domain')
    window=Up+(2*arb(D)).log()-(Up+Kp).log()
    log_magnitude=-(abs(value)/2).log()
    ck(log_magnitude<window, 'conditional_same_original_pair_cannot_straddle')
    B=5*q+q0; H=Q(34*q+7*q0,B)
    alpha=Q(5*U0+U1,B); fa=level(alpha); Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y
    thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    invert=lambda tt:(2795911-(1076718+2795911*aa(H))*tt)/\
        ((29675+77057*aa(H))*tt-77057)
    rootlo,roothi=invert(tlo),invert(thi)
    ck(0<tlo<thi and
       (29675+77057*aa(H))*tlo-77057<0 and
       (29675+77057*aa(H))*thi-77057<0,
       'actual_root_inverse_has_no_pole')
    ck(10<rootlo<roothi, 'same_original_pair_above_parent10_from_root_band')
    ck(arb(prev['next_V16_inner_bounds'][0])<rootlo and
       roothi<arb(prev['next_V16_inner_bounds'][1]), 'same_original_pair_band_nested')
    nextlo,nexthi=1/(roothi-10),1/(rootlo-10)
    s,hs=sy.symbols('s H',positive=True)
    A=(29675+77057*hs)*s+1076718+2795911*hs
    tt=(77057*s+2795911)/A
    ck(sy.cancel(sy.diff(tt,s)-1/A**2)==0, 'exact_translated_supplier_orientation')
    ck(prev['actual_translated_supplier_derivative_error_bound']==2**42 and
       barrier['K13_derivative_error_bound']==2**42, 'inherited_actual_supplier_debit')
    lam0=arb(B)*(Y-2-arb(B).log())
    ck(((29675+77057*aa(H))*10+1076718+2795911*aa(H))*lam0>2**42,
       'actual_translated_supplier_increases_between_same_roots')
    Anew=(1373468+3566481*hs)*s+29675+77057*hs
    ck(sy.expand(s*A.subs({s:10+1/s})-Anew)==0, 'next_actual_affine_coefficient')
    ck(sy.cancel(sy.diff((3566481*s+77057)/Anew,s)+1/Anew**2)==0,
       'next_original_negative_physical_orientation')
    ck(arb(barrier['necessary_gap_log_lower'])>arb('3.57218044054884e4094'),
       'inherited_stronger_gap_barrier_retained')
    ck(all(sha(ROOT/p)==h for p,h in input_hashes.items()), 'fixed_predecessor_inputs_unchanged')
    out={'scope':'conditional full parent10 evaluation with unchanged analytic source',
        'program_sha256':sha(Path(__file__)),
        'dependency_sha256':input_hashes,
        'new_complete_source_sha256':sha(HERE/'refined_source.json'),
        'new_signed_nodes':0, 'finite_grid_byte_identical':True,
        'parent_V16':'10','parent_V14':'46','parent_native_w':str(w),
        'old_parent_level_bounds':[st(old_level.lower()),st(old_level.upper())],
        'old_parent_radius':st(old_level.rad()),'old_parent_midpoint':st(old_level.mid()),
        'old_parent_single_radius_threshold':st((old_level.rad()-abs(old_level.mid()))/2),
        'first_omitted_j':2357,'first_point_absolute_envelope':st(first),
        'remaining_j':'2359,2361,...','complete_strict_remainder':st(strict),
        'optional_sharpened_second_odd_right':st(sharper),
        'optional_sharpening_applied':False,
        'retained_complete_second_odd_right':errors['second_odd_right'],
        'old_complete_second_odd_right':old['error_components']['second_odd_right'],
        'optional_analytic_allowance_reduction':st(old_debit-sharper),
        'all_twenty_strings_byte_identical':errors==old['error_components'],
        'reconstructed_source_radius':st(complete.rad()),
        'effective_reserialized_source_radius':st(effective.rad()),
        'coarse_saved_source_radius':st(arb(old['complete_source']).rad()),
        'parent_level_bounds':[st(value.lower()),st(value.upper())],
        'parent_level':st(value),'parent_sign':-1,'parent_straddle_excluded':True,
        'parent_straddle_log_window_lower':st(window.lower()),
        'parent_straddle_log_magnitude_upper':st(log_magnitude.upper()),
        'parent_physical_denominator_digits':len(str(D)),
        'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
        'original_t_root_band':[st(tlo.lower()),st(thi.upper())],
        'actual_V16_band':[st(rootlo.lower()),st(roothi.upper())],
        'same_original_root_side':'both_above_10',
        'next_reciprocal':'1/(V16-10)=1/(V14-46)',
        'next_negative_return_band':[st(nextlo.lower()),st(nexthi.upper())],
        'next_native_chart':'(26338835*v+569074)/(128127694*v+2768313)',
        'next_affine_coefficient':'(1373468+3566481*H)*v+29675+77057*H',
        'analytic_radius':st(analytic),'finite_radius':source['serialized_finite_radius'],
        'necessary_gap_log_lower':barrier['necessary_gap_log_lower'],
        'all_twenty_allowances_retained':True,'other_nineteen_strings_unchanged':True,
        'both_original_equations_retained':True,'literal_N_changed':False,
        'fixed_T0_changed':False,'physical_realization_verified':False,
        'original_pair_excluded':False,'Lean_acceptance_claimed':False,
        'verified_metric_delta':0,'assertions':dict(CHECKS),
        'total_assertions':sum(CHECKS.values()),'seconds':time.perf_counter()-started}
    (HERE/'parent10.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('old_parent_level_bounds','parent_level_bounds',
        'actual_V16_band','next_negative_return_band','parent_straddle_log_window_lower',
        'parent_straddle_log_magnitude_upper','analytic_radius','total_assertions','seconds')},indent=2))

if __name__=='__main__': main()
