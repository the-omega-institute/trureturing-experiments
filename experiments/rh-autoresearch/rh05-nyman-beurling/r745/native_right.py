"""Signed native K488 RIGHT2356 with its complete strict coset remainder.

Python3.12+, python-flint0.8.0. Conditional directed evidence, not Lean proof.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = Counter()
def ck(p, key):
    assert p, key
    C[key] += 1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT/p).read_text())
def aa(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(v, n=180): return v.str(n, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def main():
    ctx.prec = 4096
    inp, prior, src, mesh = map(rd, ['r519/input.json', 'r744/left448.json',
                                   'r696/refined_source.json', 'r645/refined_source.json'])
    ck(sha(ROOT/'r519/input.json') == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7', 'exact_original_input')
    ck(sha(ROOT/'r744/left448.py') == prior['program_sha256'], 'prior_source_identity')
    for p, h in prior['dependency_sha256'].items():
        ck(sha(ROOT/p) == h, 'prior_direct_dependency_identity')
    ck(prior['cumulative_head_terms'] == 448 and prior['last_head_j'] == -123684
       and prior['first_strict_remaining_j'] == -123685, 'LEFT448_retained')
    ck(mesh['K_bits'] == src['historical_integrand_K_bits'] == 488 and mesh['right'] == 2352
       and src['historical_right_last_included_j'] == 2352 and src['first_strict_omitted_j'] == 2356
       and src['right_coset_index_step'] == 4 and src['right_coset_coordinate_spacing'] == '1/90',
       'native_fullK488_endpoint_weight_and_spacing')
    ck(prior['three_untouched_components']['right'] == src['error_components']['right'], 'native_RIGHT_supplier_identity')
    oldodd = rd('r741/right_discrete.json')
    oldsecond = rd('r742/second_right_discrete.json')
    ck(oldodd['last_acquired_j'] == 2354 and oldsecond['last_acquired_j'] == 2355
       and (2356-2354) % 4 != 0 and (2356-2355) % 2 != 0, 'new_native_node_distinct_from_odd_cosets')
    A, S = int(inp['A']), int(inp['S'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == Q(A, S) and aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq) < 1,
       'literal_phase_and_full_physical_coefficient')
    t = (arb(2356)/360).exp()
    pair = load('pair745', 'r630/recover_carrier.py')
    jet = load('jet745', 'r501/flattened_laplace.py')
    K = 2**488
    value = pair.Paired(A, S, K+1, aa(aq)).value(t)*t**3/720
    other = jet.extract(jet.Evaluator(K+1, A, S).flattened(t), aa(aq))*t**3/720
    ck(value.overlaps(other) and abs(value-other) < arb('1e-1100'), 'fullK488_paired_and_seven_jet_agree')
    ck(value.rad() < arb('1e-1100') and value < 0, 'signed_native_node_precision')
    def W(j):
        x = (arb(j)/360).exp()
        return 5*x**3*(-x).exp()/(17280*(-(-x).expm1())**2)
    def integral_cap(j):
        x = (arb(j)/360).exp()
        return 5*(-x).exp()*(x*x+2*x+2)/(192*(-(-x).expm1())**2)
    h = arb(1)/90
    q, T = h.exp(), (arb(2360)/360).exp()
    ratio = (3*h-T*(q-1)).exp()
    radius = (W(2360)/(1-ratio)).upper()
    oldradius = arb(prior['three_untouched_components']['right']).upper()
    ck(T > 3 and 0 < ratio < 1 and 0 < radius < integral_cap(2356), 'complete_strict_discrete_majorant_domain')
    ck(arb(src['first_head_absolute_cap']).contains(W(2356))
       and arb(src['complete_after_head_tail']).contains(integral_cap(2356)), 'old_full_tail_reproduced')
    ck(abs(value) < W(2356) and arb(0, oldradius).contains(value+arb(0,radius)), 'new_signed_complete_RIGHT_nests')
    for j in range(2360, 2441, 4):
        ck(W(j+4)/W(j) < ratio and W(j+4) < W(j), 'strict_coset_ratio_check_supporting_uniform_proof')
    # Full physical reconstruction needs absolute precision beyond Y's size.
    ctx.prec = 60000
    errors = prior['all_twenty_original_components']
    signed = prior['retained_twelve_signed_occurrences']
    three = prior['three_untouched_components']
    four = prior['retained_four_other_remainders']
    ck(len(errors) == 20 and len(signed) == 12 and len(three) == 3 and len(four) == 4
       and set(signed)|set(three)|{'source','odd_left','second_odd_left','odd_right','second_odd_right'} == set(errors),
       'all20_original_occurrences_partitioned')
    old = rd('r742/second_right_discrete.json')
    center = arb(src['finite_grid'])+sum((arb(v[0]) for v in signed.values()),arb(0))
    center += arb(prior['RIGHT96_head_retained'])+arb(old['signed32_head_retained'])+arb(prior['signed_head'])
    complement = sum((arb(v[1]).upper() for v in signed.values()),arb(0))
    complement += sum((arb(v).upper() for k,v in three.items() if k != 'right'),arb(0))
    complement += sum((arb(v).upper() for v in four.values()),arb(0))
    complement += arb(prior['new_composite_radius']).upper()
    oldsource = center+arb(0,(complement+oldradius).upper())
    source = center+value+arb(0,(complement+radius).upper())
    ck(oldsource.contains(source), 'complete_twenty_occurrence_source_nests')
    ck(src['serialized_finite_radius'] == old['finite_radius_retained']
       and src['reverse_conversion_explicit_radius'] == old['reverse_conversion_explicit_radius_retained'],
       'finite_serialization_and_reverse_allowances_retained')
    sm, phy, native = map(rd, ['r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'])
    cc = native['centers'][-1]
    qn,q0 = int(cc['q']),int(cc['qprev'])
    U0 = Q(*map(int,cc['r']))*qn
    ck(U0.denominator == 1, 'chart_integer_numerator')
    U0 = int(U0)
    U1, rem = divmod(U0*q0+1,qn)
    D,E = 166884076*qn+34305871*q0,2768313*qn+569074*q0
    P,R = 166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem == 0 and U1*qn-U0*q0 == 1 and P*E-R*D == -1 and D>0 and E>0, 'original_decreasing_chart')
    x = lambda v:(P*Q(v)+R)/(D*Q(v)+E)
    x0 = x(1)
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d,sc = aa(x0-yc),arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2, 'reference_in_same_original_W')
    ck(sm['smooth_floor_places'] == 4037, 'full_4037_place_smooth_floor')
    scale = 10**4037
    smooth = aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport = abs(d)*(arb(31)/2-abs(d).log())
    level = lambda z:smooth-z+Y*d+arb(0,green)+arb(0,transport.upper())
    oldval,val = level(oldsource),level(source)
    for got,saved in zip([oldval.lower(),oldval.upper()],prior['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'), 'entire_prior_physical_level_reproduced')
    ck(oldval.contains(val) and val<0, 'complete_physical_level_nests')
    m,M,eps = Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(arb(1)/2-m < eps.log(), 'global_uniform_transport_cost')
    rows = []
    for v in map(Q,['503/1000','63/125','101/200','253/500','507/1000','17/33','18/35','19/37','20/39']):
        point,delta = x(v),x(v)-x0
        ck(delta == (1-v)/((D*v+E)*(D+E)) > 0, 'full_denominator_anchor_displacement')
        ds,coord = aa(delta),sc+Y*aa(point-yc)
        ck(0<ds<arb(1)/2 and -1<coord<1, 'anchor_in_same_original_W')
        omega = ds*(arb(3)/2-ds.log())
        lo,hi = val.lower()+m*ds-omega-eps,val.upper()+M*ds+omega+eps
        oldhi = oldval.upper()+M*ds+omega+eps
        ck(abs((oldhi-hi)-(oldradius+value-radius))<arb('1e-305'), 'physical_subtraction_direction_with_full_allowances')
        if v == Q(503,1000): ck(lo>0, 'requested_positive_uniform_sign')
        if v == Q(18,35): ck(hi<0, 'requested_negative_uniform_sign')
        Harg = (1000*point+1)/(2001*point+2)
        ck(point.denominator == D*v.numerator+E*v.denominator, 'full_reduced_physical_denominator')
        rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),
          'native_RIGHT_remainder_only_best_upper':st((hi-2*radius).lower()),
          'window_coordinate':st(coord),'physical_displacement':st(ds),
          'denominator_digits':[len(str(point.denominator)),len(str(Harg.denominator))]})
    paths = ['r519/input.json','r744/left448.json','r744/left448.py','r696/refined_source.json',
      'r696/refine_right_tail.py','r645/refined_source.json','r645/second_interlaced_source.py',
      'r741/right_discrete.json','r742/second_right_discrete.json','r630/recover_carrier.py',
      'r501/review/scalar_flatten.py','r501/flattened_laplace.py','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out = {'scope':'conditional native fullK488 signed RIGHT2356 and complete twenty-occurrence physical source',
      'fixed_main_input':'e8102a42be70a5db8b230836ace855fc185cd64b','program_sha256':sha(Path(__file__)),
      'dependency_sha256':{p:sha(ROOT/p) for p in paths},'K_bits':488,'new_nodes':1,'nodes':[{'j':2356,
        'coordinate':'589/90','weight':'1/360','value':st(value,650)}],
      'signed_new_head':st(value,650),'last_acquired_j':2356,'first_strict_omitted_j':2360,'index_step':4,
      'spacing':'1/90','weight':'1/360','strict_ratio':st(ratio),'complete_strict_remainder':st(radius),
      'old_complete_RIGHT_radius':st(oldradius),'new_complete_RIGHT_bounds':[st((value-radius).lower()),st((value+radius).upper())],
      'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],'anchor_rows':rows,
      'LEFT448_head_retained':prior['signed_head'],'LEFT448_remainder_retained':prior['selected_complete_remainder'],
      'RIGHT96_head_retained':prior['RIGHT96_head_retained'],'RIGHT96_remainder_retained':prior['RIGHT96_remainder_retained'],
      'retained_composite_radius':prior['new_composite_radius'],'all_twenty_original_components':errors,
      'retained_twelve_signed_occurrences':signed,'retained_two_whole_components':{k:v for k,v in three.items() if k!='right'},
      'retained_four_other_remainders':four,'both_original_equations_retained':True,'same_window_required_for_both_roots':True,
      'literal_N':'ceil(1/(2Delta))','both_anchored_errors_retained':True,'retained_gap_barrier':prior['retained_gap_barrier'],
      'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,
      'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,
      'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'native_right.json').write_text(json.dumps(out,indent=2)+'\n')
    print('CHECKS',out['total_checks'],'head',st(value,35),'strict',st(radius,35))
    print('PARENT',*[arb(v).str(35) for v in out['complete_parent_level_bounds']])
    for row in rows:
        print(row['v'],arb(row['uniform_right_lower']).str(26),arb(row['uniform_left_upper']).str(26))

if __name__ == '__main__': main()
