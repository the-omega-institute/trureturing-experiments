"""Complete K488-to-K496 right tail inside its original composite occurrence.

Directed finite evidence only. Original-prefix validity, infinite quadrature,
physical realization and local smooth suppliers remain conditional, uncompiled.
Requires Python >=3.12 and python-flint.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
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


def ck(p, name):
    assert p, name
    C[name] += 1


def rd(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator
def st(x, n=180): return x.str(n, more=True)
def load(name, p):
    spec = spec_from_file_location(name, ROOT/p)
    obj = module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def main():
    ctx.prec = 4096
    inp, src = rd('r519/input.json'), rd('r696/refined_source.json')
    old = rd('r734/signed_composite_right.json')
    composite = rd('r657/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == src['input_sha256'] ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'fixed_original_phase')
    ck(sha(ROOT/'r657/refined_source.json') ==
       '940d4aa177d0bcecc32f72e4c6697d54257e857a329b8470cf7ddd5e16e1b087',
       'fixed_actual_composite_supplier')
    for p, digest in old['dependency_sha256'].items():
        ck(sha(ROOT/p) == digest, 'R734_supplier_closure_unchanged')
    ck(composite['error_components']['source'] == src['error_components']['source'] ==
       old['all_twenty_original_components']['source'], 'composite_occurrence_byte_identical')
    K, L, J, H, Jbase = 2**488, 2**496, -120774, 64, -120806
    n0, h, w = K+1, arb(1)/360, arb(1)/360
    ck((composite['old_K_bits'], composite['K_bits'], composite['first_j'],
        composite['last_j'], composite['new_signed_nodes'], composite['h']) ==
       (488, 496, -123236, Jbase, 2431, '1/360'), 'actual_saved_finite_bank')
    ck([z['j'] for z in composite['nodes']] == list(range(-123236,Jbase+1)),
       'all_2431_old_nodes_already_acquired')
    for row in composite['nodes']:
        ck(row['coordinate'] == str(Q(row['j'],360)) and row['weight'] == '1/360',
           'actual_saved_spacing_and_weight')
    ck((old['already_acquired_j'], old['head_terms'], old['last_head_j'], old['first_strict_remaining_j']) ==
       (Jbase, 32, J, J+1), 'exact_previous_acquired_endpoint')
    ck([row['j'] for row in old['nodes']] == list(range(Jbase+1,J+1)),
       'previous_32_nodes_complete_and_contiguous')
    acquired = {row['j'] for row in composite['nodes']} | {row['j'] for row in old['nodes']}
    ck(acquired == set(range(-123236,J+1)), 'all_2463_already_acquired_nodes')
    ck(not set(range(J+1,J+H+1)) & acquired, '64_fresh_nodes_disjoint_from_entire_acquired_bank')
    A, S = int(inp['A']), int(inp['S'])
    yc, aq = Q(int(inp['y_num']),int(inp['y_den'])), Q(int(inp['a_num']),int(inp['a_den']))
    ck(yc % 1 == Q(A,S), 'literal_rational_phase')
    ck(aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),
       'full_physical_coefficient')
    disc = load('r735_budget','r563/denominator_discrepancy.py')
    budget = disc.budget(Q(A,S),L)
    mu = Q(1,6*S*S)
    Dq = budget['C2']+mu*(L-K)/2+abs(aq)*budget['C3']/(3*n0)
    D, a = ab(Dq), ab(aq)
    ck(mu*(L-K)/2 > 0, 'nonzero_discrete_rational_mean')

    def cap(t):
        ck(n0*t > 3, 'whole_following_halfline_monotone_domain')
        first = t*h.exp()
        ratio = (3*h-n0*first*h.expm1()).exp()
        ck(0 < ratio < 1, 'strict_next_sample_geometric_ratio')
        integral = w/h*D*(-n0*t).exp()*(t*t+2*t/n0+2/arb(n0)**2)
        geometric = w*D*n0*first**3*(-n0*first).exp()/(1-ratio)
        return integral, geometric, ratio

    old_integral, old_geometric, _ = cap((J*h).exp())
    oldcap = min(old_integral.upper(),old_geometric.upper())
    ck(arb(old['selected_complete_remainder']).contains(oldcap),
       'previous_complete_right_remainder_reproduced')
    pair, jet = load('r735_pair','r630/recover_carrier.py'), load('r735_jet','r501/flattened_laplace.py')
    pe = {N:pair.Paired(A,S,N+1,a) for N in [K,L]}
    je = {N:jet.Evaluator(N+1,A,S) for N in [K,L]}
    previous_head = arb(old['signed_head'])
    new_head, nodes, diagnostics = arb(0), [], {}
    for k in range(1,H+1):
        j, t = J+k, ((J+k)*h).exp()
        value = (pe[L].value(t)-pe[K].value(t))*w*t**3/2
        control = (jet.extract(je[L].flattened(t),a)-jet.extract(je[K].flattened(t),a))*w*t**3/2
        ck(value.overlaps(control) and abs(value-control) < arb('1e-550'),
           'every_new_node_paired_and_seven_jet_agreement')
        ck(value.rad() < arb('1e-900'), 'directed_node_precision')
        ck(abs(value) < w*D*n0*t**3*(-n0*t).exp(), 'literal_node_inside_full_envelope')
        txt = st(value,600)
        ck(arb(txt).contains(value), 'outward_node_encoding')
        nodes.append({'j':j,'coordinate':str(Q(j,360)),'weight':'1/360','value':txt})
        new_head += value
        head = previous_head+new_head
        integral, geometric, ratio = cap(t)
        ck(0 < integral and 0 < geometric, 'both_independent_complete_remainder_caps_positive')
        if k in [1,16,32,64]:
            diagnostics[str(k)] = {'signed_head':st(head),'integral_cap':st(integral),
                                   'geometric_cap':st(geometric),'ratio':st(ratio)}
    radius = min(geometric.upper(),integral.upper())
    tail = head+arb(0,radius)
    old_tail = previous_head+arb(0,oldcap)
    ck(old_tail.contains(tail), 'entire_signed_tail_inside_previous_complete_tail_interval')

    ctx.prec = 60000
    keys = ['full_infinite_source_tail','complete_left_increment_residual',
            'complete_right_increment_residual','increment_strip_discretization']
    components = {k:composite[k] for k in keys}
    rebuilt = sum((arb(v) for v in components.values()),arb(0))
    saved = arb(src['error_components']['source'])
    hull = saved.union(rebuilt)
    ck(saved.overlaps(rebuilt) and not saved.contains(rebuilt) and not rebuilt.contains(saved),
       'both_serialized_composite_balls_require_outward_hull')
    # Conservative full aggregate-width charge, including outward hull surplus.
    surplus = (max(saved.upper(),rebuilt.upper())-rebuilt.lower()).upper()
    ck(surplus > 0 and surplus < arb('2e-476'), 'entire_serialization_hull_width_retained')
    other3 = {k:components[k] for k in keys if k != 'complete_right_increment_residual'}
    residual3 = sum((arb(v).upper() for v in other3.values()),arb(0))
    new_composite_radius = (residual3+radius+surplus).upper()
    signed = dict(old['retained_twelve_signed_occurrences'])
    ck(len(signed)==12 and 'source' not in signed, 'all_twelve_external_signed_occurrences_retained')
    errors = src['error_components']
    ck(errors == old['all_twenty_original_components'] and len(errors)==20,
       'all_twenty_original_occurrences_retained')
    remaining = {k:v for k,v in errors.items() if k not in signed and k != 'source'}
    ck(len(remaining)==7 and all(arb(v)>0 for v in remaining.values()),
       'seven_other_untouched_occurrences_byte_identical')
    sumc = sum((arb(v[0]) for v in signed.values()),arb(0))
    sumr = sum((arb(v[1]).upper() for v in signed.values()),arb(0))
    other = sum((arb(v).upper() for v in remaining.values()),arb(0))
    finite = arb(src['finite_grid'])
    oldsrc = finite+sumc+previous_head+arb(0,(sumr+other+arb(old['new_composite_radius']).upper()).upper())
    newsrc = finite+sumc+head+arb(0,(sumr+other+new_composite_radius).upper())
    ck(oldsrc.contains(newsrc), 'complete_refined_source_nested_without_replacing_other_subcomponents')
    sm, phy, native = rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')
    cc = native['centers'][-1]
    q,q0 = int(cc['q']),int(cc['qprev'])
    U0q = Q(*map(int,cc['r']))*q
    ck(U0q.denominator==1, 'literal_chart_numerator_integral')
    U0 = int(U0q)
    U1, rem = divmod(U0*q0+1,q)
    D60,E = 166884076*q+34305871*q0,2768313*q+569074*q0
    P,R = 166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D60==-1 and D60>0 and E>0,
       'full_chart_positive_denominators_negative_orientation')
    x = lambda v:(P*Q(v)+R)/(D60*Q(v)+E)
    x0 = x(1)
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d = ab(x0-yc)
    sc = arb(sm['original_window_coordinate'])
    ck(-1<sc+Y*d<1 and Y.rad()<1, 'reference_inside_W_with_absolute_Y_precision')
    ck(sm['smooth_floor_places']==4037, 'entire_4037_place_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport = abs(d)*(arb(31)/2-abs(d).log())
    level = lambda source:smooth-source+Y*d+arb(0,green)+arb(0,transport.upper())
    oldval,value = level(oldsrc),level(newsrc)
    for endpoint,encoded in zip([oldval.lower(),oldval.upper()],old['complete_parent_level_bounds']):
        ck(abs(endpoint-arb(encoded))<arb('1e-470'), 'R734_complete_point_reproduced')
    ck(oldval.contains(value) and value<0, 'entire_physical_interval_nested_negative')
    m,M = Y-1-5/Y,Y+1+5/Y
    rows = []
    for v in map(Q,['9/16','5/9','6/11','1/2']):
        r,delta = x(v),x(v)-x0
        ck(delta==(1-v)/((D60*v+E)*(D60+E))>0, 'exact_full_denominator_anchor_displacement')
        ds = ab(delta)
        ck(0<ds<arb(1)/2, 'complete_modulus_domain')
        omega = ds*(arb(3)/2-ds.log())
        lower,upper = value.lower()+m*ds-omega,value.upper()+M*ds+omega
        coord = sc+Y*ab(r-yc)
        ck(-1<coord<1, 'actual_anchor_inside_same_original_W')
        if v in [Q(9,16),Q(5,9)]:
            ck(upper<0, 'actual_negative_anchor_with_all_occurrences')
        if v==Q(1,2): ck(lower<0<upper, 'one_half_anchor_still_unresolved')
        ck(arb(1)/2-m<arb('1e-300').log(), 'whole_uniform_left_cost_below_1e_minus_300')
        Harg = (1000*r+1)/(2001*r+2)
        ck(r.denominator==D60*v.numerator+E*v.denominator, 'reduced_full_physical_denominator')
        rows.append({'v':str(v),'physical_displacement':st(ds),'window_coordinate':st(coord),
                     'level_lower':st(lower.lower()),'level_upper':st(upper.upper()),
                     'uniform_left_upper':st((upper+arb('1e-300')).upper()),
                     'denominator_digits':[len(str(r.denominator)),len(str(Harg.denominator))]})
    ck(src['serialized_finite_radius']==old['finite_radius_retained'] and
       src['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius_retained'],
       'finite_radius_and_explicit_reverse_conversion_unchanged')
    deps = ['r519/input.json','r696/refined_source.json','r657/refined_source.json',
            'r734/signed_composite_right.json','r563/denominator_discrepancy.py',
            'r630/recover_carrier.py','r501/flattened_laplace.py','r501/review/scalar_flatten.py',
            'r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out = {'scope':'conditional original composite RIGHT K488_to_K496 refinement and five-ninths screen',
           'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
           'component':'source','target_subcomponent':'complete_right_increment_residual',
           'old_bits':488,'new_bits':496,'already_acquired_j':J,'head_terms':H,
           'first_head_j':J+1,'last_head_j':J+H,'first_strict_remaining_j':J+H+1,
           'spacing':'1/360','weight':'1/360','prefix_C2':str(budget['C2']),
           'prefix_C3':str(budget['C3']),'mean':str(mu),'D':str(Dq),
           'old_complete_right_cap':composite['complete_right_increment_residual'],
           'previous_signed_head':old['signed_head'],'new_signed_head':st(new_head,600),
           'signed_head':st(head,600),'prior_head_terms':32,'total_head_terms':96,'nodes':nodes,'head_diagnostics':diagnostics,
           'integral_remainder':st(integral),'geometric_remainder':st(geometric),
           'selected_complete_remainder':st(radius),
           'selected_remainder_method':'integral' if integral < geometric else 'geometric',
           'strict_next_node_ratio':st(ratio),'complete_signed_tail_bounds':[st(tail.lower()),st(tail.upper())],
           'complete_tail_sign':1 if tail>0 else -1 if tail<0 else 0,
           'three_other_composite_components':other3,
           'saved_composite':src['error_components']['source'],'rebuilt_composite':st(rebuilt),
           'serialization_hull':st(hull),'serialization_surcharge':st(surplus),
           'new_composite_radius':st(new_composite_radius),'all_twenty_original_components':errors,
           'retained_twelve_signed_occurrences':signed,'seven_untouched_components':remaining,
           'finite_grid_sha256':hashlib.sha256(src['finite_grid'].encode()).hexdigest(),
           'finite_radius_retained':src['serialized_finite_radius'],
           'reverse_conversion_explicit_radius_retained':src['reverse_conversion_explicit_radius'],
           'previous_parent_level_bounds':old['complete_parent_level_bounds'],
           'complete_parent_level_bounds':[st(value.lower()),st(value.upper())],
           'point_width_ratio':st((value.upper()-value.lower())/(oldval.upper()-oldval.lower())),
           'anchor_rows':rows,'chosen_v':'5/9','conditional_original_root_band':'0<l<h<5/9',
           'reference_and_anchor_W_membership_checked':True,'actual_roots_in_W_required':True,
           'conditional_covered_set':'W intersect (-infinity,x60(5/9)]',
           'both_original_equations_retained':True,'literal_N':'ceil(1/(2Delta))',
           'both_anchored_errors_retained':True,'retained_gap_barrier':old['retained_gap_barrier'],
           'shift61_used':False,'original_pair_excluded':False,
           'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,
           'verified_milestone_delta':0,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'signed_composite_right.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['new_signed_head','signed_head','geometric_remainder','integral_remainder',
          'complete_signed_tail_bounds','serialization_surcharge','new_composite_radius',
          'complete_parent_level_bounds','point_width_ratio','anchor_rows','total_checks']},indent=2))


if __name__ == '__main__': main()
