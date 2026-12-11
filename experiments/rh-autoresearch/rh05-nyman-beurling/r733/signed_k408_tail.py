"""Complete signed current K408_to_K416 strict tail and same-source four-sevenths screen.

Directed finite support only. Uniform prefix bounds, infinite reconstruction,
smooth slopes and physical reciprocity remain conditional and uncompiled.
Requires Python 3.12 and python-flint.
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
KEY = 'omitted_new_cutoff_increment'
C = Counter()


def ck(p, name):
    assert p, name
    C[name] += 1


def rd(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x, digits=180): return x.str(digits, more=True)
def load(name, p):
    spec = spec_from_file_location(name, ROOT/p)
    obj = module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def main():
    ctx.prec = 4096
    inp, src = rd('r519/input.json'), rd('r696/refined_source.json')
    inherited = rd('r732/signed_r596_tail.json')
    stage = next(z for z in rd('r694/acquired_nodes.json')['stages'] if z['component'] == KEY)
    ck(sha(ROOT/'r519/input.json') == src['input_sha256'] ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'fixed_original_phase_input')
    ck(sha(ROOT/'r696/refined_source.json') ==
       '32a082d750023cbbe68969dafd889afdeb5eb544c62ae4901c9532897b1da897',
       'fixed_complete_source')
    ck(stage['new_complete_tail'] == inherited['nine_untargeted_components'][KEY],
       'current_K408_to_K416_allowance_untouched_through_R732')
    for p, digest in inherited['dependency_sha256'].items():
        ck(sha(ROOT/p) == digest, 'unchanged_R732_input_closure')
    K, L, J, H = 2**408, 2**416, -25015, 32
    n0, h, w = K+1, arb(1)/90, arb(1)/360
    ck((stage['old_bits'], stage['new_bits'], stage['old_last_j'],
        stage['j'], stage['remaining_indices']) ==
       (408, 416, -25017, J, 'j>-25015'), 'literal_R694_current_acquisition')
    ck([z['j'] for z in stage['nodes']] == [-25016,-25015],
       'two_existing_R694_nodes_already_in_source')
    ck(stage['new_complete_tail'] == src['error_components'][KEY],
       'current_residual_matches_acquired_endpoint_byte_exact')
    fresh = set(range(J+1, J+H+1))
    ck(len(fresh) == H and not fresh & {z['j'] for z in stage['nodes']},
       'all_new_nodes_strict_and_disjoint_from_existing_R694_head')
    ck((src['K_bits'], src['B_bits'], src['h']) == (496, 512, '1/360'),
       'global_source_cutoffs_retained_and_distinct_from_historical_mesh')
    A, S = int(inp['A']), int(inp['S'])
    yc, aq = Q(int(inp['y_num']), int(inp['y_den'])), Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == Q(A, S), 'actual_original_rational_phase')
    ck(aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),
       'actual_full_physical_coefficient_denominators')
    disc = load('r733_prefix', 'r563/denominator_discrepancy.py')
    budget = disc.budget(Q(A,S), L)
    ck((str(budget['C2']), str(budget['C3'])) == (stage['C2'], stage['C3']),
       'recomputed_exact_full_L_original_prefix_budgets')
    mu = Q(1, 6*S*S)
    Dq = budget['C2'] + mu*(L-K)/2 + abs(aq)*budget['C3']/(3*n0)
    D, a = ab(Dq), ab(aq)
    ck(mu*(L-K)/2 > 0, 'nonzero_discrete_rational_mean_retained')

    def cap(t):
        ck(n0*t > 3, 'complete_monotone_envelope_domain')
        first = t*h.exp()
        q = (3*h-n0*first*h.expm1()).exp()
        ck(0 < q < 1, 'strict_next_node_geometric_ratio')
        integral = w/h*D*(-n0*t).exp()*(t*t+2*t/n0+2/arb(n0)**2)
        geometric = w*D*n0*first**3*(-n0*first).exp()/(1-q)
        return integral, geometric, q

    oldcap, _, _ = cap((J*h).exp())
    ck(arb(stage['new_complete_tail']).contains(oldcap), 'full_old_residual_reproduced')
    pair = load('r733_pair', 'r630/recover_carrier.py')
    jet = load('r733_jet', 'r501/flattened_laplace.py')
    pe = {N: pair.Paired(A,S,N+1,a) for N in [K,L]}
    je = {N: jet.Evaluator(N+1,A,S) for N in [K,L]}
    head, nodes, diagnostics = arb(0), [], {}
    for k in range(1,H+1):
        j, t = J+k, ((J+k)*h).exp()
        value = (pe[L].value(t)-pe[K].value(t))*w*t**3/2
        control = (jet.extract(je[L].flattened(t), a)-jet.extract(je[K].flattened(t), a))*w*t**3/2
        ck(value.overlaps(control) and abs(value-control) < arb('1e-550'),
           'every_node_paired_and_seven_jet_agreement')
        ck(value.rad() < arb('1e-900'), 'directed_node_precision')
        ck(abs(value) < w*D*n0*t**3*(-n0*t).exp(), 'each_signed_node_inside_complete_envelope')
        txt = st(value,600)
        ck(arb(txt).contains(value), 'outward_node_serialization')
        nodes.append({'j':j, 'coordinate':str(Q(j,90)), 'weight':'1/360', 'value':txt})
        head += value
        integral, geometric, ratio = cap(t)
        ck(geometric < integral, 'geometric_refines_complete_integral_cap')
        if k in [1,16,32]:
            diagnostics[str(k)] = {'signed_head':st(head), 'integral_cap':st(integral),
                                   'geometric_cap':st(geometric), 'ratio':st(ratio)}
    radius = min(integral.upper(), geometric.upper())
    tail = head+arb(0,radius)
    ck(abs(tail) < oldcap, 'complete_signed_tail_inside_previous_allowance')
    ck(tail > 0 or tail < 0, 'complete_tail_sign_resolved_without_uncomputed_remainder_sign')

    ctx.prec = 60000
    signed = dict(inherited['retained_ten_signed_occurrences'])
    signed[inherited['component']] = [inherited['signed_head'], inherited['geometric_remainder']]
    ck(len(signed) == 11 and KEY not in signed, 'eleven_previous_signed_suppliers_retained')
    errors = src['error_components']
    ck(errors == inherited['all_twenty_original_components'] and len(errors)==20,
       'all_twenty_occurrences_byte_identical')
    remaining = {k:v for k,v in errors.items() if k not in signed and k != KEY}
    ck(len(remaining)==8 and all(arb(v)>0 for v in remaining.values()),
       'eight_untargeted_positive_allowance_strings_unchanged')
    sumc = sum((arb(v[0]) for v in signed.values()), arb(0))
    sumr = sum((arb(v[1]).upper() for v in signed.values()), arb(0))
    other = sum((arb(v).upper() for v in remaining.values()), arb(0))
    finite = arb(src['finite_grid'])
    oldsrc = finite+sumc+arb(0,(sumr+other+arb(errors[KEY]).upper()).upper())
    newsrc = finite+sumc+head+arb(0,(sumr+other+radius).upper())
    ck(oldsrc.contains(newsrc), 'complete_source_nesting_twelve_signed_eight_other_occurrences')
    sm, phy, native = rd('r519/smooth.json'), rd('r558/joint_supplier.json'), rd('r611/native_child.json')
    cc = native['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0q = Q(*map(int,cc['r']))*q
    ck(U0q.denominator==1, 'exact_native_chart_numerator')
    U0 = int(U0q)
    U1, rem = divmod(U0*q0+1, q)
    D60, E = 166884076*q+34305871*q0, 2768313*q+569074*q0
    P, R = 166884076*U0+34305871*U1, 2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D60==-1 and D60>0 and E>0,
       'literal_full_chart_and_negative_orientation')
    x = lambda v:(P*Q(v)+R)/(D60*Q(v)+E)
    x0 = x(1)
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d = ab(x0-yc)
    sc = arb(sm['original_window_coordinate'])
    ck(-1<sc+Y*d<1 and Y.rad()<1, 'reference_in_original_W_and_absolute_Y_precision')
    ck(sm['smooth_floor_places']==4037, 'entire_4037_place_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport = abs(d)*(arb(31)/2-abs(d).log())
    level = lambda source:smooth-source+Y*d+arb(0,green)+arb(0,transport.upper())
    oldval, value = level(oldsrc), level(newsrc)
    for endpoint, saved in zip([oldval.lower(),oldval.upper()],inherited['complete_parent_level_bounds']):
        ck(abs(endpoint-arb(saved))<arb('1e-470'), 'previous_R732_complete_point_reproduced')
    ck(oldval.contains(value) and value<0, 'complete_negative_point_nests_previous_interval')
    m, M = Y-1-5/Y, Y+1+5/Y
    rows = []
    for v in map(Q, ['7/12','4/7','9/16','1/2']):
        r = x(v)
        delta = r-x0
        ck(delta==(1-v)/((D60*v+E)*(D60+E))>0, 'exact_full_denominator_displacement')
        ds = ab(delta)
        ck(0<ds<arb(1)/2, 'actual_complete_modulus_displacement_domain')
        omega = ds*(arb(3)/2-ds.log())
        lower, upper = value.lower()+m*ds-omega, value.upper()+M*ds+omega
        coord = sc+Y*ab(r-yc)
        ck(-1<coord<1, 'actual_anchor_inside_same_original_window')
        if v in [Q(7,12),Q(4,7)]:
            ck(upper<0, 'actual_negative_anchor_with_every_allowance')
        ck(arb(1)/2-m<arb('1e-300').log(), 'complete_uniform_left_screen_cost_below_1e_minus_300')
        if v in [Q(9,16),Q(1,2)]:
            ck(lower<0<upper, 'next_probe_interval_still_crosses_zero')
        Harg = (1000*r+1)/(2001*r+2)
        ck(r.denominator==D60*v.numerator+E*v.denominator, 'reduced_literal_physical_denominator')
        rows.append({'v':str(v), 'physical_displacement':st(ds), 'window_coordinate':st(coord),
                     'level_lower':st(lower.lower()), 'level_upper':st(upper.upper()),
                     'uniform_left_upper':st((upper+arb('1e-300')).upper()),
                     'denominator_digits':[len(str(r.denominator)),len(str(Harg.denominator))]})
    ck(src['serialized_finite_radius']==inherited['finite_radius_retained'] and
       src['reverse_conversion_explicit_radius']==inherited['reverse_conversion_explicit_radius_retained'],
       'finite_and_reverse_conversion_radii_preserved')
    deps = ['r519/input.json','r696/refined_source.json','r694/acquired_nodes.json',
            'r732/signed_r596_tail.json','r563/denominator_discrepancy.py',
            'r630/recover_carrier.py','r501/flattened_laplace.py','r501/review/scalar_flatten.py',
            'r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out = {'scope':'conditional complete K408_to_K416 strict tail and actual four-sevenths screen',
           'program_sha256':sha(Path(__file__)), 'dependency_sha256':{p:sha(ROOT/p) for p in deps},
           'component':KEY,'old_bits':K.bit_length()-1,'new_bits':L.bit_length()-1,'already_acquired_j':J,'head_terms':H,
           'first_head_j':J+1,'last_head_j':J+H,'first_strict_remaining_j':J+H+1,
           'historical_spacing':'1/90','weight':'1/360','prefix_C2':str(budget['C2']),
           'prefix_C3':str(budget['C3']),'mean':str(mu),'D':str(Dq),
           'old_complete_cap':errors[KEY], 'signed_head':st(head,600),'nodes':nodes,
           'head_diagnostics':diagnostics,'integral_remainder':st(integral),
           'geometric_remainder':st(geometric),'strict_next_node_ratio':st(ratio),
           'complete_signed_tail_bounds':[st(tail.lower()),st(tail.upper())],
           'complete_tail_sign':1 if tail>0 else -1 if tail<0 else 0,
           'all_twenty_original_components':errors,'eight_untargeted_components':remaining,
           'retained_eleven_signed_occurrences':signed,
           'finite_grid_sha256':hashlib.sha256(src['finite_grid'].encode()).hexdigest(),
           'finite_radius_retained':src['serialized_finite_radius'],
           'reverse_conversion_explicit_radius_retained':src['reverse_conversion_explicit_radius'],
           'previous_parent_level_bounds':inherited['complete_parent_level_bounds'],
           'complete_parent_level_bounds':[st(value.lower()),st(value.upper())],
           'point_width_ratio':st((value.upper()-value.lower())/(oldval.upper()-oldval.lower())),
           'anchor_rows':rows,'chosen_v':'4/7','conditional_original_root_band':'0<l<h<4/7',
           'reference_and_anchor_W_membership_checked':True,
           'actual_roots_in_W_required':True,
           'conditional_covered_set':'W intersect (-infinity,x60(4/7)]',
           'both_original_equations_retained':True,'literal_N':'ceil(1/(2Delta))',
           'both_anchored_errors_retained':True,'retained_gap_barrier':inherited['retained_gap_barrier'],
           'shift61_used':False,'original_pair_excluded':False,
           'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,
           'verified_milestone_delta':0,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'signed_k408_tail.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['already_acquired_j','signed_head','geometric_remainder',
          'complete_signed_tail_bounds','complete_parent_level_bounds','point_width_ratio',
          'anchor_rows','total_checks']},indent=2))


if __name__ == '__main__': main()
