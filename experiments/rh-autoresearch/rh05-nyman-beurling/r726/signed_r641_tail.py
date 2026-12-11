"""Complete signed historical R641 tail from the latest acquired endpoint.

Directed finite support for a conditional analytic argument. Original-prefix,
infinite reconstruction and physical-source premises remain uncompiled.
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
C = Counter()
KEY = 'omitted_r641_cutoff_increment'


def ck(p, label):
    assert p, label
    C[label] += 1


def rd(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x, digits=180): return x.str(digits, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def bounds(D, n0, T, h, w):
    """T is already acquired. First unacquired sample is T exp(h)."""
    ck(n0*T > 3, 'monotone_envelope_domain')
    nxt = T*h.exp()
    q = (3*h-n0*nxt*h.expm1()).exp()
    ck(0 < q < 1, 'strict_next_node_geometric_contraction')
    integral = w/h*D*(-n0*T).exp()*(T*T+2*T/n0+2/arb(n0)**2)
    geometric = w*D*n0*nxt**3*(-n0*nxt).exp()/(1-q)
    return integral, geometric, q


def main():
    ctx.prec = 4096
    inp, source = rd('r519/input.json'), rd('r696/refined_source.json')
    oldpoint = rd('r721/signed_cutoff_tail.json')
    historic = rd('r694/acquired_nodes.json')
    stage = next(s for s in historic['stages'] if s['component'] == KEY)
    ck(source['input_sha256'] == sha(ROOT/'r519/input.json') ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'fixed_original_input')
    ck(sha(ROOT/'r696/refined_source.json') ==
       '32a082d750023cbbe68969dafd889afdeb5eb544c62ae4901c9532897b1da897',
       'fixed_complete_source')
    K, L, J, H = 2**480, 2**488, -29659, 32
    h, w, n0 = arb(1)/90, arb(1)/360, K+1
    ck((stage['old_bits'], stage['new_bits'], stage['j'], stage['remaining_indices']) ==
       (480, 488, J, 'j>-29659'), 'latest_acquired_endpoint')
    ck(stage['new_complete_tail'] == source['error_components'][KEY],
       'latest_endpoint_cap_matches_current_occurrence_byte_exact')
    acquisition_chain = [(-29705, -29672), (-29672, -29669),
                         (-29669, -29663), (-29663, -29659)]
    a653 = rd('r653/refined_source.json')['stages'][KEY]
    a684, a690 = rd('r684/acquired_nodes.json'), rd('r690/acquired_nodes.json')
    ck((a653['old_last_j'], a653['last_j']) == acquisition_chain[0], 'r653_historical_head')
    ck((a684['old_last_j'], a684['j']) == acquisition_chain[1], 'r684_historical_head')
    ck((a690['old_last_j'], a690['j']) == acquisition_chain[2], 'r690_historical_head')
    ck((stage['old_last_j'], stage['j']) == acquisition_chain[3], 'r694_historical_head')
    prior_nodes = {j for lo, hi in acquisition_chain for j in range(lo+1, hi+1)}
    stale_nodes = set(range(-29704, -29672))
    fresh_nodes = set(range(J+1, J+H+1))
    ck(len(stale_nodes) == 32 and stale_nodes <= prior_nodes,
       'requested_stale_32_nodes_are_all_already_acquired')
    ck(len(prior_nodes) == 46 and not fresh_nodes & prior_nodes,
       'corrected_strict_head_has_no_previously_acquired_node')
    ck((source['K_bits'], source['B_bits'], source['h']) == (496,512,'1/360'),
       'global_cutoffs_and_mesh_not_historical_source_or_physical_N')
    A, S = int(inp['A']), int(inp['S'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == Q(A,S), 'unchanged_original_phase')
    ck(aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),
       'full_physical_coefficient_denominators')
    disc = load('r726_budget','r563/denominator_discrepancy.py')
    budget = disc.budget(Q(A,S),L)
    ck(str(budget['C2']) == stage['C2'] and str(budget['C3']) == stage['C3'],
       'exact_original_prefix_budget_through_full_L')
    mu = Q(1,6*S*S)
    Dq = budget['C2']+mu*(L-K)/2+abs(aq)*budget['C3']/(3*n0)
    ck(mu*(L-K)/2 > 0, 'nonzero_rational_mean_kept')
    D, a = ab(Dq), ab(aq)
    oldcap, _, _ = bounds(D,n0,(J*h).exp(),h,w)
    ck(arb(stage['new_complete_tail']).contains(oldcap), 'entire_old_cap_reproduced')
    pair = load('r726_pair','r630/recover_carrier.py')
    jet = load('r726_jet','r501/flattened_laplace.py')
    pe = {N:pair.Paired(A,S,N+1,a) for N in [K,L]}
    je = {N:jet.Evaluator(N+1,A,S) for N in [K,L]}
    head, nodes, diag = arb(0), [], {}
    for k in range(1,H+1):
        j = J+k
        t = (j*h).exp()
        value = (pe[L].value(t)-pe[K].value(t))*w*t**3/2
        other = (jet.extract(je[L].flattened(t),a)-jet.extract(je[K].flattened(t),a))*w*t**3/2
        ck(value.overlaps(other) and abs(value-other) < arb('1e-500'),
           'every_paired_node_seven_jet_crosscheck')
        ck(value.rad() < arb('1e-900'), 'directed_node_precision')
        ck(abs(value) < w*D*n0*t**3*(-n0*t).exp(), 'each_actual_node_inside_envelope')
        txt = st(value,600)
        ck(arb(txt).contains(value), 'outward_node_serialization')
        nodes.append({'j':j,'coordinate':str(Q(j,90)),'weight':'1/360','value':txt})
        head += value
        integ, geom, ratio = bounds(D,n0,t,h,w)
        ck(geom < integ, 'geometric_bound_stronger_at_each_head')
        if k in [1,16,32]:
            diag[str(k)] = {'signed_head':st(head),'integral_cap':st(integ),
                            'geometric_cap':st(geom),'ratio':st(ratio)}
    radius = min(integ.upper(),geom.upper())
    tail = head+arb(0,radius)
    ck(tail < 0 and abs(tail) < oldcap, 'complete_signed_tail_negative_and_inside_old_cap')

    ctx.prec = 60000
    prior = [rd(p) for p in ['r718/signed_left_laplace.json',
             'r719/signed_cutoff_tail.json','r720/signed_cutoff_tail.json',
             'r721/signed_cutoff_tail.json']]
    for obj in prior:
        for p,digest in obj['dependency_sha256'].items():
            ck(sha(ROOT/p) == digest, 'fixed_prior_tail_dependencies')
    centers = [prior[0]['signed_polynomial']]+[s['signed_head'] for s in prior[1:]]
    radii = [prior[0]['complete_Taylor_remainder']]+[s['geometric_remainder'] for s in prior[1:]]
    signed_keys = ['left','omitted_r632_cutoff_increment','omitted_r608_cutoff_increment',
                   'omitted_r602_cutoff_increment']
    errors = source['error_components']
    ck(errors == oldpoint['all_twenty_original_components'] and len(errors)==20,
       'all_twenty_original_occurrences_byte_exact')
    remaining = {k:v for k,v in errors.items() if k not in signed_keys+[KEY]}
    ck(len(remaining)==15 and all(arb(v)>0 for v in remaining.values()),
       'fifteen_untargeted_occurrences_byte_exact')
    sumc = sum(map(arb,centers),arb(0))
    sumr = sum((arb(r).upper() for r in radii),arb(0))
    oldother = sum((arb(v).upper() for k,v in errors.items() if k not in signed_keys),arb(0))
    other = sum((arb(v).upper() for v in remaining.values()),arb(0))
    finite = arb(source['finite_grid'])
    oldsrc = finite+sumc+arb(0,(sumr+oldother).upper())
    newsrc = finite+sumc+head+arb(0,(sumr+other+radius).upper())
    ck(oldsrc.contains(newsrc), 'nested_complete_source_with_five_signed_occurrences')
    sm,phy,native = rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')
    cc=native['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev'])
    U0q=Q(*map(int,cc['r']))*q
    ck(U0q.denominator==1,'exact_native_numerator')
    U0=int(U0q)
    U1,rem=divmod(U0*q0+1,q)
    D60,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D60==-1 and D60>0 and E>0,
       'full_negative_orientation_chart')
    x=lambda v:(P*Q(v)+R)/(D60*Q(v)+E)
    parent=x(1)
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d=ab(parent-yc)
    sc=arb(sm['original_window_coordinate'])
    ck(-1<sc+Y*d<1 and Y.rad()<1,'original_window_absolute_Y')
    ck(sm['smooth_floor_places']==4037,'entire_smooth_floor_kept')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(d)*(arb(31)/2-abs(d).log())
    level=lambda ss:smooth-ss+Y*d+arb(0,green)+arb(0,transport.upper())
    oldval,value=level(oldsrc),level(newsrc)
    for endpoint,saved in zip([oldval.lower(),oldval.upper()],oldpoint['complete_parent_level_bounds']):
        ck(abs(endpoint-arb(saved))<arb('1e-470'),'previous_complete_point_reproduced')
    ck(oldval.contains(value) and value<0,'nested_negative_complete_point')
    rows=[]
    M,m=Y+1+5/Y,Y-1-5/Y
    for v in map(Q,['17/20','4/5','3/4']):
        r=x(v)
        delta=r-parent
        ck(delta==(1-v)/((D60*v+E)*(D60+E))>0,'full_denominator_displacement')
        ds=ab(delta)
        omega=ds*(arb(3)/2-ds.log())
        upper=value.upper()+M*ds+omega
        lower=value.lower()+m*ds-omega
        coord=sc+Y*ab(r-yc)
        ck(-1<coord<1,'actual_anchor_inside_original_window')
        ck(upper<0,'actual_anchor_negative_after_complete_refinement')
        ck(arb(1)/2-m<arb('1e-300').log(),'complete_left_screen_allowance_below_1e_minus_300')
        Harg=(1000*r+1)/(2001*r+2)
        ck(r.denominator==D60*v.numerator+E*v.denominator,'literal_reduced_physical_denominator')
        rows.append({'v':str(v),'physical_displacement':st(ds),'window_coordinate':st(coord),
                     'level_lower':st(lower.lower()),'level_upper':st(upper.upper()),
                     'uniform_left_upper':st((upper+arb('1e-300')).upper()),
                     'denominator_digits':[len(str(r.denominator)),len(str(Harg.denominator))]})
    chosen=rows[2]
    ck(arb(chosen['uniform_left_upper'])<arb('-6.503463871236628e-297'),'outward_uniform_screen_bound')
    ck(source['serialized_finite_radius']==oldpoint['finite_radius_retained'] and
       source['reverse_conversion_explicit_radius']==oldpoint['reverse_conversion_explicit_radius_retained'],
       'finite_and_reverse_radii_kept')
    deps=['r519/input.json','r696/refined_source.json','r653/refined_source.json',
          'r684/acquired_nodes.json','r690/acquired_nodes.json','r694/acquired_nodes.json',
          'r563/denominator_discrepancy.py','r630/recover_carrier.py','r501/flattened_laplace.py',
          'r501/review/scalar_flatten.py','r718/signed_left_laplace.json',
          'r719/signed_cutoff_tail.json','r720/signed_cutoff_tail.json','r721/signed_cutoff_tail.json',
          'r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'conditional complete R641 strict tail and actual 4/5 level screen',
         'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
         'component':KEY,'old_bits':480,'new_bits':488,'stale_requested_endpoint':-29705,
         'acquisition_chain':acquisition_chain,'already_acquired_j':J,'head_terms':H,
         'first_head_j':J+1,'last_head_j':J+H,'first_strict_remaining_j':J+H+1,
         'historical_spacing':'1/90','weight':'1/360','prefix_C2':str(budget['C2']),
         'prefix_C3':str(budget['C3']),'mean':str(mu),'D':str(Dq),
         'old_complete_cap':errors[KEY],'signed_head':st(head,600),'nodes':nodes,
         'head_diagnostics':diag,'integral_remainder':st(integ),'geometric_remainder':st(geom),
         'strict_next_node_ratio':st(ratio),'complete_signed_tail_bounds':[st(tail.lower()),st(tail.upper())],
         'all_twenty_original_components':errors,'fifteen_untargeted_components':remaining,
         'retained_signed_occurrences':dict(zip(signed_keys,zip(centers,radii))),
         'finite_grid_sha256':hashlib.sha256(source['finite_grid'].encode()).hexdigest(),
         'finite_radius_retained':source['serialized_finite_radius'],
         'reverse_conversion_explicit_radius_retained':source['reverse_conversion_explicit_radius'],
         'previous_parent_level_bounds':oldpoint['complete_parent_level_bounds'],
         'complete_parent_level_bounds':[st(value.lower()),st(value.upper())],
         'point_width_ratio':st((value.upper()-value.lower())/(oldval.upper()-oldval.lower())),
         'anchor_rows':rows,'chosen_v':'3/4','conditional_covered_set':'W intersect (-infinity,x60(3/4)]',
         'conditional_original_root_band':'0<l<h<3/4','uniform_outward_upper':'-6.503463871236628e-297',
         'both_original_equations_retained':True,'literal_N':'ceil(1/(2Delta))',
         'both_anchored_errors_retained':True,'retained_gap_barrier':oldpoint['retained_gap_barrier'],
         'shift61_used':False,'original_pair_excluded':False,
         'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,
         'verified_milestone_delta':0,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'signed_r641_tail.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['already_acquired_j','signed_head','geometric_remainder',
          'complete_signed_tail_bounds','complete_parent_level_bounds','point_width_ratio','anchor_rows','total_checks']},indent=2))


if __name__=='__main__': main()
