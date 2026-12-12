"""Directed LEFT512 acquisition with the complete inherited physical consumer.

Original-prefix and physical-realization suppliers remain conditional.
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
def outward(v, n=600):
    """Retain the entire original ball when serializing an uncertain head."""
    text=st(v,n)
    if arb(text).contains(v): return text
    allowance=max(v.rad(),abs(v.mid())*arb(10)**(2-n)).upper()
    for _ in range(8):
        text=st(v+arb(0,allowance),n)
        if arb(text).contains(v): return text
        allowance*=2
    raise ArithmeticError('outward ball serialization failed')
def load(name, p):
    spec = spec_from_file_location(name, ROOT/p)
    m = module_from_spec(spec); spec.loader.exec_module(m)
    return m

def main():
    ctx.prec = 4096
    inp, prior, old, src, legacy = map(rd, [
        'r519/input.json', 'r748/second_right2357.json', 'r744/left448.json',
        'r696/refined_source.json', 'r737/signed_composite_left.json'])
    ck(sha(ROOT/'r519/input.json') ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'literal_input_identity')
    for doc, p in [(prior, 'r748/second_right2357.py'), (old, 'r744/left448.py')]:
        ck(sha(ROOT/p) == doc['program_sha256'], 'inherited_program_identity')
        for d, digest in doc['dependency_sha256'].items():
            ck(sha(ROOT/d) == digest, 'inherited_direct_dependency_identity')
    ck(old['last_head_j'] == -123684 and old['first_strict_remaining_j'] == -123685
       and old['cumulative_head_terms'] == 448, 'actual_LEFT448_endpoint')
    inherited = sum(([row['j'] for row in rd(p)['nodes']] for p in [
        'r736/signed_composite_left.json', 'r737/signed_composite_left.json',
        'r743/left384.json', 'r744/left448.json']), [])
    ck(inherited == list(range(-123237, -123685, -1)), 'complete_LEFT448_acquired_bank')
    fresh = list(range(-123685, -123749, -1))
    ck(len(fresh) == 64 and not set(fresh) & set(inherited), 'exactly64_fresh_nodes')
    comp = rd('r657/refined_source.json')
    ck([r['j'] for r in comp['nodes']] == list(range(-123236, -120805)),
       'original_composite_grid')
    ck(not set(fresh) & set(range(-123236, -120709)), 'no_original_or_RIGHT96_overlap')
    A, S, K, L = int(inp['A']), int(inp['S']), 2**488, 2**496
    yc, aq = Q(int(inp['y_num']), int(inp['y_den'])), Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == Q(A, S) and aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001)))
       and abs(aq) < 1, 'original_phase_full_denominators_and_coefficient')
    budget = load('budget749', 'r563/denominator_discrepancy.py')
    budgets = {n: budget.budget(Q(A,S), n) for n in [K,L]}
    ck({str(n): {k:str(v) for k,v in b.items()} for n,b in budgets.items()}
       == legacy['prefix_budgets'], 'same_prefix_budget_values_not_universal_proof')
    mu, a = aa(Q(1,6*S*S)), aa(aq)
    cL, c3 = aa(budgets[L]['C2']), aa(budgets[K]['C3']+budgets[L]['C3'])
    h = w = arb(1)/360
    D = mu*(L*(L+1)-K*(K+1))/4+cL*L+abs(a)*c3/6
    coeffs = [mu/2, cL/arb(1).exp(), abs(a)*c3/6]
    def caps(t):
        direct = w*sum((b*t**p/(p*h).expm1() for p,b in enumerate(coeffs,1)), arb(0))
        cubic = w*D*t**3/(3*h).expm1()
        return direct, cubic
    pair = load('pair749', 'r630/recover_carrier.py')
    jet = load('jet749', 'r501/flattened_laplace.py')
    pe = {n:pair.Paired(A,S,n+1,a) for n in [K,L]}
    je = {n:jet.Evaluator(n+1,A,S) for n in [K,L]}
    freshhead, nodes = arb(0), []
    for j in fresh:
        t = (j*h).exp()
        v = (pe[L].value(t)-pe[K].value(t))*w*t**3/2
        other = (jet.extract(je[L].flattened(t),a)-jet.extract(je[K].flattened(t),a))*w*t**3/2
        ck(v.overlaps(other) and abs(v-other) < arb('1e-550'), 'paired_sevenjet_node_agreement')
        ck(v.rad() < arb('1e-900'), 'directed_node_precision')
        ck(abs(v) < w*sum((b*t**p for p,b in enumerate(coeffs,1)),arb(0)),
           'direct_interval_node_envelope')
        text = st(v,600)
        ck(arb(text).contains(v), 'outward_node_serialization')
        nodes.append({'j':j,'coordinate':str(Q(j,360)),'weight':'1/360','value':text})
        freshhead += v
    T = (fresh[-1]*h).exp()
    direct, cubic = caps(T)
    radius = min(direct.upper(), cubic.upper())
    ck(0 < direct < cubic, 'selected_direct_complete_tail_cap')
    oldradius = arb(old['selected_complete_remainder']).upper()
    ck(arb(0,oldradius).contains(freshhead+arb(0,radius)), 'head_plus_entire_strict_tail_nests')
    # These partitions retain the complete geometric continuation after each cutoff.
    for p,b in enumerate(coeffs,1):
        ratio = (-p*h).exp()
        ck(0 < ratio < 1, 'complete_majorant_ratio_domain')
        full = w*b*T**p*ratio/(1-ratio)
        ck(full.overlaps(w*b*T**p/(p*h).expm1()), 'strict_tail_geometric_identity')
        for cutoff in [1,2,8,32,128]:
            part = w*b*T**p*ratio*(1-ratio**cutoff)/(1-ratio)
            rest = full*ratio**cutoff
            ck((part+rest).overlaps(full), 'partition_includes_complete_infinite_remainder')
    head = arb(old['signed_head'])+freshhead
    headtext = outward(head)
    ck(arb(headtext).contains(head), 'outward_cumulative_head_serialization')
    ctx.prec = 60000
    two = old['retained_two_suppliers']
    subcaps = [arb(v).upper() for v in two.values()]
    subcaps += [arb(old['RIGHT96_remainder_retained']).upper(),
                arb(old['serialization_surcharge_retained']).upper()]
    composite_fixed = sum(subcaps,arb(0))
    newcomp = (composite_fixed+radius).upper()
    ck(abs(composite_fixed+oldradius-arb(old['new_composite_radius'])) < arb('1e-470'),
       'old_composite_rebuilt_from_all_individual_suppliers')
    errors = prior['all_twenty_original_components']
    ck(errors == old['all_twenty_original_components'] == src['error_components']
       and len(errors) == 20, 'all_twenty_original_occurrences_retained')
    heads = prior['all_retained_centers']+[prior['signed_new_head']]
    caps_before = prior['all_retained_radii']+[prior['complete_strict_remainder']]
    ck(heads.count(old['signed_head']) == 1 and caps_before.count(old['new_composite_radius']) == 1,
       'only_LEFT_head_and_composite_radius_replaced')
    newheads, newcaps = heads.copy(), caps_before.copy()
    newheads.remove(old['signed_head']); newheads.append(headtext)
    newcaps.remove(old['new_composite_radius']); newcaps.append(st(newcomp))
    ck(prior['signed_new_head'] in newheads and prior['complete_strict_remainder'] in newcaps,
       'native_second_right2357_and_complete_tail_retained')
    ck(old['RIGHT96_head_retained'] in newheads, 'RIGHT96_head_retained')
    center = sum(map(arb,newheads),arb(0))
    totalrad = sum((arb(v).upper() for v in newcaps),arb(0))
    before_source = sum(map(arb,heads),arb(0))+arb(0,sum((arb(v).upper() for v in caps_before),arb(0)).upper())
    source = center+arb(0,totalrad.upper())
    ck(before_source.contains(source), 'whole_twenty_occurrence_source_nests')
    sm, phy, native = map(rd,['r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'])
    cc = native['centers'][-1]; q,q0 = int(cc['q']),int(cc['qprev'])
    U0 = Q(*map(int,cc['r']))*q
    ck(U0.denominator == 1, 'integer_chart_numerator')
    U0 = int(U0); U1,rem = divmod(U0*q0+1,q)
    D60,E = 166884076*q+34305871*q0,2768313*q+569074*q0
    P,R0 = 166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem == 0 and U1*q-U0*q0 == 1 and P*E-R0*D60 == -1 and D60 > 0 and E > 0,
       'literal_decreasing_original_chart')
    x = lambda v:(P*Q(v)+R0)/(D60*Q(v)+E)
    x0 = x(1); Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d, sc = aa(x0-yc),arb(sm['original_window_coordinate'])
    ck(Y.rad() < 1 and -1 < sc+Y*d < 1 and 2/Y < arb(1)/2, 'reference_same_original_W')
    ck(sm['smooth_floor_places'] == 4037, 'full_smooth_floor_retained')
    scale = 10**4037
    smooth = aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport = abs(d)*(arb(31)/2-abs(d).log())
    level = lambda z:smooth-z+Y*d+arb(0,green)+arb(0,transport.upper())
    before, val = level(before_source),level(source)
    for got,saved in zip([before.lower(),before.upper()],prior['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved)) < arb('1e-470'), 'whole_R748_physical_level_reproduced')
    ck(before.contains(val) and val < 0, 'whole_physical_subtraction_nests')
    ck(src['serialized_finite_radius'] == rd('r747/signed_odd_tail.json')['finite_serialization_retained'],
       'finite_serialization_retained')
    ck(src['reverse_conversion_explicit_radius'] == rd('r747/signed_odd_tail.json')['reverse_conversion_retained'],
       'reverse_conversion_allowance_retained')
    m,M,eps = Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(arb(1)/2-m < eps.log(), 'full_uniform_transport_cost')
    # Direct endpoint budget: remove the complete composite cap and add its fixed
    # constituents. Never subtract a radius from an already rounded parent ball.
    fixedcaps = caps_before.copy(); fixedcaps.remove(old['new_composite_radius'])
    fixedcaps += list(two.values())+[old['RIGHT96_remainder_retained'],old['serialization_surcharge_retained']]
    fixedrad = sum((arb(v).upper() for v in fixedcaps),arb(0))
    B0 = (aa(Q(int(sm['smooth_floor'])+1,scale))
          -sum((arb(v).lower() for v in newheads),arb(0))
          +(Y*d).upper()+green+transport.upper()+fixedrad)
    rows = []
    for v in map(Q,['101/200','253/500','507/1000','19/37','58/113','39/76','20/39','21/41','22/43','1/2']):
        point,delta = x(v),x(v)-x0
        ck(delta == (1-v)/((D60*v+E)*(D60+E)) > 0, 'full_denominator_displacement')
        ds,coord = aa(delta),sc+Y*aa(point-yc)
        ck(0 < ds < arb(1)/2 and -1 < coord < 1, 'tested_anchor_same_W')
        omega = ds*(arb(3)/2-ds.log())
        lo,hi = val.lower()+m*ds-omega-eps,val.upper()+M*ds+omega+eps
        ck(abs(before.upper()+M*ds+omega+eps-hi-(oldradius+freshhead-radius)) < arb('1e-305'),
           'physical_source_subtraction_direction')
        anchor = (M*ds).upper()+omega.upper()+eps
        current,best = B0+anchor+radius,B0+anchor-radius
        ck(current < hi and abs(current-hi) < arb('3e-305'), 'direct_upper_inside_parent_ball')
        if v == Q(101,200): ck(lo > 0, 'requested_uniform_positive_sign')
        if v == Q(39,76): ck(hi < 0, 'requested_uniform_negative_sign')
        arg = (1000*point+1)/(2001*point+2)
        ck(point.denominator == D60*v.numerator+E*v.denominator, 'full_reduced_physical_denominator')
        rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),
                     'individual_endpoint_current_upper':st(current.upper()),'LEFT_only_best_upper':st(best.lower()),
                     'window_coordinate':st(coord),'physical_displacement':st(ds),
                     'physical_denominator':str(point.denominator),'Hphys_denominator':str(arg.denominator)})
    deps = ['r519/input.json','r748/second_right2357.py','r748/second_right2357.json',
            'r744/left448.py','r744/left448.json','r736/signed_composite_left.json',
            'r737/signed_composite_left.json','r743/left384.json','r657/refined_source.json',
            'r696/refined_source.json','r563/denominator_discrepancy.py','r630/recover_carrier.py',
            'r501/flattened_laplace.py','r501/review/scalar_flatten.py','r519/smooth.json',
            'r558/joint_supplier.json','r611/native_child.json','r747/signed_odd_tail.json']
    out = {'scope':'conditional complete LEFT512 and all twenty original source occurrences',
           'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
           'trureturing_input_commit':'5019e7e5695ef13d81ffb7db68657ad7f7da11a9',
           'K_bits':488,'L_bits':496,'new_node_count':64,'prior_endpoint':-123684,
           'last_head_j':-123748,'first_strict_remaining_j':-123749,'cumulative_head_terms':512,
           'index_step':-1,'spacing':'1/360','weight':'1/360','nodes':nodes,
           'fresh_signed_head':st(freshhead,600),'signed_head':headtext,
           'T':st(T),'direct_interval_cap':st(direct),'global_finite_cubic_cap':st(cubic),
           'selected_complete_remainder':st(radius),'new_composite_radius':st(newcomp),
           'retained_two_suppliers':two,'RIGHT96_head_retained':old['RIGHT96_head_retained'],
           'RIGHT96_remainder_retained':old['RIGHT96_remainder_retained'],
           'serialization_surcharge_retained':old['serialization_surcharge_retained'],
           'all_twenty_original_components':errors,'all_retained_centers':newheads,'all_retained_radii':newcaps,
           'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],
           'anchor_rows':rows,'literal_N':'ceil(1/(2Delta))','gap_barrier_retained':prior['gap_barrier_retained'],
           'both_original_equations_retained':True,'both_actual_roots_same_W_required':True,
           'both_anchored_errors_retained':True,'universal_prefix_validity_verified':False,
           'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,
           'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,
           'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'left512.json').write_text(json.dumps(out,indent=2)+'\n')
    print('CHECKS',out['total_checks'],'FRESH',st(freshhead,30),'RADIUS',st(radius,30),'CUBIC',st(cubic,30))
    print('PARENT',*[arb(v).str(30) for v in out['complete_parent_level_bounds']])
    for row in rows:
        print(row['v'],arb(row['uniform_right_lower']).str(25),arb(row['uniform_left_upper']).str(25),
              'FLOOR',arb(row['LEFT_only_best_upper']).str(25))

if __name__ == '__main__': main()
