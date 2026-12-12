"""Complete historical second-coset cubic remainder, without reacquisition.

Directed conditional physical-source diagnostics; not a Lean certificate.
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
def ck(p, label):
    assert p, label
    C[label] += 1
def rd(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(v): return v.str(180, more=True)

def main():
    ctx.prec = 60000
    old, bank, inp, src, sm, phy, native = map(rd, ['r739/cubic_tail.json',
        'r659/refined_source.json', 'r519/input.json', 'r696/refined_source.json',
        'r519/smooth.json', 'r558/joint_supplier.json', 'r611/native_child.json'])
    for p, h in old['dependency_sha256'].items():
        ck(sha(ROOT/p) == h, 'unchanged_inherited_direct_input')
    ck(sha(ROOT/'r739/cubic_tail.py') == old['program_sha256'], 'unchanged_inherited_program')
    ck(sha(ROOT/'r659/acquire_joint_cosets.py') == bank['program_sha256'], 'actual_historical_bank_program')
    for p, h in bank['dependency_sha256'].items():
        ck(sha(ROOT/p) == h, 'unchanged_historical_bank_input')
    nodes = [n for n in bank['nodes'] if n['bank'] == 'second_odd_left']
    ck([n['j'] for n in nodes] == list(range(-122985, -121836, 2)), 'all_575_acquired_indices_once')
    ck(len(nodes) == 575 and bank['actual_integrand_K_bits'] == 488 and bank['K_bits'] == 496,
       'historical_full_cutoff_distinguished_from_global_increment')
    for n in nodes:
        ck(Q(n['coordinate']) == Q(n['j'],360) and Q(n['weight']) == Q(1,360),
           'every_existing_node_coordinate_and_weight')
    ck(sum((arb(n['weighted_value']) for n in nodes),arb(0)).overlaps(
       arb(bank['signed_added_blocks']['second_odd_left'])), 'historical_signed_bank_reproduced_not_readded')
    errors = old['all_twenty_original_components']
    six, signed = old['six_untouched_components'], old['retained_twelve_signed_occurrences']
    ck(errors == src['error_components'] and len(errors) == 20, 'same_twenty_original_occurrences')
    ck(six['second_odd_left'] == bank['complete_remaining_tails']['second_odd_left'] ==
       bank['error_components']['second_odd_left'] == errors['second_odd_left'], 'exact_current_supplier_identity')
    five = {k:v for k,v in six.items() if k != 'second_odd_left'}
    ck(len(signed) == 12 and len(five) == 5 and set(signed)|set(five)|{
       'source','odd_left','second_odd_left'} == set(errors), 'complete_twenty_partition')
    K, A, S = 2**488, int(inp['A']), int(inp['S'])
    yc, a = Q(int(inp['y_num']),int(inp['y_den'])), Q(int(inp['a_num']),int(inp['a_den']))
    ck(yc%1 == Q(A,S) and a == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),
       'original_phase_and_both_denominators')
    spec = spec_from_file_location('budget_r740', ROOT/'r563/denominator_discrepancy.py')
    budget_module = module_from_spec(spec); spec.loader.exec_module(budget_module)
    budget = budget_module.budget(Q(A,S),K)
    mu, c2, c3 = Q(1,6*S*S), budget['C2'], budget['C3']
    ck((mu,c2,c3)==tuple(map(Q,[old['mu'],old['C2_K'],old['C3_K']])), 'same_exact_recomputed_prefix_budgets')
    D = mu*K*(K+1)/4+c2*(K-Q(1,2))+abs(a)*c3/6
    ck(D == Q(old['Dhalf']), 'literal_half_cubic_coefficient')
    T, s, w = (arb(-122985)/360).exp(), arb(1)/180, arb(1)/360
    cubic = w*aa(D)*T**3/(3*s).expm1()
    radius = cubic.upper()
    old_radius = arb(six['second_odd_left']).upper()
    ck(0 < cubic < old_radius, 'complete_strict_tail_improved_without_new_nodes')
    ck(arb(old['selected_complete_cubic_remainder']).contains(
       arb(1)/360*aa(D)*(arb(-122990)/360).exp()**3/(arb(1)/30).expm1()), 'prior_odd_left_unchanged')
    # A finite partition of the complete strict cubic majorant: no k=0 charge.
    for terms in [1,2,32,64,575]:
        partial = sum((w*aa(D)*(T*(-k*s).exp())**3 for k in range(1,terms+1)),arb(0))
        rest = cubic*(-3*terms*s).exp()
        ck((partial+rest).overlaps(cubic) and 0<partial<cubic, 'strict_grid_complete_partition')
    center = arb(src['finite_grid'])+sum((arb(v[0]) for v in signed.values()),arb(0))
    for k in ['LEFT224_head_retained','RIGHT96_head_retained','signed32_head_retained']:
        center += arb(old[k])
    complement = sum((arb(v[1]).upper() for v in signed.values()),arb(0))
    complement += sum((arb(v).upper() for v in five.values()),arb(0))
    complement += arb(old['complete_composite_radius_retained']).upper()
    complement += arb(old['selected_complete_cubic_remainder']).upper()
    source = lambda cap: center+arb(0,(complement+cap).upper())
    previous_source, new_source = source(old_radius), source(radius)
    ck(previous_source.contains(new_source), 'complete_physical_source_nested')
    chart = native['centers'][-1]
    q,q0=int(chart['q']),int(chart['qprev'])
    U0 = Q(*map(int,chart['r']))*q
    ck(U0.denominator == 1, 'chart_original_numerator')
    U0=int(U0); U1, rem=divmod(U0*q0+1,q)
    D60,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem == 0 and U1*q-U0*q0 == 1 and P*E-R*D60 == -1 and D60>0 and E>0,
       'exact_negative_chart_determinant')
    x = lambda v: (P*Q(v)+R)/(D60*Q(v)+E)
    x0, Y = x(1), arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d, sc = aa(x0-yc), arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2, 'reference_same_convex_original_window')
    scale=10**4037
    ck(sm['smooth_floor_places']==4037, 'full_smooth_floor')
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(e).upper() for e in sm['Green_error_components']),arb(0)).upper())
    transport=abs(d)*(arb(31)/2-abs(d).log())
    level=lambda z: smooth-z+Y*d+arb(0,green)+arb(0,transport.upper())
    oldval,val=level(previous_source),level(new_source)
    for got,saved in zip([oldval.lower(),oldval.upper()],old['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'), 'complete_R739_parent_reproduced')
    ck(oldval.contains(val) and val<0, 'whole_rebuilt_physical_parent_nested')
    m,M=Y-1-5/Y,Y+1+5/Y
    ck(arb(1)/2-m<arb('1e-300').log(), 'uniform_left_cost_below_1e_minus300')
    center_lower = arb(src['finite_grid']).lower()+sum((arb(v[0]).lower() for v in signed.values()),arb(0))
    for k in ['LEFT224_head_retained','RIGHT96_head_retained','signed32_head_retained']:
        center_lower += arb(old[k]).lower()
    B0=aa(Q(int(sm['smooth_floor'])+1,scale))-center_lower+(Y*d).upper()+green+transport.upper()+complement.upper()
    rows=[]
    for v in map(Q,['7/13','8/15','9/17','1/2']):
        r,delta=x(v),x(v)-x0
        ck(delta==(1-v)/((D60*v+E)*(D60+E))>0, 'literal_full_denominator_displacement')
        ds=aa(delta)
        ck(0<ds<arb(1)/2 and -1<sc+Y*aa(r-yc)<1, 'anchor_in_same_window_and_modulus_domain')
        omega=ds*(arb(3)/2-ds.log())
        lo,hi=val.lower()+m*ds-omega,val.upper()+M*ds+omega
        uniform=hi+arb('1e-300')
        best=B0+(M*ds).upper()+omega.upper()-radius
        if v in [Q(8,15),Q(9,17)]: ck(uniform<0, 'complete_uniform_negative_at_both_anchors')
        if v==Q(1,2): ck(lo<0<hi and best>0, 'second_odd_left_only_cannot_certify_half')
        Harg=(1000*r+1)/(2001*r+2)
        ck(r.denominator==D60*v.numerator+E*v.denominator,'physical_denominator_reduced_without_loss')
        rows.append({'v':str(v),'displacement':st(ds),'window_coordinate':st(sc+Y*aa(r-yc)),
          'level_lower':st(lo.lower()),'level_upper':st(hi.upper()),'uniform_left_upper':st(uniform.upper()),
          'fixed_second_odd_left_only_certificate_floor':st(best.lower()),
          'denominator_digits':[len(str(r.denominator)),len(str(Harg.denominator))]})
    ck(src['serialized_finite_radius']==old['finite_radius_retained'] and
       src['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius_retained'],
       'full_finite_carrier_and_reverse_allowances')
    deps=['r739/cubic_tail.json','r739/cubic_tail.py','r659/refined_source.json','r659/acquire_joint_cosets.py',
          'r563/denominator_discrepancy.py','r519/input.json','r696/refined_source.json',
          'r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'conditional strict historical second_odd_left cubic tail replacement',
      'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
      'K':str(K),'actual_integrand_K_bits':488,'global_integrand_K_bits':496,'Dhalf':str(D),
      'mu':str(mu),'C2_K':str(c2),'C3_K':str(c3),'a':str(a),
      'last_acquired_left_j':-122985,'first_strict_remaining_j':-122987,'index_step':-2,
      'weight':'1/360','effective_log_spacing':'1/180','acquired_bank_terms_retained':575,
      'new_node_count':0,'historical_signed_bank_not_readded':True,
      'selected_complete_cubic_remainder':st(cubic),'old_complete_remainder':six['second_odd_left'],
      'all_twenty_original_components':errors,'retained_twelve_signed_occurrences':signed,
      'five_untouched_components':five,'odd_left_cubic_remainder_retained':old['selected_complete_cubic_remainder'],
      **{k:old[k] for k in ['LEFT224_head_retained','LEFT224_remainder_retained','RIGHT96_head_retained',
        'RIGHT96_remainder_retained','signed32_head_retained','complete_composite_radius_retained',
        'finite_radius_retained','reverse_conversion_explicit_radius_retained','retained_gap_barrier']},
      'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],
      'point_width_ratio':st((val.upper()-val.lower())/(oldval.upper()-oldval.lower())),
      'anchor_rows':rows,'same_window_required_for_both_roots':True,'both_original_equations_retained':True,
      'literal_N':'ceil(1/(2Delta))','both_anchored_errors_retained':True,
      'physical_source_realization_verified':False,'universal_prefix_validity_verified':False,
      'Lean_acceptance_claimed':False,'verified_milestone_delta':0,'original_pair_excluded':False,
      'shift61_used':False,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'second_cubic.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['selected_complete_cubic_remainder','complete_parent_level_bounds',
       'point_width_ratio','anchor_rows','total_checks']},indent=2))

if __name__ == '__main__': main()
