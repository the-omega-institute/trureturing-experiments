"""Independent directed LEFT448 acquisition and complete physical consumer.

All-prefix and physical realization suppliers remain assumptions; no Lean claim.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
checks = Counter()

def ck(p, name):
    assert p, name
    checks[name] += 1

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read(p):
    return json.loads((ROOT / p).read_text())

def exact(q):
    q = F(q)
    return arb(q.numerator) / q.denominator

def show(x, digits=200):
    return x.str(digits, more=True)

def module(name, path):
    spec = spec_from_file_location(name, ROOT / path)
    m = module_from_spec(spec)
    spec.loader.exec_module(m)
    return m

ctx.prec = 4096
prior = read('r743/left384.json')
baseline = read('r742/second_right_discrete.json')
left224 = read('r737/signed_composite_left.json')
inp = read('r519/input.json')
source = read('r696/refined_source.json')
composite = read('r657/refined_source.json')
for p, h in prior['dependency_sha256'].items():
    ck(digest(ROOT / p) == h, 'direct_prior_supplier_identity')
ck(digest(ROOT / 'r743/left384.py') == prior['program_sha256'], 'prior_program_identity')
ck(prior['last_head_j'] == -123620 and prior['first_strict_remaining_j'] == -123621
   and prior['cumulative_head_terms'] == 384, 'LEFT384_endpoint')
retained_indices = []
for path in ['r736/signed_composite_left.json', 'r737/signed_composite_left.json', 'r743/left384.json']:
    retained_indices.extend(v['j'] for v in read(path)['nodes'])
ck(retained_indices == list(range(-123237, -123621, -1)), 'all384_inherited_nodes_contiguous')
ck([v['j'] for v in composite['nodes']] == list(range(-123236, -120805)), 'original2431_nodes')
fresh_indices = list(range(-123621, -123685, -1))
ck(len(fresh_indices) == 64 and not set(fresh_indices).intersection(retained_indices)
   and not set(fresh_indices).intersection(range(-123236, -120709)), 'exact64_fresh_and_disjoint')
A, S = int(inp['A']), int(inp['S'])
yc = F(int(inp['y_num']), int(inp['y_den']))
aq = F(int(inp['a_num']), int(inp['a_den']))
ck(yc % 1 == F(A, S) and aq == -2 * (1/(yc+F(1, 1000))+1/(yc+F(2, 2001))), 'literal_source_phase_coefficient')
K, L = 2**488, 2**496
budget = module('review744_budget', 'r563/denominator_discrepancy.py')
bK, bL = (budget.budget(F(A, S), n) for n in [K, L])
for n, b in [(K, bK), (L, bL)]:
    ck({k:str(v) for k,v in b.items()} == left224['prefix_budgets'][str(n)], 'exact_budget_values')
mu = exact(F(1, 6*S*S))
a = exact(aq)
C2K, C2L = exact(bK['C2']), exact(bL['C2'])
C3 = exact(bK['C3']+bL['C3'])
h = w = exact(F(1, 360))

def complete_caps(T):
    direct = w * (mu*T/(2*h.expm1()) + C2L*T*T/(arb(1).exp()*(2*h).expm1())
                  + abs(a)*C3*T**3/(6*(3*h).expm1()))
    D = mu*(L*(L+1)-K*(K+1))/4 + C2L*L + abs(a)*C3/6
    cubic = w*D*T**3/(3*h).expm1()
    Ds = mu*(L*(L+1)+K*(K+1))/4 + C2L*(L-exact(F(1,2))) + C2K*(K-exact(F(1,2))) + abs(a)*C3/6
    separate = w*Ds*T**3/(3*h).expm1()
    return direct, cubic, separate

jet = module('review744_jet', 'r501/flattened_laplace.py')
evaluators = {n:jet.Evaluator(n+1, A, S) for n in [K,L]}
fresh_head = arb(0)
nodes = []
for j in fresh_indices:
    t = exact(F(j,360)).exp()
    v = (jet.extract(evaluators[L].flattened(t), a)-jet.extract(evaluators[K].flattened(t), a))*t**3/720
    ck(v.rad() < arb('1e-900'), 'node_precision')
    envelope = w*(mu*t/2+C2L*t*t/arb(1).exp()+abs(a)*C3*t**3/6)
    ck(abs(v) < envelope, 'direct_interval_node_envelope')
    serialized = show(v,600)
    ck(arb(serialized).contains(v), 'outward_node_serialization')
    nodes.append({'j':j, 'coordinate':str(F(j,360)), 'weight':'1/360', 'value':serialized})
    fresh_head += v
direct, cubic, separate = complete_caps(exact(F(-123684,360)).exp())
ck(0 < direct < cubic and direct < separate, 'selected_direct_complete_cap')
rho = direct.upper()
ck(arb(0,arb(prior['selected_complete_remainder']).upper()).contains(fresh_head+arb(0,rho)), 'fresh64_complete_remainder_nests')
head = arb(prior['signed_head'])+fresh_head
ctx.prec = 60000
signed = prior['retained_twelve_signed_occurrences']
three = prior['three_untouched_components']
errors = prior['all_twenty_original_components']
ck(errors == source['error_components'] and len(errors)==20 and len(signed)==12 and len(three)==3, 'all20_occurrence_count')
ck(set(signed) | set(three) | {'source','odd_left','second_odd_left','odd_right','second_odd_right'} == set(errors), 'all20_disjoint_partition')
ck(prior['RIGHT96_head_retained'] == baseline['RIGHT96_head_retained']
   and prior['RIGHT96_remainder_retained'] == baseline['RIGHT96_remainder_retained'], 'RIGHT96_unchanged')
two = prior['retained_two_suppliers']
ck(two == left224['two_untouched_composite_suppliers'], 'two_composite_suppliers_unchanged')
surcharge = arb(prior['serialization_surcharge_retained']).upper()
comp_radius = (sum((arb(v).upper() for v in two.values()),arb(0))
               + arb(prior['RIGHT96_remainder_retained']).upper()+surcharge+rho).upper()
common_radius = sum((arb(v[1]).upper() for v in signed.values()),arb(0))
common_radius += sum((arb(v).upper() for v in three.values()),arb(0))
common_radius += sum((arb(v).upper() for v in prior['retained_four_other_remainders'].values()),arb(0))
centers = [arb(source['finite_grid']), head, arb(prior['RIGHT96_head_retained']), arb(baseline['signed32_head_retained'])]
centers += [arb(v[0]) for v in signed.values()]
source_lo = sum((v.lower() for v in centers),arb(0)) - common_radius - comp_radius
source_hi = sum((v.upper() for v in centers),arb(0)) + common_radius + comp_radius
ck(source['serialized_finite_radius'] == baseline['finite_radius_retained']
   and source['reverse_conversion_explicit_radius'] == baseline['reverse_conversion_explicit_radius_retained'], 'finite_conversion_allowances')
sm, phy, native = (read(p) for p in ['r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'])
c = native['centers'][-1]
q, q0 = int(c['q']), int(c['qprev'])
U0 = F(*map(int,c['r']))*q
ck(U0.denominator == 1,'integral_chart_numerator')
U0 = int(U0)
U1,rem = divmod(U0*q0+1,q)
D,E = 166884076*q+34305871*q0, 2768313*q+569074*q0
P,R = 166884076*U0+34305871*U1, 2768313*U0+569074*U1
ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D==-1 and D>0 and E>0, 'original_chart_orientation')
def x(v):
    v=F(v)
    return (P*v+R)/(D*v+E)
Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
sc = arb(sm['original_window_coordinate'])
displacement = exact(x(1)-yc)
ck(Y.rad()<1 and -1<sc+Y*displacement<1 and 2/Y<exact(F(1,2)), 'reference_same_window')
ck(sm['smooth_floor_places']==4037,'complete_smooth_floor')
smooth_lo = exact(F(int(sm['smooth_floor']),10**4037))
smooth_hi = exact(F(int(sm['smooth_floor'])+1,10**4037))
green = max(arb(sm['complete_Green_error']).upper(), sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
transport = (abs(displacement)*(exact(F(31,2))-abs(displacement).log())).upper()
lo = smooth_lo-source_hi+(Y*displacement).lower()-green-transport
hi = smooth_hi-source_lo+(Y*displacement).upper()+green+transport
ck(arb(prior['complete_parent_level_bounds'][0])<lo<hi<arb(prior['complete_parent_level_bounds'][1]), 'complete_parent_interval_nests')
m,M = Y-1-5/Y,Y+1+5/Y
eps = arb('1e-300')
ck(exact(F(1,2))-m < eps.log(), 'global_uniform_transport')
rows=[]
for v in map(F,['503/1000','63/125','101/200','17/33','18/35','19/37','20/39']):
    xv=x(v)
    d=xv-x(1)
    ck(d==(1-v)/((D*v+E)*(D+E))>0,'exact_displacement_full_denominators')
    da=exact(d)
    coordinate=sc+Y*exact(xv-yc)
    ck(0<da<exact(F(1,2)) and -1<coordinate<1, 'anchor_same_window')
    omega=da*(exact(F(3,2))-da.log())
    lower=lo+m*da-omega-eps
    upper=hi+M*da+omega+eps
    # Remove the current LEFT uncertainty, then optimize its signed value in [-rho,rho].
    optimistic=(hi-rho)+(M*da).upper()+omega.upper()+eps-rho
    arg=(1000*xv+1)/(2001*xv+2)
    ck(xv.denominator==D*v.numerator+E*v.denominator,'full_reduced_denominator')
    if v==F(503,1000):ck(lower>0,'requested_positive_uniform_anchor')
    if v==F(17,33):ck(upper<0,'requested_negative_uniform_anchor')
    rows.append({'v':str(v),'uniform_right_lower':show(lower.lower()),'uniform_left_upper':show(upper.upper()),
       'fixed_LEFT_only_floor':show(optimistic.lower()), 'window_coordinate':show(coordinate),
       'physical_displacement':show(da),'denominator_digits':[len(str(xv.denominator)),len(str(arg.denominator))],
       'uniform_positive_certified':bool(lower>0),'uniform_negative_certified':bool(upper<0)})
paths=['r743/left384.json','r743/left384.py','r742/second_right_discrete.json','r737/signed_composite_left.json',
 'r736/signed_composite_left.json','r519/input.json','r696/refined_source.json','r657/refined_source.json',
 'r563/denominator_discrepancy.py','r501/flattened_laplace.py','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
result={'scope':'independent complete original LEFT448','program_sha256':digest(Path(__file__)),
 'dependency_sha256':{p:digest(ROOT/p) for p in paths},'new_node_count':64,'first_head_j':-123621,
 'last_head_j':-123684,'first_strict_remaining_j':-123685,'cumulative_head_terms':448,
 'spacing':'1/360','weight':'1/360','nodes':nodes,'fresh_signed_head':show(fresh_head,600),'signed_head':show(head,600),
 'direct_interval_exact_remainder':show(direct),'global_interval_cubic_remainder':show(cubic),
 'sum_full_prefix_cubic_remainder':show(separate),'selected_complete_remainder':show(rho),
 'complete_left_tail_bounds':[show((head-rho).lower()),show((head+rho).upper())],
 'new_composite_radius':show(comp_radius),'all_twenty_original_components':errors,
 'retained_twelve_signed_occurrences':signed,'three_untouched_components':three,
 'complete_parent_level_bounds':[show(lo.lower()),show(hi.upper())],'anchor_rows':rows,
 'both_actual_roots_in_same_window_required':True,'both_original_equations_required':True,
 'both_anchored_errors_retained':True,'literal_N':'ceil(1/(2Delta))','retained_gap_barrier':prior['retained_gap_barrier'],
 'physical_source_realization_verified':False,'universal_prefix_validity_verified':False,
 'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,
 'verified_milestone_delta':0,'checks':dict(checks),'total_checks':sum(checks.values())}
(HERE/'left448_review.json').write_text(json.dumps(result,indent=2)+'\n')
print('ASSERTIONS',result['total_checks'])
for k in ['fresh_signed_head','signed_head','selected_complete_remainder','global_interval_cubic_remainder','sum_full_prefix_cubic_remainder','new_composite_radius','complete_parent_level_bounds']:
    print(k,result[k])
for row in rows:print(row['v'],row['uniform_right_lower'][:48],row['uniform_left_upper'][:48],row['fixed_LEFT_only_floor'][:48])
print('SOURCE_SHA256',digest(Path(__file__)))
print('RESULT_SHA256',digest(HERE/'left448_review.json'))
