"""Independent native full-K488 RIGHT2356 and complete source reconstruction.

The node uses four direct exact Bernoulli coefficients with a complete finite
K remainder dominated by an infinite geometric sum. No jet evaluator is used.
Universal analytic and physical realization suppliers remain conditional.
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
ROOT = HERE.parents[1]
CK = Counter()

def ck(p, name):
    assert p, name
    CK[name] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT / p).read_text())
def aa(q):
    q = Q(q)
    return arb(q.numerator) / q.denominator
def st(x, digits=200): return x.str(digits, more=True)

ctx.prec = 5120
prior = rd('r744/left448.json')
baseline = rd('r742/second_right_discrete.json')
native = rd('r696/refined_source.json')
mesh = rd('r645/refined_source.json')
inp = rd('r519/input.json')
for path, digest in prior['dependency_sha256'].items():
    ck(sha(ROOT/path) == digest, 'direct_prior_dependency_identity')
ck(sha(ROOT/'r744/left448.py') == prior['program_sha256'], 'prior_program_identity')
ck(mesh['K_bits'] == native['historical_integrand_K_bits'] == 488 and mesh['right'] == 2352,
   'native_full_K488_endpoint')
ck(native['historical_right_last_included_j'] == 2352 and native['first_strict_omitted_j'] == 2356
   and native['right_coset_index_step'] == 4 and native['right_coset_coordinate_spacing'] == '1/90',
   'native_coset_exact_strict_endpoint')
ck(baseline['last_acquired_j'] == 2355 and baseline['first_strict_omitted_j'] == 2357
   and baseline['index_step'] == 2, 'separate_second_odd_coset')
ck(2356 % 4 == 2352 % 4 and 2356 % 4 != 2354 % 4 and 2356 % 2 != 2355 % 2,
   'new_native_node_distinct_from_other_cosets')
ck(prior['last_head_j'] == -123684 and prior['cumulative_head_terms'] == 448,
   'LEFT448_unchanged')
A, S = int(inp['A']), int(inp['S'])
yc = Q(int(inp['y_num']), int(inp['y_den']))
aq = Q(int(inp['a_num']), int(inp['a_den']))
ck(yc % 1 == Q(A,S) and aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),
   'literal_phase_and_both_full_coefficient_denominators')
ck(abs(aq) < 1 and 2**488 >= 5, 'uniform_Bernoulli_envelope_domain')
t = aa(Q(2356,360)).exp()
r = (-t).exp()
direct = arb(0)
terms = []
for n in range(1,5):
    v = Q((n*A) % S, S)
    B2 = v*v-v+Q(1,6)
    B3 = v*(v-Q(1,2))*(v-1)
    coeff = n*B2-aq*B3/3
    ck(abs(coeff) <= Q(5*n,24), 'actual_exact_coefficient_envelope')
    term = aa(coeff)*(-n*t).exp()*t**3/720
    terms.append({'n':n,'B2':str(B2),'B3':str(B3),'weighted_value':st(term,800)})
    direct += term
# Sum_{n>=5} n*r^n = r^5*(5-4r)/(1-r)^2. This dominates
# the ORIGINAL finite carrier 5<=n<=K, without changing its definition.
tail_n = 5*t**3*r**5*(5-4*r)/(17280*(1-r)**2)
node = direct+arb(0,tail_n.upper())
ck(0 < tail_n < arb('1e-1490') and node.rad() < arb('1e-1490'), 'direct_four_complete_K_node_precision')

def W(j):
    u=aa(Q(j,360)).exp()
    return 5*u**3*(-u).exp()/(17280*(-(-u).expm1())**2)

T=aa(Q(2360,360)).exp()
h=aa(Q(1,90))
q=h.exp()
ratio=(3*h-T*(q-1)).exp()
ck(T>3 and 0<ratio<1, 'uniform_discrete_geometric_domain')
rho=(W(2360)/(1-ratio)).upper()
oldR=arb(prior['three_untouched_components']['right']).upper()
ck(abs(node)<W(2356), 'native_node_within_uniform_envelope')
ck(arb(0,oldR).contains(node+arb(0,rho)), 'signed_native_head_plus_entire_strict_tail_nests')
for j in range(2360,2441,4):
    ck(W(j+4)<ratio*W(j), 'finite_ratio_diagnostic')
    ck(W(j+4)<W(j), 'finite_decrease_diagnostic')

ctx.prec=60000
signed=prior['retained_twelve_signed_occurrences']
three=prior['three_untouched_components']
errors=prior['all_twenty_original_components']
ck(len(signed)==12 and len(three)==3 and len(errors)==20,
   'all_twenty_occurrence_count')
ck(set(signed)|set(three)|{'source','odd_left','second_odd_left','odd_right','second_odd_right'}==set(errors),
   'all_twenty_disjoint_partition')
ck(three['right']==native['error_components']['right'], 'old_native_right_is_exact_occurrence')
ck(prior['RIGHT96_head_retained']==baseline['RIGHT96_head_retained'] and
   prior['RIGHT96_remainder_retained']==baseline['RIGHT96_remainder_retained'], 'RIGHT96_unchanged')
comp=(sum((arb(v).upper() for v in prior['retained_two_suppliers'].values()),arb(0))+
      arb(prior['RIGHT96_remainder_retained']).upper()+
      arb(prior['serialization_surcharge_retained']).upper()+
      arb(prior['selected_complete_remainder']).upper()).upper()
ck(abs(comp-arb(prior['new_composite_radius']))<arb('1e-470'), 'complete_composite_reproduced')
common=sum((arb(v[1]).upper() for v in signed.values()),arb(0))
common+=sum((arb(v).upper() for k,v in three.items() if k!='right'),arb(0))
common+=sum((arb(v).upper() for v in prior['retained_four_other_remainders'].values()),arb(0))
common+=comp
centers=[arb(native['finite_grid']),arb(prior['signed_head']),
         arb(prior['RIGHT96_head_retained']),arb(baseline['signed32_head_retained'])]
centers += [arb(v[0]) for v in signed.values()]
center_lo=sum((v.lower() for v in centers),arb(0))
center_hi=sum((v.upper() for v in centers),arb(0))
old_source_lo=center_lo-common-oldR
old_source_hi=center_hi+common+oldR
source_lo=center_lo+node.lower()-common-rho
source_hi=center_hi+node.upper()+common+rho
ck(old_source_lo<source_lo<source_hi<old_source_hi,'complete_source_endpoint_nesting')
ck(native['serialized_finite_radius']==baseline['finite_radius_retained'] and
   native['reverse_conversion_explicit_radius']==baseline['reverse_conversion_explicit_radius_retained'],
   'finite_serialization_and_explicit_reverse_uncertainties')
sm,phy,chart=(rd(p) for p in ['r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'])
c=chart['centers'][-1]
q0,qprev=int(c['q']),int(c['qprev'])
U0=Q(*map(int,c['r']))*q0
ck(U0.denominator==1,'chart_numerator_integrality')
U0=int(U0)
U1,rem=divmod(U0*qprev+1,q0)
D=166884076*q0+34305871*qprev
E=2768313*q0+569074*qprev
P=166884076*U0+34305871*U1
R=2768313*U0+569074*U1
ck(rem==0 and U1*q0-U0*qprev==1 and P*E-R*D==-1 and D>0 and E>0,
   'exact_original_decreasing_chart')
def x(v):
    v=Q(v)
    return (P*v+R)/(D*v+E)
Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
sc=arb(sm['original_window_coordinate'])
dis=aa(x(1)-yc)
ck(Y.rad()<1 and -1<sc+Y*dis<1 and 2/Y<arb(1)/2,'reference_in_original_window')
ck(sm['smooth_floor_places']==4037,'complete_smooth_floor')
sl=aa(Q(int(sm['smooth_floor']),10**4037))
su=aa(Q(int(sm['smooth_floor'])+1,10**4037))
green=max(arb(sm['complete_Green_error']).upper(),
          sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
tr=(abs(dis)*(arb(31)/2-abs(dis).log())).upper()
lower=sl-source_hi+(Y*dis).lower()-green-tr
upper=su-source_lo+(Y*dis).upper()+green+tr
oldlower=sl-old_source_hi+(Y*dis).lower()-green-tr
oldupper=su-old_source_lo+(Y*dis).upper()+green+tr
for v,saved in zip([oldlower,oldupper],prior['complete_parent_level_bounds'],strict=True):
    ck(abs(v-arb(saved))<arb('1e-302'),'complete_previous_physical_level_reproduced')
ck(oldlower<lower<upper<oldupper<0,'complete_physical_level_nested')
m,M=Y-1-5/Y,Y+1+5/Y
eps=arb('1e-300')
ck(arb(1)/2-m<eps.log(),'global_uniform_transport_cost')
rows=[]
for v in map(Q,['503/1000','63/125','101/200','253/500','507/1000','127/250','509/1000','51/100','17/33','18/35','19/37','20/39','21/41','22/43','23/45','24/47']):
    xv=x(v)
    d=xv-x(1)
    ck(d==(1-v)/((D*v+E)*(D+E))>0,'literal_displacement_with_full_denominators')
    da=aa(d)
    wc=sc+Y*aa(xv-yc)
    ck(0<da<arb(1)/2 and -1<wc<1,'anchor_in_original_window')
    omega=da*(arb(3)/2-da.log())
    lo=lower+m*da-omega-eps
    hi=upper+M*da+omega+eps
    # Optimistic upper certificate if ONLY the remaining native RIGHT tail
    # is resolved, keeping every other directed allowance fixed.
    stopping=hi-2*rho
    if v==Q(503,1000):ck(lo>0,'requested_positive_uniform_anchor')
    if v==Q(18,35):ck(hi<0,'requested_negative_uniform_anchor')
    arg=(1000*xv+1)/(2001*xv+2)
    ck(xv.denominator==D*v.numerator+E*v.denominator,'full_reduced_physical_denominator')
    rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),
       'fixed_native_RIGHT_remainder_only_floor':st(stopping.lower()),
       'window_coordinate':st(wc),'physical_displacement':st(da),
       'denominator_digits':[len(str(xv.denominator)),len(str(arg.denominator))],
       'uniform_positive_certified':bool(lo>0),'uniform_negative_certified':bool(hi<0)})
paths=['r744/left448.json','r744/left448.py','r742/second_right_discrete.json',
       'r696/refined_source.json','r645/refined_source.json','r519/input.json',
       'r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
out={'scope':'independent direct-four native full-K488 RIGHT2356 and complete physical consumer',
 'program_sha256':sha(Path(__file__)), 'dependency_sha256':{p:sha(ROOT/p) for p in paths},
 'K_bits':488,'new_j':2356,'prior_native_endpoint':2352,'first_strict_remaining_j':2360,
 'weight':'1/360','index_step':4,'spacing':'1/90','native_direct_terms':terms,
 'complete_finite_K_after_n4_cap':st(tail_n),'native_node':st(node,800),'T':st(T),'q':st(q),
 'strict_geometric_ratio':st(ratio),'complete_native_strict_remainder':st(rho),
 'old_complete_native_RIGHT_radius':st(oldR),
 'complete_source_bounds':[st(source_lo.lower()),st(source_hi.upper())],
 'complete_parent_level_bounds':[st(lower.lower()),st(upper.upper())],
 'complete_composite_radius_retained':st(comp),
 'LEFT448_head_retained':prior['signed_head'],
 'LEFT448_remainder_retained':prior['selected_complete_remainder'],
 'RIGHT96_head_retained':prior['RIGHT96_head_retained'],
 'RIGHT96_remainder_retained':prior['RIGHT96_remainder_retained'],
 'all_twenty_original_components':errors,'anchor_rows':rows,
 'both_actual_roots_in_same_window_required':True,'both_original_equations_required':True,
 'both_anchored_errors_retained':True,'literal_N':'ceil(1/(2Delta))',
 'retained_gap_barrier':prior['retained_gap_barrier'],
 'physical_source_realization_verified':False,'universal_prefix_validity_verified':False,
 'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,
 'verified_milestone_delta':0,'checks':dict(CK),'total_checks':sum(CK.values())}
(HERE/'native_right_review.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',out['total_checks'])
for k in ['native_node','complete_finite_K_after_n4_cap','strict_geometric_ratio','complete_native_strict_remainder','complete_parent_level_bounds']:
    print(k,out[k])
for row in rows:print(row['v'],row['uniform_right_lower'][:45],row['uniform_left_upper'][:45],row['fixed_native_RIGHT_remainder_only_floor'][:45])
print('SOURCE_SHA256',sha(Path(__file__)))
print('RESULT_SHA256',sha(HERE/'native_right_review.json'))
