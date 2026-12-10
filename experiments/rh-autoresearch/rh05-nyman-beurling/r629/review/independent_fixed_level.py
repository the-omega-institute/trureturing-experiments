"""Independent direct-row acquisition and same-fixed-T0 cusp-level enclosure.

Infinite reconstruction and smooth/transport suppliers remain conditional.
The independent first stage consumes no producer evaluator, owner result, or
oracle output. The final cross-review explicitly reads owner result files.
"""
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import sys,json,hashlib
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNT=Counter()
def ck(p,k):
 assert p,k
 COUNT[k]+=1
def read(p): return json.loads((ROOT/p).read_text())
def ab(q):
 q=Q(q)
 return arb(q.numerator)/q.denominator
def st(x,d=160): return x.str(d,more=True)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
ctx.prec=16384
inp=read('r519/input.json');old=read('r626/refined_source.json')
ck(sha(ROOT/'r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','same_original_input')
ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(472,488,29354,584,'1/90'),'original_grid')
A,S=int(inp['A']),int(inp['S']); a=Q(int(inp['a_num']),int(inp['a_den']))
yc=Q(int(inp['y_num']),int(inp['y_den']))
ck(yc%1==Q(A,S),'actual_rational_phase')
ck(a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'same_moving_coefficient')
ck(abs(ab(a))<1,'moving_coefficient_domain')
h=arb(1)/90
rows=[]; correction=arb(0)
for j in range(585,589):
 t=(j*h).exp(); z=(-t).exp()
 ck(t>650,'right_monotone_region')
 partial=arb(0)
 for n in range(1,5):
  u=Q((n*A)%S,S)
  b2=u*u-u+Q(1,6);b3=u*u*u-Q(3,2)*u*u+u/2
  ck(abs(b2)<=Q(1,6) and abs(b3)<=Q(1,12),'Bernoulli_uniform_coefficients')
  coeff=n*b2-a*b3/3
  partial+=ab(coeff)*z**n
 # Every remaining finite row is covered by the complete infinite n>=5 tail.
 tail=(arb(1)/6+abs(ab(a))/36)*z**5*(5-4*z)/(1-z)**2*t**3/2
 value=partial*t**3/2+arb(0,tail.upper())
 ck(tail<arb('1e-1400'),'entire_omitted_frequency_tail')
 ck(value.rad()<arb('1e-1400'),'new_node_direct_arithmetic_radius')
 rows.append({'j':j,'value':st(value,650),'frequency_tail':st(tail)})
 correction+=h*value
# The four added nodes are literal original grid nodes, not an integral proxy.
errors=dict(old['error_components'])
T=(588*h).exp()
newright=(arb(1)/12+abs(ab(a))/72)*(-T).exp()*(T*T+2*T+2)/(1-(-T).exp())**2
errors['right']=st(newright)
for k,v in old['error_components'].items():
 if k!='right': ck(errors[k]==v,'all_other_debits_preserved_verbatim')
ck(len(errors)==14 and all(arb(x)>0 for x in errors.values()),'all_fourteen_nonzero_debits')
finite=arb(old['finite_grid'])+correction
ck(finite.rad()>=arb(old['finite_grid']).rad(),'raw_rounding_radius_not_deleted')
analytic=sum((arb(x).upper() for x in errors.values()),arb(0))
complete=finite+arb(0,analytic.upper())
ck(arb(old['complete_source']).contains(complete),'new_source_nested_in_old')
ck(newright<arb('2e-294'),'new_complete_right_tail')
ctx.prec=60000
sm=read('r519/smooth.json');native=read('r611/native_child.json');phy=read('r558/joint_supplier.json')
c=native['centers'][-1]
q,q0=int(c['q']),int(c['qprev']);u0=int(Q(*map(int,c['r']))*q);u1=(u0*q0+1)//q
ck(u1*q-u0*q0==1,'unimodular_source_chart')
B,P=5*q+q0,5*u0+u1;D=5*B-q;hp=(P*q-1)//B
x5=Q(5*P-hp,D);w=Q(5,24)
ck(x5==Q(u0+u1*w,q+q0*w),'actual_integer_five_parent')
ck(x5.denominator==D and x5-Q(P,B)==Q(1,1)*Q(B,D)/(B*B),'original_parent_coordinate')
original=(1000*x5+1)/(2001*x5+2)
ck(len(str(D))==1457 and len(str(original.denominator))==4092,'full_physical_denominators')
Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
scale=arb(10)**sm['smooth_floor_places']
ck(sm['smooth_floor_places']==4037,'full_smooth_floor_precision')
smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
green=max(arb(sm['complete_Green_error']).upper(),sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
# Rebuild instead of trusting rounded aggregate; union retains old serialization.
full=(arb(st(finite,650))+arb(0,analytic.upper())).union(arb(st(complete,650)))
displacement=ab(x5-yc);d=abs(displacement);transport=d*(arb(31)/2-d.log())
level=smooth-full+arb(0,green)+Y*displacement+arb(0,transport.upper())
coord=arb(sm['original_window_coordinate'])+Y*displacement
ck(-1<coord<1,'actual_parent_in_original_smooth_window')
ck(level>0,'actual_same_fixed_T0_level_positive')
ck(level>arb('5e-282') and level<arb('3e-281'),'outward_simple_level_bounds')
t5=ab(Q(B,D));lam0=B*(Y-2-arb(B).log())
logwindow=(lam0-2)/t5+3*arb(B).log()-3*t5.log()
ck(logwindow>arb('8.56626934605039e4087'),'original_straddle_window_comparison')
result={'scope':'independent finite direct-frequency audit; inherited infinite suppliers conditional','program_sha256':sha(Path(__file__)),'supplier_sha256':{n:sha(ROOT/n) for n in ['r519/input.json','r519/smooth.json','r626/refined_source.json','r558/joint_supplier.json','r611/native_child.json']},'right_nodes':rows,'correction':st(correction),'new_right_tail':st(newright),'raw_finite_radius':st(finite.rad()),'analytic_radius':st(analytic),'complete_source_radius':st(complete.rad()),'x5_level':st(level),'x5_level_bounds':[st(level.lower()),st(level.upper())],'transport_error':st(transport),'green_error':st(green),'straddle_necessary_negative_level_log_bound':st(logwindow),'all_fourteen_debits_retained':True,'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],'strict_straddle_at_five_conditionally_excluded':True,'endpoint_at_five_conditionally_excluded':True,'same_cell_and_other_parents_unresolved':True,'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
(HERE/'independent_fixed_level.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:result[k] for k in ['correction','new_right_tail','raw_finite_radius','complete_source_radius','x5_level_bounds','total_assertions']},indent=2))

# Cross-review consumes owner data only after the independent result was delivered.
owner=read('r629/refined_source.json');olevel=read('r629/fixed_integer_level.json')
ck(owner['program_sha256']==sha(ROOT/'r629/fixed_integer_level.py'),'owner_producer_binding')
ck(owner['old_source_sha256']==sha(ROOT/'r626/refined_source.json'),'owner_same_source_binding')
ck(olevel['source_sha256']==sha(ROOT/'r629/refined_source.json'),'owner_level_source_binding')
ck([r['j'] for r in owner['selected_nodes']]==[585,586,587,588],'four_new_rows_once')
for rr,oo in zip(rows,owner['selected_nodes']):
 ck(arb(rr['value']).overlaps(arb(oo['value'])),'independent_direct_row_matches_owner_flattened_row')
 ck(abs(arb(rr['value'])-arb(oo['value']))<arb('1e-900'),'row_agreement_with_two_distinct_evaluators')
ck(arb(owner['correction']).overlaps(correction),'owner_correction_matches_direct_sum')
for k,v in old['error_components'].items():
 if k!='right': ck(owner['error_components'][k]==v,'owner_mixed_right_and_other_debits_verbatim')
ck(owner['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius'],'owner_reverse_conversion_radius_retained')
ck(arb(owner['raw_finite_radius'])>=arb(old['raw_finite_radius']),'owner_raw_carrier_radius_retained')
owner_right=arb(owner['error_components']['right'])
ck(owner_right>newright and owner_right<arb('2e-294'),'owner_right_bound_conservative_against_independent_bound')
# Owner 5/48 coefficient is safe whenever |a|<=1; independent coefficient
# 1/12+|a|/72 is smaller and includes the same moving coefficient.
ck(Q(5,48)>=Q(1,12)+abs(a)/72,'owner_right_majorant_includes_moving_coefficient')
owner_total=sum((arb(v).upper() for v in owner['error_components'].values()),arb(0))
ck(arb(owner['analytic_radius']).overlaps(owner_total),'owner_total_includes_every_debit')
ck(abs(arb(owner['finite_grid']).mid()-arb(old['finite_grid']).mid()-correction.mid())<arb('1e-600'),'owner_finite_midpoint_is_actual_signed_correction')
# Reconstruct the complete native-root affine envelope from the same source.
full_owner=(arb(owner['finite_grid'])+arb(0,owner_total.upper())).union(arb(owner['complete_source']))
alpha=Q(P,B);da=ab(alpha-yc);ta=abs(da)*(arb(31)/2-abs(da).log())
fa=smooth-full_owner+arb(0,green)+Y*da+arb(0,ta.upper())
Qparent=4*q+q0
E2=2*(2+arb(Qparent).log()+5/Y)/arb(Qparent)**2+8/arb(Qparent)**3+2/arb(Qparent)**4
ck(arb(olevel['same_alpha_level']).contains(fa),'owner_alpha_same_full_source_level')
ck(level.lower()>2*E2,'positive_integer_level_dominates_complete_native_error')
tlo=(-fa.upper()-2*E2)*arb(B)**2/Y
thi=(-fa.lower()+2*E2)*arb(B)**2/Y
inverse=lambda t:(arb(B)+q*t)/(5*arb(B)-q0*t)
ck(tlo>0 and thi<ab(Q(B,D)),'all_native_roots_left_of_integer_five')
ck(5*arb(B)-q0*thi>0,'inverse_chart_positive_denominator')
for u in [Q(1,10),Q(1,7),Q(1,5)]:
 ww=Q(B+q*u,5*B-q0*u)
 tt=Q(B)*(5*ww-1)/(q+q0*ww)
 ck(tt==u,'exact_inverse_normalized_chart')
ck(arb(olevel['native_w_strip'][0]).overlaps(inverse(tlo).lower()) and arb(olevel['native_w_strip'][1]).overlaps(inverse(thi).upper()),'owner_w_strip_reconstructed')
bl=ab(Q(q,B))+1/thi;bh=ab(Q(q,B))+1/tlo
ck(bl>5 and bh<9,'only_integer_parents_six_seven_eight_remain')
ck(arb(olevel['reciprocal_beta_strip'][0]).overlaps(bl.lower()) and arb(olevel['reciprocal_beta_strip'][1]).overlaps(bh.upper()),'owner_beta_strip_reconstructed')
# All inherited two-equation/N-tail statements keep the physical cutoff.
for n in range(2,52):
 dd=Q(1,n*n*n+1);NN=(dd.denominator+2*dd.numerator-1)//(2*dd.numerator)
 ck(Q(1,2)<=NN*dd<1,'literal_original_physical_cutoff')
 for aa,bb in [(Q(1,10),Q(1,8)),(Q(1,9),Q(1,5))]:
  tau=Q(B*B)*dd/(aa*bb)
  ck(Q(1,4*NN)/tau==aa*bb/(4*B*B*NN*dd),'same_original_N_complete_two_endpoint_tail')
result.update({'cross_review_owner_program_sha256':sha(ROOT/'r629/fixed_integer_level.py'),'owner_right_tail':st(owner_right),'native_w_strip':[st(inverse(tlo).lower()),st(inverse(thi).upper())],'reciprocal_beta_strip':[st(bl.lower()),st(bh.upper())],'excluded_integer_parents':[5,9,10,11],'remaining_integer_parents':[6,7,8],'remaining_open_integer_cells':[5,6,7,8],'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())})
(HERE/'independent_fixed_level.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'cross_review_total_assertions':result['total_assertions'],'remaining_integer_parents':result['remaining_integer_parents'],'owner_right_tail':result['owner_right_tail']},indent=2))
