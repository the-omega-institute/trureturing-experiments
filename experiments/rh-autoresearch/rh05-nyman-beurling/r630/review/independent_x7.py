"""Independent carrier obstruction and same-fixed-T0 x7 level reconstruction.

No new source acquisition or infinite realization is asserted. All old analytic
allowances and the actual serialized carrier uncertainty remain present.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
 assert v,k
 COUNT[k]+=1
def rd(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256((ROOT/p).read_bytes()).hexdigest()
def ab(q):
 q=Q(q)
 return arb(q.numerator)/q.denominator
def st(v,n=120):return v.str(n,more=True)
ctx.prec=60000
inp=rd('r519/input.json');sm=rd('r519/smooth.json');native=rd('r611/native_child.json')
phy=rd('r558/joint_supplier.json');old=rd('r629/refined_source.json')
ck(sha('r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','same_actual_input')
ck(old['program_sha256']==sha('r629/fixed_integer_level.py'),'previous_source_binding')
ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(472,488,29354,588,'1/90'),'same_original_mixed_grid')
center=native['centers'][-1]
q,q0=int(center['q']),int(center['qprev']);u0=int(Q(*map(int,center['r']))*q);u1=(u0*q0+1)//q
ck(u1*q-u0*q0==1,'original_unimodular_chart')
B,P=5*q+q0,5*u0+u1;D=7*B-q;p=34*u0+7*u1
x7=Q(p,D);alpha=Q(P,B);t7=Q(B,D);theta=Q(q,B)
ck(D==34*q+7*q0 and x7==alpha+t7/(B*B),'same_physical_x7')
ck(theta+1/t7==7,'actual_integer_parent_seven')
ck(x7.denominator==D and len(str(D))==1457,'physical_denominator_retained')
original=(1000*x7+1)/(2001*x7+2)
ck(len(str(original.denominator))==4092,'full_original_H_denominator')
yc=Q(int(inp['y_num']),int(inp['y_den']));Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
ck(sm['smooth_floor_places']==4037,'complete_smooth_floor')
scale=arb(10)**4037;smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
finite=arb(old['finite_grid']);errs={k:arb(v) for k,v in old['error_components'].items()}
ck(len(errs)==14 and all(v>0 for v in errs.values()),'fourteen_nonzero_analytic_debits')
analytic=sum((v.upper() for v in errs.values()),arb(0));full=(finite+arb(0,analytic.upper())).union(arb(old['complete_source']))
d=ab(x7-yc);transport=abs(d)*(arb(31)/2-abs(d).log())
ck(-1<arb(sm['original_window_coordinate'])+Y*d<1,'same_physical_window')
level=smooth-full+Y*d+arb(0,(green+transport).upper())
ck(level.contains(0),'old_complete_x7_sign_unresolved')
# Even recovering every remaining analytic allowance cannot repair this carrier.
carrier_only=smooth-finite+Y*d+arb(0,(green+transport).upper())
ck(carrier_only.contains(0),'carrier_alone_prevents_x7_sign')
ref=rd('r519/review/source704.json');rr=rd('r586/precise_grid.json');comp=rd('r606/refined_source.json')['retained_component_radii']
ck(ref['input_sha256']==sha('r519/review/input.json'),'original_independent_source_binding')
refinp=rd('r519/review/input.json')
for k in ('A','S','a_num','a_den','y_num','y_den','s_num','s_den','b','d','sigma'):
 ck(inp[k]==refinp[k],'same_math_input_in_retained_reference')
raw=arb(ref['arithmetic_radius']);serialized=arb(ref['finite_approx'])
ck((ref['p'],ref['bits'],ref['h'],ref['left'],ref['right'],ref['nodes'])==(704,2048,'1/90',22804,562,23367),'same_base_grid')
ck(serialized.rad()>arb('4.9e-282') and raw<arb('3e-503'),'metadata_cannot_restore_lost_center')
ck(arb(rr['retained_finite']).contains(serialized),'r586_retains_reference_ball')
ck(arb(comp['K368_reference'])>arb('4.9e-282'),'dominant_r606_reference_radius')
for k,v in comp.items():
 if k!='K368_reference': ck(arb(v)<arb('6e-291'),'other_r606_components_subordinate')
# A fresh directed base-grid interval Bnew may replace Bold ONLY after the
# explicit same-grid identity is checked; the rest of the finite sum stays.
lam0=B*(Y-2-arb(B).log());window=(lam0-2)/ab(t7)+3*arb(B).log()-3*ab(t7).log()
ck(window>arb('1e4088'),'same_level_exponential_straddle_requirement')
result={'scope':'independent old-carrier obstruction; no fresh source value acquired','program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'supplier_sha256':{p:sha(p) for p in ['r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r629/refined_source.json','r519/review/source704.json','r586/precise_grid.json','r606/refined_source.json']},'x7_level_bounds':[st(level.lower()),st(level.upper())],'x7_midpoint':st(level.mid()),'carrier_only_bounds':[st(carrier_only.lower()),st(carrier_only.upper())],'serialized_base_radius':st(serialized.rad()),'raw_metadata_radius':st(raw),'current_finite_radius':st(finite.rad()),'analytic_radius':st(analytic),'all_fourteen_debits':old['error_components'],'unchanged_straddle_log_requirement_lower':st(window.lower()),'physical_denominator_digits':len(str(D)),'original_H_denominator_digits':len(str(original.denominator)),'x7_sign_separated':False,'x6_x8_and_same_cell_cases_unresolved':True,'literal_N_changed':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
(HERE/'independent_x7.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:result[k] for k in ['x7_level_bounds','carrier_only_bounds','serialized_base_radius','raw_metadata_radius','total_assertions']},indent=2))
