"""Independent direct-coefficient node2357 and complete conditional physical consumer."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
C=Counter()
def ck(p,k):
 assert p,k
 C[k]+=1
def rd(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=220):return v.str(n,more=True)
ctx.prec=5120
old=rd('r747/signed_odd_tail.json');prev=rd('r746/signed_left.json');baseline=rd('r742/second_right_discrete.json');bank=rd('r665/acquired_node.json');inp=rd('r519/input.json');src=rd('r696/refined_source.json')
ck(sha(ROOT/'r747/signed_odd_tail.py')==old['program_sha256'],'r747_program_identity')
for p,h in old['dependency_sha256'].items():ck(sha(ROOT/p)==h,'direct_prior_input_identity')
ck(baseline['last_acquired_j']==2355 and baseline['first_strict_omitted_j']==2357 and baseline['index_step']==2,'strict_coset_endpoint')
ck(bank['j']==2355 and bank['remaining_indices']=='2357,2359,...' and bank['K_bits']==488 and bank['coordinate']=='2355/360' and bank['weight']=='1/360','actual_acquired_bank')
ck(old['retained_two_other_coset_remainders']['selected_complete_discrete_remainder']==baseline['selected_complete_discrete_remainder'],'old_complete_cap_identity')
ck(2357%2==2355%2 and 2357!=2356 and 2357>2355,'new_node_not_other_coset')
yc=Q(int(inp['y_num']),int(inp['y_den']));a=Q(int(inp['a_num']),int(inp['a_den']));A,S=int(inp['A']),int(inp['S'])
ck(yc%1==Q(A,S) and a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(a)<1,'literal_phase_and_a')
t=aa(Q(2357,360)).exp();r=(-t).exp();terms=[];head=arb(0)
for n in range(1,5):
 u=Q(n*A%S,S);b2=u*u-u+Q(1,6);b3=u*(u-Q(1,2))*(u-1);b=n*b2-a*b3/3
 ck(abs(b)<=Q(5*n,24),'exact_coefficient_bound')
 term=aa(b)*(-n*t).exp()*t**3/720;head+=term
 terms.append({'n':n,'B2':str(b2),'B3':str(b3),'weighted_term':st(term,850)})
# Complete omitted finite K carrier is dominated by sum_{n=5}^infty n*r^n.
err=5*t**3*r**5*(5-4*r)/(17280*(1-r)**2)
node=head+arb(0,err.upper())
ck(err>0 and err<arb('1e-1490') and node<0,'signed_direct_node_and_full_K_error')
def W(j):
 T=aa(Q(j,360)).exp()
 return 5*T**3*(-T).exp()/(17280*(-(-T).expm1())**2)
h=aa(Q(1,180));T=aa(Q(2359,360)).exp();ratio=(3*h-T*h.expm1()).exp()
ck(T>3 and 0<ratio<1,'complete_geometric_domain')
rho=(W(2359)/(1-ratio)).upper();oldR=arb(baseline['selected_complete_discrete_remainder']).upper()
ck(arb(0,oldR).contains(node+arb(0,rho)),'new_complete_tail_nested_in_old_supplier')
for k in [0,1,2,3,7,31,63]:
 ck(W(2359+2*(k+1))<ratio*W(2359+2*k),'finite_geometric_ratio_controls')
 ck(W(2359+2*k)<=W(2359)*ratio**k if k else W(2359).overlaps(W(2359)),'point_majorant_controls')
 partial=W(2359)*(1-ratio**(k+1))/(1-ratio)
 rest=W(2359)*ratio**(k+1)/(1-ratio)
 ck((partial+rest).overlaps(rho),'whole_geometric_partition')
ctx.prec=60000
signed=old['retained_twelve_signed_occurrences'];whole=old['retained_two_whole_components'];coset=old['retained_two_other_coset_remainders'];errors=old['all_twenty_original_components']
ck(len(signed)==12 and len(whole)==2 and len(coset)==2 and len(errors)==20,'complete_twenty_count')
ck(set(signed)|set(whole)|{'right','source','odd_left','second_odd_left','odd_right','second_odd_right'}==set(errors),'complete_twenty_partition')
heads=[src['finite_grid']]+[v[0] for v in signed.values()]+[old[k] for k in ['RIGHT96_head_retained','LEFT448_head_retained','native_RIGHT2356_head_retained','second_left_center_retained','signed_complete_tail_center']]+[baseline['signed32_head_retained']]
# All remaining positive radii are kept individually. Only old second-right cap is removed.
caps=[v[1] for v in signed.values()]+list(whole.values())+[coset['odd_right_discrete_remainder_retained']]+[prev[k] for k in ['complete_composite_radius_retained','native_RIGHT_remainder_retained']]+[old[k] for k in ['second_left_radius_retained','complete_fourth_order_error']]
ck(len(heads)==19 and len(caps)==19,'nineteen_centers_and_complementary_radii')
comp=sum((arb(v).upper() for v in caps),arb(0)).upper();cl=sum((arb(v).lower() for v in heads),arb(0));cu=sum((arb(v).upper() for v in heads),arb(0))
oldsl,oldsu=cl-comp-oldR,cu+comp+oldR
sl,su=cl+node.lower()-comp-rho,cu+node.upper()+comp+rho
ck(oldsl<sl<su<oldsu,'whole_source_nests')
ck(src['serialized_finite_radius']==old['finite_serialization_retained'] and src['reverse_conversion_explicit_radius']==old['reverse_conversion_retained'],'finite_and_reverse_allowances')
sm=rd('r519/smooth.json');phy=rd('r558/joint_supplier.json');chart=rd('r611/native_child.json')['centers'][-1]
q,q0=int(chart['q']),int(chart['qprev']);U0=Q(*map(int,chart['r']))*q
ck(U0.denominator==1,'chart_integer_numerator');U0=int(U0);U1,rem=divmod(U0*q0+1,q)
D,E=166884076*q+34305871*q0,2768313*q+569074*q0;P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D==-1 and D>0 and E>0,'decreasing_exact_chart')
def x(v):
 v=Q(v);return (P*v+R)/(D*v+E)
Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);sc=arb(sm['original_window_coordinate']);d=aa(x(1)-yc)
ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2,'reference_in_original_W')
ck(sm['smooth_floor_places']==4037,'full_smooth_floor')
lo_smooth=aa(Q(int(sm['smooth_floor']),10**4037));hi_smooth=aa(Q(int(sm['smooth_floor'])+1,10**4037))
green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper());transport=(abs(d)*(arb(31)/2-abs(d).log())).upper()
lo=lo_smooth-su+(Y*d).lower()-green-transport;hi=hi_smooth-sl+(Y*d).upper()+green+transport
oldlo=lo_smooth-oldsu+(Y*d).lower()-green-transport;oldhi=hi_smooth-oldsl+(Y*d).upper()+green+transport
for got,stored in zip([oldlo,oldhi],old['complete_parent_level_bounds'],strict=True):ck(abs(got-arb(stored))<arb('3e-305'),'r747_parent_endpoint_reproduced')
ck(oldlo<lo<hi<oldhi<0,'physical_source_subtraction_nesting')
m,M=Y-1-5/Y,Y+1+5/Y;eps=arb('1e-300')
ck(arb(1)/2-m<eps.log(),'full_uniform_propagation_cost')
# Direct upper base from individual lower centers and upper radii, no rounded-ball subtraction.
B=hi_smooth-cl+(Y*d).upper()+green+transport+comp
rows=[]
for v in map(Q,['101/200','253/500','507/1000','19/37','58/113','20/39','21/41','22/43','23/45','24/47','25/49']):
 xv=x(v);dq=xv-x(1);ds=aa(dq);wc=sc+Y*aa(xv-yc)
 ck(dq==(1-v)/((D*v+E)*(D+E))>0,'full_denominator_displacement')
 ck(0<ds<arb(1)/2 and -1<wc<1,'anchor_in_original_W')
 omega=ds*(arb(3)/2-ds.log());lower=lo+m*ds-omega-eps;upper=hi+M*ds+omega+eps
 best=B-node.upper()-rho+(M*ds).upper()+omega.upper()+eps
 current=B-node.lower()+rho+(M*ds).upper()+omega.upper()+eps
 ck(abs(current-upper)<arb('1e-470'),'direct_current_upper_matches_endpoint')
 if v==Q(101,200):ck(lower>0,'requested_positive')
 if v==Q(58,113):ck(upper<0,'requested_negative')
 Harg=(1000*xv+1)/(2001*xv+2)
 ck(xv.denominator==D*v.numerator+E*v.denominator,'full_reduced_physical_denominator')
 rows.append({'v':str(v),'uniform_right_lower':st(lower.lower()),'uniform_left_upper':st(upper.upper()),'second_right_only_best_upper':st(best.lower()),'window_coordinate':st(wc),'physical_displacement':st(ds),'physical_denominator':str(xv.denominator),'Hphys_denominator':str(Harg.denominator)})
paths=['r747/signed_odd_tail.json','r747/signed_odd_tail.py','r746/signed_left.json','r742/second_right_discrete.json','r665/acquired_node.json','r519/input.json','r696/refined_source.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
out={'scope':'independent direct-four node2357 and complete conditional physical consumer','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in paths},'new_j':2357,'prior_endpoint':2355,'first_strict_remaining_j':2359,'K_bits':488,'weight':'1/360','spacing':'1/180','index_step':2,'native_node':st(node,850),'direct_four_terms':terms,'complete_finite_K_after_n4_cap':st(err),'strict_geometric_ratio':st(ratio),'complete_strict_remainder':st(rho),'old_complete_cap':st(oldR),'complete_parent_level_bounds':[st(lo.lower()),st(hi.upper())],'complete_source_bounds':[st(sl.lower()),st(su.upper())],'anchor_rows':rows,'all_twenty_original_components':errors,'both_actual_roots_in_same_W_required':True,'both_original_equations_required':True,'literal_N':'ceil(1/(2Delta))','anchored_errors_retained':True,'gap_barrier_retained':old['gap_barrier_retained'],'physical_source_realization_verified':False,'universal_prefix_validity_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'second_right2357_review.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',out['total_checks'])
for k in ['native_node','complete_finite_K_after_n4_cap','complete_strict_remainder','strict_geometric_ratio','complete_parent_level_bounds']:print(k,out[k])
for row in rows:print(row['v'],row['uniform_right_lower'][:50],row['uniform_left_upper'][:50],row['second_right_only_best_upper'][:50])
print('CODE_SHA256',sha(Path(__file__)));print('RESULT_SHA256',sha(HERE/'second_right2357_review.json'))
