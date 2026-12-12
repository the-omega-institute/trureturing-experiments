"""Independent extra anchors and prospective RIGHT32 cap; no new nodes acquired."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from importlib.util import module_from_spec,spec_from_file_location
import sys,json,hashlib
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
C=Counter()
def ck(p,k):
 assert p,k
 C[k]+=1
def rd(p):return json.loads((ROOT/p).read_text())
def aa(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def st(x,n=220):return x.str(n,more=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
ctx.prec=60000
own=json.loads((HERE/'left1088_review.json').read_text());old=rd('r749/left512.json');right=rd('r735/signed_composite_right.json')
ck(own['new_node_count']==576 and own['last_head_j']==-124324 and own['first_strict_remaining_j']==-124325,'independent_LEFT1088_terminal_input')
ck(right['last_head_j']==-120710 and right['first_strict_remaining_j']==-120709 and right['total_head_terms']==96,'literal_RIGHT96_endpoint')
R=arb(old['RIGHT96_remainder_retained']).upper()
ck(R.overlaps(arb(right['selected_complete_remainder'])),'same_retained_RIGHT96_radius')
heads=old['all_retained_centers'].copy();heads.remove(old['signed_head']);heads.append(own['signed_head'])
caps=old['all_retained_radii'].copy();caps.remove(old['new_composite_radius'])
caps += [*old['retained_two_suppliers'].values(),old['serialization_surcharge_retained'],own['complete_strict_remainder']]
ck(len(old['all_twenty_original_components'])==20,'all20_original_occurrences')
ck(old['RIGHT96_head_retained'] in heads,'RIGHT96_signed_head_retained_without_reacquisition')
fixedrad=sum((arb(v).upper() for v in caps),arb(0)).upper()
sm,phy,inp=rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r519/input.json')
cc=rd('r611/native_child.json')['centers'][-1]
q,q0=int(cc['q']),int(cc['qprev']);u=Q(*map(int,cc['r']))*q
ck(u.denominator==1,'integer_chart');U0=int(u);U1,r=divmod(U0*q0+1,q)
D,E=166884076*q+34305871*q0,2768313*q+569074*q0
P,R0=166884076*U0+34305871*U1,2768313*U0+569074*U1
ck(r==0 and U1*q-U0*q0==1 and P*E-R0*D==-1 and D>0 and E>0,'literal_original_chart')
def x(v):
 v=Q(v);return (P*v+R0)/(D*v+E)
yc=Q(int(inp['y_num']),int(inp['y_den']));delta=aa(x(1)-yc)
Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);sc=arb(sm['original_window_coordinate'])
ck(Y.rad()<1 and -1<sc+Y*delta<1 and 2/Y<arb(1)/2,'same_original_reference_window')
scale=10**4037;shi=aa(Q(int(sm['smooth_floor'])+1,scale))
green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper()for v in sm['Green_error_components']),arb(0)).upper())
transport=(abs(delta)*(arb(31)/2-abs(delta).log())).upper()
B=shi-sum((arb(v).lower()for v in heads),arb(0))+(Y*delta).upper()+green+transport+fixedrad
lo,hi=map(arb,own['complete_parent_level_bounds'])
ck(abs(B+R-hi)<arb('1e-470'),'independent_full_current_endpoint_reproduced')
m,M,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
ck(arb(1)/2-m<eps.log(),'complete_uniform_exterior_cost')
rows=[]
for v in map(Q,['253/500','1013/2000','2531/5000','81/160','20/39','101/197','81/158','61/119','21/41']):
 point=x(v);dq=point-x(1);ds=aa(dq);wc=sc+Y*aa(point-yc)
 ck(dq==(1-v)/((D*v+E)*(D+E))>0,'exact_full_denominator_displacement')
 ck(0<ds<arb(1)/2 and -1<wc<1,'additional_anchor_same_W')
 omega=ds*(arb(3)/2-ds.log())
 lower=lo+m*ds-omega-eps;upper=hi+M*ds+omega+eps
 anchor=(M*ds).upper()+omega.upper()+eps
 current=B+R+anchor;best=B-R+anchor
 ck(abs(current-upper)<arb('1e-470'),'current_complete_upper_endpoint')
 pointden=point.denominator;arg=(1000*point+1)/(2001*point+2)
 ck(pointden==D*v.numerator+E*v.denominator,'literal_full_physical_denominator')
 rows.append({'v':str(v),'uniform_right_lower':st(lower.lower()),'uniform_left_upper':st(upper.upper()),'RIGHT96_only_current_upper':st(current.upper()),'RIGHT96_only_best_upper':st(best.lower()),'window_coordinate':st(wc),'physical_denominator':str(pointden),'Hphys_denominator':str(arg.denominator)})
# Only evaluate the complete radius after32 prospective nodes, never their source values.
ctx.prec=5120
A,S=int(inp['A']),int(inp['S']);K,L=2**488,2**496;n0=K+1
spec=spec_from_file_location('right32_disc750',ROOT/'r563/denominator_discrepancy.py');disc=module_from_spec(spec);spec.loader.exec_module(disc)
budget=disc.budget(Q(A,S),L);a=Q(int(inp['a_num']),int(inp['a_den']));mu=Q(1,6*S*S)
Dq=budget['C2']+mu*(L-K)/2+abs(a)*budget['C3']/(3*n0);DD=aa(Dq);h=w=aa(Q(1,360))
def cap(j):
 t=aa(Q(j,360)).exp();first=t*h.exp();ratio=(3*h-n0*first*h.expm1()).exp()
 ck(n0*t>3 and 0<ratio<1,'prospective_complete_halfline_ratio_domain')
 integral=w/h*DD*(-n0*t).exp()*(t*t+2*t/n0+2/arb(n0)**2)
 geometric=w*DD*n0*first**3*(-n0*first).exp()/(1-ratio)
 ck(integral>0 and geometric>0,'positive_entire_strict_caps')
 return min(integral.upper(),geometric.upper()),integral,geometric,ratio
oldr,*_=cap(-120710)
ck(arb(right['selected_complete_remainder']).contains(oldr),'original_RIGHT96_complete_radius_recomputed')
pros,integral,geometric,ratio=cap(-120678)
ck(0<pros<oldr,'prospective_RIGHT32_contraction')
# Refute the uncentered-M0 claim that its mean term disappears from R4.
countervalue=arb(-2).exp()/6;countermain=arb(1)/6;countererror=countermain-countervalue
ck(0<countervalue<countermain and countererror>0,'uncentered_M0_nonzero_mean_counterexample')
ck(countererror<arb(1)/3,'corrected_mean_D4_counterexample_enclosure')
paths=['r749/left512.json','r735/signed_composite_right.json','r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r563/denominator_discrepancy.py']
out={'scope':'independent extra anchors and prospective complete RIGHT32 remainder','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p)for p in paths},'independent_LEFT1088_result_sha256':sha(HERE/'left1088_review.json'),'anchor_rows':rows,'RIGHT96_radius':st(oldr),'prospective_last_j':-120678,'prospective_first_strict_remaining_j':-120677,'prospective_fresh_j':[-120709,-120678],'prospective_fresh_count':32,'spacing':'1/360','weight':'1/360','prospective_complete_radius':st(pros),'prospective_integral_cap':st(integral),'prospective_geometric_cap':st(geometric),'prospective_ratio':st(ratio),'prospective_contraction':st(pros/oldr),'prospective_node_values_acquired':False,'future_sign_certified':False,'uncentered_mean_counterexample':{'alpha':'0','mu':'1/6','a':'0','K':1,'L':2,'t':1,'X_prefixes':'0','Z_prefixes':'0','claimed_D4':0,'f_at_t1':st(countervalue),'t3_M0_over2_at_t1':'1/6','nonzero_error_at_t1':st(countererror),'corrected_mean_D4':'1/3'},'Lean_acceptance_claimed':False,'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'anchor_right32.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',out['total_checks'])
for row in rows:print(row['v'],arb(row['uniform_right_lower']).str(24),arb(row['uniform_left_upper']).str(24),'RIGHT_BEST',arb(row['RIGHT96_only_best_upper']).str(24))
print('PROSPECTIVE_RADIUS',st(pros,32),'CONTRACTION',st(pros/oldr,32))
print('SOURCE_SHA256',sha(Path(__file__)));print('RESULT_SHA256',sha(HERE/'anchor_right32.json'))
