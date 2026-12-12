"""Independent directed RIGHT128 and full original physical endpoint review.

All original infinite-prefix and physical-supplier hypotheses remain assumptions.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import json,sys,hashlib
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
C=Counter()
def ck(x,k):
 assert x,k
 C[k]+=1
def rd(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(v):
 v=Q(v);return arb(v.numerator)/v.denominator
def st(v,n=220):return v.str(n,more=True)
def load(name,p):
 s=spec_from_file_location(name,ROOT/p);m=module_from_spec(s);s.loader.exec_module(m);return m
def outward(v,n=700):
 for k in range(8):
  t=st(v if k==0 else v+arb(0,max(v.rad(),abs(v.mid())*arb(10)**(3-n)).upper()*2**k),n)
  if arb(t).contains(v):return t
 raise ValueError('serialization')
ctx.prec=5120
inp=rd('r519/input.json');old=rd('r750/left1088.json');right=rd('r735/signed_composite_right.json');bank=rd('r657/refined_source.json');source=rd('r696/refined_source.json')
ck(sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','original_input_identity')
ck(old['last_head_j']==-124324 and old['first_strict_remaining_j']==-124325 and old['cumulative_head_terms']==1088,'complete_LEFT1088_retained')
ck(right['last_head_j']==-120710 and right['first_strict_remaining_j']==-120709 and right['total_head_terms']==96,'actual_RIGHT96_endpoint')
indices=[row['j']for row in bank['nodes']]
for p in ['r734/signed_composite_right.json','r735/signed_composite_right.json']:
 doc=rd(p)
 for row in doc['nodes']:
  ck(row['coordinate']==str(Q(row['j'],360)) and row['weight']=='1/360','inherited_node_spacing_and_weight')
  indices.append(row['j'])
ck(indices==list(range(-123236,-120709)) and len(set(indices))==len(indices),'entire_old_right_bank_contiguous')
fresh=list(range(-120709,-120677))
ck(len(fresh)==32 and not set(indices)&set(fresh),'exact32_fresh_nodes')
A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']));aq=Q(int(inp['a_num']),int(inp['a_den']))
ck(yc%1==Q(A,S) and aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<1,'full_original_source_parameters')
K,L=2**488,2**496;n0=K+1
bd=load('right128review_discrepancy','r563/denominator_discrepancy.py').budget(Q(A,S),L)
mu=Q(1,6*S*S);Dq=bd['C2']+mu*(L-K)/2+abs(aq)*bd['C3']/(3*n0)
ck(str(Dq)==right['D'],'literal_original_prefix_right_envelope_constant')
h=w=aa(Q(1,360));D=aa(Dq);a=aa(aq)
def caps(j):
 t=aa(Q(j,360)).exp();first=t*h.exp();ratio=(3*h-n0*first*h.expm1()).exp()
 ck(n0*t>3 and 0<ratio<1,'entire_following_halfline_decreasing')
 integral=w/h*D*(-n0*t).exp()*(t*t+2*t/n0+2/arb(n0)**2)
 geometric=w*D*n0*first**3*(-n0*first).exp()/(1-ratio)
 ck(integral>0 and geometric>0,'positive_complete_caps')
 return min(integral.upper(),geometric.upper()),integral,geometric,ratio
oldradius,*_=caps(-120710)
ck(arb(right['selected_complete_remainder']).contains(oldradius) and old['RIGHT96_remainder_retained']==right['selected_complete_remainder'],'old_complete_right_radius_reproduced')
jet=load('right128review_jet','r501/flattened_laplace.py');ek,el=jet.Evaluator(K+1,A,S),jet.Evaluator(L+1,A,S)
head=arb(0);nodes=[]
for j in fresh:
 t=aa(Q(j,360)).exp()
 v=(jet.extract(el.flattened(t),a)-jet.extract(ek.flattened(t),a))*t**3/720
 ck(v.rad()<arb('1e-1100'),'directed_5120bit_sevenjet_precision')
 ck(abs(v)<w*D*n0*t**3*(-n0*t).exp(),'native_source_below_right_envelope')
 txt=outward(v)
 ck(arb(txt).contains(v),'outward_node_enclosure')
 head+=v
 nodes.append({'j':j,'coordinate':str(Q(j,360)),'weight':'1/360','value':txt})
radius,integral,geometric,ratio=caps(fresh[-1])
ck(arb(0,oldradius).contains(head+arb(0,radius)),'fresh_head_and_entire_strict_tail_inside_old_tail')
T=aa(Q(fresh[-1],360)).exp();q=h.exp();b=w*D*n0
# Verify geometric upper envelope on complete strict grid, retaining continuation.
partial=arb(0)
for k in range(1,130):
 t=T*q**k;term=b*t**3*(-n0*t).exp()
 ratio_k=(3*h-n0*t*h.expm1()).exp()
 ck(0<ratio_k and (ratio_k.overlaps(ratio) if k==1 else ratio_k<ratio),'successive_envelope_ratio_decreases')
 partial+=term
 if k in [1,2,8,32,128]:
  nxt=t*q;nextratio=(3*h-n0*nxt*h.expm1()).exp()
  geocont=b*nxt**3*(-n0*nxt).exp()/(1-nextratio)
  intcont=w/h*D*(-n0*t).exp()*(t*t+2*t/n0+2/arb(n0)**2)
  continuation=min(geocont.upper(),intcont.upper())
  ck(partial+continuation<integral and partial+continuation<geometric,'finite_partition_plus_complete_geometric_continuation')
righthead=arb(right['signed_head'])+head;headtext=outward(righthead)
ctx.prec=60000
heads=old['all_retained_centers'];radii=old['all_retained_radii']
ck(len(heads)==len(radii)==len(old['all_twenty_original_components'])==20 and old['all_twenty_original_components']==source['error_components'],'all20_original_occurrences')
ck(heads.count(old['RIGHT96_head_retained'])==radii.count(old['new_composite_radius'])==1,'replace_exactly_one_right_head_and_composite_radius')
ck(old['RIGHT96_head_retained']==right['signed_head'],'literal_RIGHT96_head_retained')
fixed_composite=[*old['retained_two_suppliers'].values(),old['serialization_surcharge_retained'],old['selected_complete_remainder']]
oldcomp=sum((arb(z).upper()for z in fixed_composite),arb(0))+oldradius
newcomp=sum((arb(z).upper()for z in fixed_composite),arb(0))+radius
ck(abs(oldcomp-arb(old['new_composite_radius']))<arb('1e-470'),'all_individual_composite_constituents_reproduced')
newheads=heads.copy();newheads.remove(old['RIGHT96_head_retained']);newheads.append(headtext)
basecaps=radii.copy();basecaps.remove(old['new_composite_radius'])
newcaps=basecaps+fixed_composite+[st(radius)]
# Direct endpoints avoid a rounded-parent ball subtraction.
sl=sum((arb(z).lower()for z in newheads),arb(0))-sum((arb(z).upper()for z in newcaps),arb(0)).upper()
su=sum((arb(z).upper()for z in newheads),arb(0))+sum((arb(z).upper()for z in newcaps),arb(0)).upper()
osl=sum((arb(z).lower()for z in heads),arb(0))-sum((arb(z).upper()for z in radii),arb(0)).upper()
osu=sum((arb(z).upper()for z in heads),arb(0))+sum((arb(z).upper()for z in radii),arb(0)).upper()
ck(osl<sl<su<osu,'whole_source_interval_nests')
sm,phy=rd('r519/smooth.json'),rd('r558/joint_supplier.json');cc=rd('r611/native_child.json')['centers'][-1]
q0,qprev=int(cc['q']),int(cc['qprev']);uu=Q(*map(int,cc['r']))*q0
ck(uu.denominator==1,'chart_integer_numerator');U0=int(uu);U1,rem=divmod(U0*qprev+1,q0)
DD,E=166884076*q0+34305871*qprev,2768313*q0+569074*qprev
P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
ck(rem==0 and U1*q0-U0*qprev==1 and P*E-R*DD==-1 and DD>0 and E>0,'literal_decreasing_chart_and_full_denominators')
def x(v):
 v=Q(v);return (P*v+R)/(DD*v+E)
d=aa(x(1)-yc);Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);sc=arb(sm['original_window_coordinate'])
ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2,'reference_same_convex_W_and_absolute_Y_precision')
ck(sm['smooth_floor_places']==4037,'entire_4037_place_smooth_floor')
scale=10**4037;slo,shi=aa(Q(int(sm['smooth_floor']),scale)),aa(Q(int(sm['smooth_floor'])+1,scale))
green=max(arb(sm['complete_Green_error']).upper(),sum((arb(z).upper()for z in sm['Green_error_components']),arb(0)).upper())
transport=(abs(d)*(arb(31)/2-abs(d).log())).upper()
lo=slo-su+(Y*d).lower()-green-transport
hi=shi-sl+(Y*d).upper()+green+transport
olo=slo-osu+(Y*d).lower()-green-transport;ohi=shi-osl+(Y*d).upper()+green+transport
ck(abs(olo-arb(old['complete_parent_level_bounds'][0]))<arb('3e-305') and abs(ohi-arb(old['complete_parent_level_bounds'][1]))<arb('3e-305'),'complete_parent_physical_endpoints_reproduced')
ck(olo<lo<hi<ohi<0,'physical_source_subtraction_direction_and_nesting')
ck(abs((hi-ohi)-(-head-oldradius+radius))<arb('3e-305'),'upper_endpoint_replacement_has_correct_subtraction_sign')
m,M,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
ck(arb(1)/2-m<eps.log(),'full_uniform_exterior_transport_cost')
rows=[]
for v in map(Q,['81/160','253/500','507/1000','1013/2000','2533/5000','1267/2500','81/158','20/39','61/119','101/197','21/41','511/1000','128/251','127/250','509/1000','51/100']):
 point=x(v);dq=point-x(1);ds=aa(dq);wc=sc+Y*aa(point-yc)
 ck(dq==(1-v)/((DD*v+E)*(DD+E))>0,'exact_full_denominator_displacement')
 ck(0<ds<arb(1)/2 and -1<wc<1,'tested_anchor_in_same_original_W')
 omega=ds*(arb(3)/2-ds.log());lower=lo+m*ds-omega-eps;upper=hi+M*ds+omega+eps
 if v==Q(81,160):ck(lower>0,'requested_uniform_positive_exterior_sign')
 if v==Q(81,158):ck(upper<0,'requested_uniform_negative_exterior_sign')
 arg=(1000*point+1)/(2001*point+2)
 ck(point.denominator==DD*v.numerator+E*v.denominator,'literal_reduced_physical_denominator')
 # A residual confined to [-r,r] can improve a fixed-complement upper bound by <=2r.
 floors={}
 for name,rad in [('RIGHT128',radius),('LEFT1088',arb(old['selected_complete_remainder']).upper())]:
  floors[name]=st((upper-2*rad).lower())
 rows.append({'v':str(v),'uniform_right_lower':st(lower.lower()),'uniform_left_upper':st(upper.upper()),'same_residual_only_best_uppers':floors,'window_coordinate':st(wc),'physical_denominator':str(point.denominator),'Hphys_denominator':str(arg.denominator)})
paths=['r519/input.json','r750/left1088.json','r735/signed_composite_right.json','r734/signed_composite_right.json','r657/refined_source.json','r696/refined_source.json','r563/denominator_discrepancy.py','r501/flattened_laplace.py','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
out={'scope':'independent conditional complete RIGHT128 with literal all20-source consumer','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p)for p in paths},'new_node_count':32,'first_head_j':fresh[0],'last_head_j':fresh[-1],'first_strict_remaining_j':fresh[-1]+1,'cumulative_head_terms':128,'spacing':'1/360','weight':'1/360','nodes':nodes,'fresh_signed_head':st(head,700),'signed_head':headtext,'complete_strict_remainder':st(radius),'complete_integral_cap':st(integral),'complete_geometric_cap':st(geometric),'complete_geometric_ratio':st(ratio),'complete_composite_radius':st(newcomp),'complete_source_bounds':[st(sl.lower()),st(su.upper())],'complete_parent_level_bounds':[st(lo.lower()),st(hi.upper())],'anchor_rows':rows,'all_twenty_original_components':old['all_twenty_original_components'],'all_retained_centers':newheads,'all_retained_radii':newcaps,'LEFT1088_remainder_retained':old['selected_complete_remainder'],'both_actual_roots_same_W_required':True,'both_original_equations_required':True,'literal_N':'ceil(1/(2Delta))','both_anchored_errors_retained':True,'gap_barrier_retained':old['gap_barrier_retained'],'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'verified_milestone_delta':0,'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'right128_review.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',out['total_checks'],'FRESH',st(head,35),'RADIUS',st(radius,35))
print('PHYSICAL',*[arb(z).str(30)for z in out['complete_parent_level_bounds']])
for row in rows:print(row['v'],arb(row['uniform_right_lower']).str(25),arb(row['uniform_left_upper']).str(25),'FLOOR_RIGHT',arb(row['same_residual_only_best_uppers']['RIGHT128']).str(25))
print('SOURCE_SHA256',sha(Path(__file__)));print('RESULT_SHA256',sha(HERE/'right128_review.json'))
