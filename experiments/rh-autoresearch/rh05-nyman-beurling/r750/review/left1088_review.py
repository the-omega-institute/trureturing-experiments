"""Independent LEFT1088 acquisition and literal conditional physical endpoints.

Universal-prefix and physical suppliers are assumptions, not certified here.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
C=Counter()
def ck(v,k):
 assert v,k
 C[k]+=1
def rd(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=220):return v.str(n,more=True)
def load(name,p):
 s=spec_from_file_location(name,ROOT/p);m=module_from_spec(s);s.loader.exec_module(m);return m
ctx.prec=5120
old=rd('r749/left512.json');left=old;second=rd('r748/second_right2357.json');inp=rd('r519/input.json');src=rd('r696/refined_source.json')
for p,res in [('r749/left512.py',old)]:
 ck(sha(ROOT/p)==res['program_sha256'],'inherited_program_identity')
 for q,h in res['dependency_sha256'].items():ck(sha(ROOT/q)==h,'inherited_direct_dependency_identity')
indices=[]
for p in ['r736/signed_composite_left.json','r737/signed_composite_left.json','r743/left384.json','r744/left448.json','r749/left512.json']:
 doc=rd(p)
 for row in doc['nodes']:
  ck(Q(row['coordinate'])==Q(row['j'],360) and row['weight']=='1/360','actual_inherited_coordinate_weight')
  indices.append(row['j'])
ck(indices==list(range(-123237,-123749,-1)) and len(set(indices))==512,'complete_LEFT512_bank')
ck(left['last_head_j']==-123748 and left['first_strict_remaining_j']==-123749 and left['cumulative_head_terms']==512 and left['index_step']==-1 and left['spacing']==left['weight']=='1/360','literal_LEFT512_endpoint')
fresh=list(range(-123749,-124325,-1))
ck(len(fresh)==576 and not set(fresh)&set(indices) and not set(fresh)&set(range(-123236,-120709)),'exact576_new_disjoint_nodes')
A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']));a=Q(int(inp['a_num']),int(inp['a_den']))
ck(yc%1==Q(A,S) and a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(a)<1,'literal_finite_source')
K,L=2**488,2**496;disc=load('ind750disc','r563/denominator_discrepancy.py')
bk,bl=(disc.budget(Q(A,S),n)for n in [K,L]);saved=rd('r737/signed_composite_left.json')['prefix_budgets']
for n,b in [(K,bk),(L,bl)]:ck({k:str(v)for k,v in b.items()}==saved[str(n)],'exact_budget_values_not_universal_validation')
mu=aa(Q(1,6*S*S));c2=aa(bl['C2']);c3=aa(bk['C3']+bl['C3']);absa=aa(abs(a));h=w=aa(Q(1,360))
jet=load('ind750jet','r501/flattened_laplace.py');ek,el=jet.Evaluator(K+1,A,S),jet.Evaluator(L+1,A,S)
newhead=arb(0);nodes=[]
checkpoint=HERE/'left1088_nodes.tmp.json'
cache=json.loads(checkpoint.read_text()) if checkpoint.exists() else {'nodes':[]}
if cache['nodes']:
 ck(cache['input_sha256']==sha(ROOT/'r519/input.json') and cache['jet_sha256']==sha(ROOT/'r501/flattened_laplace.py') and cache['precision']==5120,'checkpoint_mathematical_inputs')
 ck([z['j']for z in cache['nodes']]==fresh[:len(cache['nodes'])],'checkpoint_exact_initial_node_grid')
cached={z['j']:z['value']for z in cache['nodes']}
rawnodes=[]
for j in fresh:
 t=aa(Q(j,360)).exp()
 v=arb(cached[j]) if j in cached else (jet.extract(el.flattened(t),aa(a))-jet.extract(ek.flattened(t),aa(a)))*t**3/720
 ck(v.rad()<arb('1e-1100'),'directed_sevenjet_node_precision')
 ck(abs(v)<w*(mu*t/2+c2*t*t/arb(1).exp()+absa*c3*t**3/6),'node_original_prefix_envelope')
 s=st(v,700);ck(arb(s).contains(v),'outward_node_serialization');newhead+=v
 nodes.append({'j':j,'coordinate':str(Q(j,360)),'weight':'1/360','value':s})
 rawnodes.append({'j':j,'value':st(v,1500)})
 if len(rawnodes)%32==0 or len(rawnodes)==len(fresh):
  checkpoint.write_text(json.dumps({'input_sha256':sha(ROOT/'r519/input.json'),'jet_sha256':sha(ROOT/'r501/flattened_laplace.py'),'precision':5120,'nodes':rawnodes},indent=2)+'\n')
T=aa(Q(-124324,360)).exp()
# Strict k>=1: sum T^p exp(-p*k*h)=T^p/expm1(p*h).
terms=[w*mu*T/(2*h.expm1()),w*c2*T**2/(arb(1).exp()*(2*h).expm1()),w*absa*c3*T**3/(6*(3*h).expm1())]
rho=sum(terms,arb(0)).upper()
D=mu*(L*(L+1)-K*(K+1))/4+c2*L+absa*c3/6
cubic=w*D*T**3/(3*h).expm1()
direct=rho;rho=min(direct,cubic.upper())
ck(0<rho==cubic.upper()<direct,'complete_global_cubic_selected_below_direct')
oldrho=arb(left['selected_complete_remainder']).upper()
ck(arb(0,oldrho).contains(newhead+arb(0,rho)),'new576_plus_complete_strict_tail_nests')
for p in [1,2,3]:
 q=(-p*h).exp();ck(0<q<1,'strict_geometric_absolute_summability')
 for n in [0,1,2,17,64]:
  finite=T**p*q*(1-q**n)/(1-q);rest=T**p*q**(n+1)/(1-q)
  ck((finite+rest).overlaps(T**p/(p*h).expm1()),'finite_plus_whole_strict_remainder')
head=arb(left['signed_head'])+newhead
ctx.prec=60000
heads=old['all_retained_centers'].copy()
caps=old['all_retained_radii'].copy()
ck(len(heads)==len(caps)==20,'complete_R749_arrays_no_duplicate_append')
ck(heads.count(left['signed_head'])==1 and caps.count(left['new_composite_radius'])==1,'replace_exactly_one_head_and_composite_cap')
ck(second['last_acquired_j']==2357 and second['first_strict_omitted_j']==2359 and second['weight']=='1/360' and second['spacing']=='1/180' and heads.count(second['signed_new_head'])==caps.count(second['complete_strict_remainder'])==1,'second_right2357_full_tail_retained')
baseheads=heads.copy();baseheads.remove(left['signed_head'])
basecaps=caps.copy();basecaps.remove(left['new_composite_radius'])
complementary_composite=[*left['retained_two_suppliers'].values(),left['RIGHT96_remainder_retained'],left['serialization_surcharge_retained']]
oldcomp=sum((arb(v).upper()for v in complementary_composite),arb(0))+oldrho
newcomp=sum((arb(v).upper()for v in complementary_composite),arb(0))+rho
ck(abs(oldcomp-arb(left['new_composite_radius']))<arb('1e-470'),'complete_old_composite_rebuilt_from_components')
head_text=st(head,700)
for attempt in range(8):
 if arb(head_text).contains(head):break
 allowance=max(head.rad(),abs(head.mid())*arb(10)**(-690)).upper()*(2**attempt)
 head_text=st(head+arb(0,allowance),700)
ck(arb(head_text).contains(head),'outward_cumulative_head_serialization')
newheads=baseheads+[head_text];newcaps=basecaps+complementary_composite+[st(rho)]
ck(len(old['all_twenty_original_components'])==20 and old['all_twenty_original_components']==src['error_components'],'all_twenty_original_components')
cl=sum((arb(v).lower()for v in newheads),arb(0));cu=sum((arb(v).upper()for v in newheads),arb(0))
rad=sum((arb(v).upper()for v in newcaps),arb(0)).upper()
sl,su=cl-rad,cu+rad
ocl=sum((arb(v).lower()for v in heads),arb(0));ocu=sum((arb(v).upper()for v in heads),arb(0));orad=sum((arb(v).upper()for v in caps),arb(0)).upper()
osl,osu=ocl-orad,ocu+orad
ck(osl<sl<su<osu,'whole_source_interval_nested')
sm,phy,cc=rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')['centers'][-1]
q,q0=int(cc['q']),int(cc['qprev']);U0=Q(*map(int,cc['r']))*q;ck(U0.denominator==1,'chart_integer');U0=int(U0);U1,r=divmod(U0*q0+1,q)
D,E=166884076*q+34305871*q0,2768313*q+569074*q0;P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
ck(r==0 and U1*q-U0*q0==1 and P*E-R*D==-1 and D>0 and E>0,'exact_decreasing_original_chart')
def x(v):
 v=Q(v);return (P*v+R)/(D*v+E)
Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);sc=arb(sm['original_window_coordinate']);d=aa(x(1)-yc)
ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2,'reference_original_W')
ck(sm['smooth_floor_places']==4037,'full_smooth_floor')
slo,shi=aa(Q(int(sm['smooth_floor']),10**4037)),aa(Q(int(sm['smooth_floor'])+1,10**4037))
green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper()for v in sm['Green_error_components']),arb(0)).upper());transport=(abs(d)*(arb(31)/2-abs(d).log())).upper()
lo=slo-su+(Y*d).lower()-green-transport;hi=shi-sl+(Y*d).upper()+green+transport
olo=slo-osu+(Y*d).lower()-green-transport;ohi=shi-osl+(Y*d).upper()+green+transport
for got,saved in zip([olo,ohi],old['complete_parent_level_bounds'],strict=True):ck(abs(got-arb(saved))<arb('3e-305'),'whole_R749_parent_reproduced')
ck(olo<lo<hi<ohi<0,'physical_source_subtraction_and_nesting')
m,M,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300');ck(arb(1)/2-m<eps.log(),'full_uniform_propagation_cost')
# Exclude current rho from the original individual radii; optimize residual in [-rho,rho].
fixedrad=sum((arb(v).upper()for v in basecaps+complementary_composite),arb(0)).upper()
B=shi-cl+(Y*d).upper()+green+transport+fixedrad
rows=[]
for v in map(Q,['101/200','253/500','507/1000','127/250','509/1000','51/100','511/1000','64/125','20/39','513/1000','21/41','22/43','39/76','1/2']):
 xv=x(v);dq=xv-x(1);ds=aa(dq);wc=sc+Y*aa(xv-yc)
 ck(dq==(1-v)/((D*v+E)*(D+E))>0,'exact_full_denominator_displacement')
 ck(0<ds<arb(1)/2 and -1<wc<1,'tested_anchor_in_same_original_W')
 omega=ds*(arb(3)/2-ds.log());lower=lo+m*ds-omega-eps;upper=hi+M*ds+omega+eps
 current=B+rho+(M*ds).upper()+omega.upper()+eps;best=B-rho+(M*ds).upper()+omega.upper()+eps
 ck(abs(current-upper)<arb('1e-470'),'direct_current_upper_matches_endpoint')
 if v==Q(253,500):ck(lower>0,'requested_positive_uniform_anchor')
 if v==Q(20,39):ck(upper<0,'requested_negative_uniform_anchor')
 arg=(1000*xv+1)/(2001*xv+2);ck(xv.denominator==D*v.numerator+E*v.denominator,'full_reduced_physical_denominator')
 rows.append({'v':str(v),'uniform_right_lower':st(lower.lower()),'uniform_left_upper':st(upper.upper()),'individual_current_upper':st(current.upper()),'LEFT_remainder_only_best_upper':st(best.lower()),'window_coordinate':st(wc),'physical_displacement':st(ds),'physical_denominator':str(xv.denominator),'Hphys_denominator':str(arg.denominator)})
paths=['r749/left512.py','r749/left512.json','r748/second_right2357.py','r748/second_right2357.json','r744/left448.py','r744/left448.json','r736/signed_composite_left.json','r737/signed_composite_left.json','r743/left384.json','r519/input.json','r696/refined_source.json','r563/denominator_discrepancy.py','r501/flattened_laplace.py','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
out={'scope':'independent LEFT1088 with full R749 conditional physical consumer','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p)for p in paths},'new_node_count':576,'first_head_j':fresh[0],'last_head_j':fresh[-1],'first_strict_remaining_j':fresh[-1]-1,'cumulative_head_terms':1088,'weight':'1/360','spacing':'1/360','nodes':nodes,'fresh_signed_head':st(newhead,700),'signed_head':head_text,'complete_strict_remainder':st(rho),'complete_direct_cap':st(direct),'selected_cap':'global_finite_cubic','strict_direct_cap_terms':[st(v)for v in terms],'complete_global_cubic_cap':st(cubic),'complete_composite_radius':st(newcomp),'complete_source_bounds':[st(sl.lower()),st(su.upper())],'complete_parent_level_bounds':[st(lo.lower()),st(hi.upper())],'anchor_rows':rows,'all_twenty_original_components':old['all_twenty_original_components'],'retained_second_right2357_head':second['signed_new_head'],'retained_second_right2359_tail':second['complete_strict_remainder'],'both_actual_roots_same_W_required':True,'both_original_equations_required':True,'literal_N':'ceil(1/(2Delta))','both_anchored_errors_retained':True,'gap_barrier_retained':old['gap_barrier_retained'],'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'verified_milestone_delta':0,'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'left1088_review.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',out['total_checks'])
for k in ['fresh_signed_head','complete_strict_remainder','complete_global_cubic_cap','complete_parent_level_bounds']:print(k,out[k])
for row in rows:print(row['v'],row['uniform_right_lower'][:50],row['uniform_left_upper'][:50],row['LEFT_remainder_only_best_upper'][:50])
print('SOURCE_SHA256',sha(Path(__file__)));print('RESULT_SHA256',sha(HERE/'left1088_review.json'))
