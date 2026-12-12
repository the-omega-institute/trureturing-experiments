"""Independent direct-endpoint audit of the strict full-K488 odd-left tail.

Conditional directed calculation; historical exact moments are reused.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
C=Counter()
def ck(v,k):
 assert v,k
 C[k]+=1
def rd(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def st(v):return v.str(180,more=True)
def main():
 ctx.prec=60000
 inp,mom,oldcap,bank,head,pri,lef,src,sm,phy,native,r746=map(rd,['r519/input.json','r746/review/signed_left_review.json','r739/cubic_tail.json','r658/refined_source.json','r738/signed_odd_left.json','r745/native_right.json','r744/left448.json','r696/refined_source.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r746/signed_left.json'])
 ck(sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_input')
 for p,d in [('r746/review/signed_left_review.py',mom),('r739/cubic_tail.py',oldcap),('r738/signed_odd_left.py',head),('r745/native_right.py',pri),('r744/left448.py',lef),('r746/signed_left.py',r746)]:
  ck(sha(ROOT/p)==d['program_sha256'],'historical_source_identity')
  for q,h in d['dependency_sha256'].items():ck(sha(ROOT/q)==h,'historical_direct_dependency_identity')
 ck(bank['actual_integrand_K_bits']==488 and bank['first_j']==-122862 and bank['j_step']==4,'original_full_K488_bank')
 ck([n['j'] for n in bank['nodes']]==list(range(-122862,-121345,4)),'entire_historical_odd_bank')
 ck([n['j'] for n in head['nodes']]==list(range(-122866,-122991,-4)),'all32_existing_newer_nodes')
 for n in head['nodes']:
  ck(Q(n['coordinate'])==Q(n['j'],360) and Q(n['weight'])==Q(1,360),'exact_node_coordinate_and_physical_weight')
 ck((oldcap['last_acquired_j'],oldcap['first_strict_remaining_j'],oldcap['index_step'],oldcap['weight'],oldcap['effective_log_spacing'])==(-122990,-122994,-4,'1/360','1/90'),'actual_strict_grid')
 M0=Q(mom['M0_exact']);K=2**488;S=int(inp['S']);a=Q(int(inp['a_num']),int(inp['a_den']));yc=Q(int(inp['y_num']),int(inp['y_den']))
 mu,c2,c3=map(Q,[oldcap['mu'],oldcap['C2_K'],oldcap['C3_K']])
 ck(mu==Q(1,6*S*S) and yc%1==Q(int(inp['A']),S),'phase_and_mean')
 ck(a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'full_original_coefficient')
 D4=mu*K*(K+1)*(2*K+1)/12+c2*K*K+abs(a)*c3*K/3
 ck(M0==Q(r746['M0_exact']) and D4==Q(mom['D4'])==Q(r746['D4_exact']),'same_uncentered_exact_M0_D4')
 T=(arb(-122990)/360).exp();h=arb(1)/90;w=arb(1)/360
 c=w*aa(M0)*T**3/(2*(3*h).expm1());rho=w*aa(D4)*T**4/(4*h).expm1()
 T2=(arb(-122985)/360).exp();h2=arb(1)/180
 cprev=w*aa(M0)*T2**3/(2*(3*h2).expm1());rprev=w*aa(D4)*T2**4/(4*h2).expm1()
 ck(cprev.overlaps(arb(r746['signed_complete_tail_center'])) and rprev.overlaps(arb(r746['complete_fourth_order_error'])),'current_second_left_recomputed')
 R=arb(oldcap['selected_complete_cubic_remainder']).upper()
 ck(abs(c)+rho<R and rho>0,'new_complete_tail_strict_nesting')
 for n in [1,2,5,32,412]:
  ps=sum((w*aa(M0)*(T*(-k*h).exp())**3/2 for k in range(1,n+1)),arb(0))
  pe=sum((w*aa(D4)*(T*(-k*h).exp())**4 for k in range(1,n+1)),arb(0))
  ck((ps+c*(-3*n*h).exp()).overlaps(c),'signed_strict_geometric_partition')
  ck((pe+rho*(-4*n*h).exp()).overlaps(rho),'complete_unsigned_geometric_partition')
 # Direct original-prefix Abel diagnostics include endpoint K and no weighted supplier.
 for N in [1,2,9,33]:
  X=[Q(0)]+[Q((-1)**j*(j%5+1),7) for j in range(1,N+1)];C2=max(map(abs,X))
  for u in [Q(1,100),Q(1,3),Q(2)]:
   t=aa(u);g=[arb(0)]+[j*(1-(-j*t).exp()) for j in range(1,N+1)]
   lhs=sum((aa(X[j]-X[j-1])*g[j] for j in range(1,N+1)),arb(0))
   rhs=aa(X[N])*g[N]-sum((aa(X[j])*(g[j+1]-g[j]) for j in range(1,N)),arb(0))
   ck(lhs.overlaps(rhs),'original_prefix_Abel_identity')
   ck(abs(lhs)<2*aa(C2)*N*N*t,'original_prefix_D4_weight_bound')
 twelve,whole,four,errors=pri['retained_twelve_signed_occurrences'],pri['retained_two_whole_components'],pri['retained_four_other_remainders'],pri['all_twenty_original_components']
 ck(errors==r746['all_twenty_original_components']==src['error_components'] and len(errors)==20,'all_twenty_literal_occurrences')
 ck(len(twelve)==12 and len(whole)==2 and len(four)==4,'component_counts')
 ck(set(twelve)|set(whole)|{'source','right','odd_left','second_odd_left','odd_right','second_odd_right'}==set(errors),'complete_partition')
 ck(arb(four['odd_left_cubic_remainder_retained']).contains(R),'existing_odd_radius_identity')
 ck(head['signed_head']==oldcap['signed32_head_retained']==rd('r742/second_right_discrete.json')['signed32_head_retained'],'same_signed32_head')
 ck(lef['cumulative_head_terms']==448 and lef['last_head_j']==-123684 and lef['first_strict_remaining_j']==-123685,'LEFT448_complete')
 ck(pri['last_acquired_j']==2356 and pri['first_strict_omitted_j']==2360 and pri['spacing']=='1/90' and pri['weight']=='1/360','native_RIGHT2356_complete')
 ck(pri['RIGHT96_head_retained']==lef['RIGHT96_head_retained'] and pri['RIGHT96_remainder_retained']==lef['RIGHT96_remainder_retained'],'RIGHT96_complete')
 centers=[arb(src['finite_grid'])]+[arb(v[0]) for v in twelve.values()]+[arb(pri['RIGHT96_head_retained']),arb(head['signed_head']),arb(pri['LEFT448_head_retained']),arb(pri['signed_new_head']),cprev]
 radii=[arb(v[1]).upper() for v in twelve.values()]+[arb(v).upper() for v in whole.values()]+[arb(v).upper() for k,v in four.items() if k not in ['odd_left_cubic_remainder_retained','second_odd_left_cubic_remainder_retained']]+[arb(pri['retained_composite_radius']).upper(),arb(pri['complete_strict_remainder']).upper(),rprev.upper()]
 baseLo=sum((v.lower() for v in centers),arb(0));baseHi=sum((v.upper() for v in centers),arb(0));comp=sum(radii,arb(0)).upper()
 sourcelo=baseLo+c.lower()-comp-rho.upper();sourcehi=baseHi+c.upper()+comp+rho.upper()
 cc=native['centers'][-1];q,q0=int(cc['q']),int(cc['qprev']);U0=Q(*map(int,cc['r']))*q;ck(U0.denominator==1,'chart_integer_U0');U0=int(U0);U1,rem=divmod(U0*q0+1,q)
 D,E=166884076*q+34305871*q0,2768313*q+569074*q0;P,R0=166884076*U0+34305871*U1,2768313*U0+569074*U1
 ck(rem==0 and U1*q-U0*q0==1 and P*E-R0*D==-1 and D>0 and E>0,'literal_decreasing_chart')
 x=lambda v:(P*Q(v)+R0)/(D*Q(v)+E);x0=x(1);Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);ds0=aa(x0-yc);sc=arb(sm['original_window_coordinate']);yd=Y*ds0
 ck(Y.rad()<1 and -1<sc+yd<1 and 2/Y<arb(1)/2,'same_W_reference_absolute_precision')
 scale=10**4037;ck(sm['smooth_floor_places']==4037,'smooth_full_floor')
 smoothlo=aa(Q(int(sm['smooth_floor']),scale));smoothhi=aa(Q(int(sm['smooth_floor'])+1,scale))
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper());transport=(abs(ds0)*(arb(31)/2-abs(ds0).log())).upper()
 bLo=smoothlo-baseHi+yd.lower()-green-transport-comp;bHi=smoothhi-baseLo+yd.upper()+green+transport+comp
 prevlo=bLo-R;prevhi=bHi+R;newlo=bLo-c.upper()-rho.upper();newhi=bHi-c.lower()+rho.upper()
 ck(newlo>prevlo and newhi<prevhi,'physical_interval_strict_nesting')
 ck(prevlo>arb(r746['complete_parent_level_bounds'][0]) and prevhi<arb(r746['complete_parent_level_bounds'][1]),'direct_prior_inside_R746_Arb_ball')
 ck(abs((newlo-prevlo)-(-c.upper()+R-rho.upper()))<arb('1e-1000') and abs((newhi-prevhi)-(-c.lower()-R+rho.upper()))<arb('1e-1000'),'physical_subtraction_both_directions')
 m,M,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300');ck(arb(1)/2-m<eps.log(),'full_uniform_propagation_cost')
 rows=[]
 for v in map(Q,['101/200','253/500','507/1000','127/250','509/1000','51/100','18/35','37/72','19/37','20/39','21/41','1/2']):
  point=x(v);delta=point-x0;da=aa(delta);co=sc+Y*aa(point-yc)
  ck(delta==(1-v)/((D*v+E)*(D+E))>0,'exact_displacement')
  ck(0<da<arb(1)/2 and -1<co<1,'anchor_same_W')
  omega=da*(arb(3)/2-da.log());lo=newlo+(m*da).lower()-omega.upper()-eps;hi=newhi+(M*da).upper()+omega.upper()+eps
  best=bHi-c.upper()-rho.upper()+(M*da).upper()+omega.upper()+eps
  ck(abs((hi-best)-(2*rho.upper()+c.upper()-c.lower()))<arb('1e-1000'),'direct_complement_stopping_floor')
  if v==Q(101,200):ck(lo>0,'required_lower101_200')
  if v==Q(19,37):ck(hi<0,'required_upper19_37')
  Harg=(1000*point+1)/(2001*point+2);ck(point.denominator==D*v.numerator+E*v.denominator,'full_reduced_denominator')
  rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),'fixed_odd_left_only_best_upper':st(best.lower()),'window_coordinate':st(co),'physical_denominator':str(point.denominator),'Hphys_argument_denominator':str(Harg.denominator),'denominator_digits':[len(str(point.denominator)),len(str(Harg.denominator))]})
 paths=['r519/input.json','r746/review/signed_left_review.json','r746/review/signed_left_review.py','r739/cubic_tail.json','r739/cubic_tail.py','r658/refined_source.json','r738/signed_odd_left.json','r738/signed_odd_left.py','r745/native_right.json','r745/native_right.py','r744/left448.json','r744/left448.py','r696/refined_source.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r746/signed_left.json','r746/signed_left.py','r742/second_right_discrete.json']
 out={'scope':'independent strict full-K488 odd-left signed complete tail and direct twenty-occurrence consumer, conditional on original suppliers','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in paths},'M0_exact':str(M0),'D4_exact':str(D4),'old_radius':st(R),'center':st(c),'error':st(rho),'tail_bounds':[st((c-rho).lower()),st((c+rho).upper())],'J':-122990,'first_omitted':-122994,'index_step':-4,'physical_weight':'1/360','log_spacing':'1/90','historical_bank_nodes':len(bank['nodes'])+len(head['nodes']),'new_nodes':0,'all_twenty_original_components':errors,'retained_twelve_signed_occurrences':twelve,'retained_two_whole_components':whole,'second_left_center_retained':st(cprev),'second_left_error_retained':st(rprev),'remaining_two_coset_remainders':{k:v for k,v in four.items() if k not in ['odd_left_cubic_remainder_retained','second_odd_left_cubic_remainder_retained']},'complete_source_endpoints':[st(sourcelo.lower()),st(sourcehi.upper())],'complete_parent_level_bounds':[st(newlo.lower()),st(newhi.upper())],'anchor_rows':rows,'both_original_equations_required':True,'both_actual_roots_same_W_required':True,'literal_N':'ceil(1/(2Delta))','gap_barrier_retained':pri['retained_gap_barrier'],'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'checks':dict(C),'total_checks':sum(C.values())}
 (HERE/'odd_left_review.json').write_text(json.dumps(out,indent=2)+'\n')
 print('CHECKS',out['total_checks']);print('TAIL',st(c),st(rho));print('PARENT',*[arb(v).str(35) for v in out['complete_parent_level_bounds']])
 for row in rows:print(row['v'],arb(row['uniform_right_lower']).str(35),arb(row['uniform_left_upper']).str(35),'best',arb(row['fixed_odd_left_only_best_upper']).str(35))
if __name__=='__main__':main()
