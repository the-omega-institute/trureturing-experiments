"""Independent complete K488 base-coset acquisition and fixed-T0 consumer.

Only prior rounds are read. Infinite physical reconstruction, mixed-grid
quadrature, reciprocity and actual same-pair suppliers remain premises.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib,json,sys,time
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
CHECKS=Counter()
FIXED='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
PRIOR='395a8b8cfedba639f9bb28aa7a7d535b653c81b4d162f8618a135a4a66fc066e'
def ck(x,label):
 assert x,label
 CHECKS[label]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def aa(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def st(x,n=1000):return x.str(n,more=True)
def load(n,p):
 s=spec_from_file_location(n,ROOT/p);m=module_from_spec(s);s.loader.exec_module(m);return m
def bern(x,k):return x*x-x+Q(1,6) if k==2 else x**3-Q(3,2)*x*x+x/2
def prefix_budget(phase,K):
 # Continued-fraction denominator block bounds with upward 160-bit rounding.
 scale=2**160
 def ceil_dyadic(x):return Q((x.numerator*scale+x.denominator-1)//x.denominator,scale)
 ds=[];qs=[1];prev,cur=0,1;a,b=phase.numerator,phase.denominator
 while a:
  d,r=divmod(b,a);ds.append(d);prev,cur=cur,d*cur+prev;qs.append(cur);b,a=a,r
 J=next(i for i in range(1,len(qs)) if qs[i]>K)
 c2=ceil_dyadic(Q(K,6*phase.denominator**2));c3=Q(0)
 for i in range(J):
  q,qn=qs[i:i+2];cap=min(ds[i]-(i==0),K//q)
  c2+=cap*ceil_dyadic(Q(1,6*q)+Q(q*q//4,q*qn))
  c3+=cap*ceil_dyadic(Q(1,8*q*q)+Q(q*q//4,2*q*qn))
 return c2,c3

def main():
 start=time.perf_counter();ctx.prec=4096
 inp,old=read('r519/input.json'),read('r665/refined_source.json')
 ck(sha(ROOT/'r519/input.json')==FIXED==old['input_sha256'],'original_input_pin')
 ck(sha(ROOT/'r665/refined_source.json')==PRIOR,'prior_complete_source_pin')
 y=Q(int(inp['y_num']),int(inp['y_den']));aq=Q(int(inp['a_num']),int(inp['a_den']))
 A,S=int(inp['A']),int(inp['S']);phase=Q(A,S)
 ck(phase==y%1,'original_phase')
 ck(aq==-2*(1/(y+Q(1,1000))+1/(y+Q(2,2001))) and abs(aq)<Q(3,2),'both_actual_moving_denominators')
 ck((old['K_bits'],old['B_bits'],old['h'],old['strip_half_width'])==(496,512,'1/360','3*pi/8'),'overall_source_cutoffs_retained')
 scalar=load('ind667_scalar','r501/review/scalar_flatten.py')
 jet=load('ind667_jet','r501/flattened_laplace.py')
 ref=load('ind667_prefix_reference','r563/denominator_discrepancy.py')
 for den in range(3,15):
  for num in (1,den-1):
   for K in (1,7,19):
    for a in (Q(-1),Q(-1,7)):
     z=Q(2,3)
     direct=sum(((n*bern(Q(n*num%den,den),2)-a*bern(Q(n*num%den,den),3)/3)*z**n for n in range(1,K+1)),Q(0))
     ck(scalar.scalar(num,den,K+1,a,lambda c:z**c,Q)==direct,'finite_literal_scalar_controls')
 K=2**488
 budget=prefix_budget(phase,K);bref=ref.budget(phase,K)
 ck(budget==(bref['C2'],bref['C3']),'separate_prefix_algorithm_agrees')
 c2,c3=map(aa,budget);a=aa(aq);mu=aa(Q(1,6*S*S))
 def remainder(j):
  T=aa(Q(j,360)).exp()
  return (mu*T/2+c2*T*T/(2*arb(1).exp())+abs(a)*c3*T**3/18)/4
 oldtail,newtail=remainder(-121712),remainder(-122448)
 ck(arb(old['error_components']['left']).contains(oldtail),'actual_prior_left_boundary')
 ck(newtail<arb('1e-295')<remainder(-122444),'closest_endpoint_under_target')
 ck(Q(1,360)/Q(4,360)==Q(1,4),'strict_coset_density')
 alternative=jet.Evaluator(K+1,A,S)
 rows=[];acc=arb(0)
 for idx,j in enumerate(range(-122448,-121715,4)):
  T=aa(Q(j,360)).exp()
  value=scalar.scalar(A,S,K+1,a,lambda c:(-c*T).exp(),arb,lambda c:(-c*T).expm1())*T**3/720
  ck(value.is_finite() and value.rad()<arb('1e-950'),'actual_full_K488_node_precision')
  val=st(value);ck(arb(val).contains(value),'node_outward_serialization')
  if idx%24==0 or idx==183:
   other=jet.extract(alternative.nested(T),a)*T**3/720
   ck(value.overlaps(other) and abs(value-other)<arb('1e-900'),'separate_seven_jet_node_check')
  rows.append({'j':j,'coordinate':str(Q(j,360)),'weight':'1/360','weighted_value':val})
  acc+=value
  if len(rows)%48==0:print(json.dumps({'nodes':len(rows),'seconds':time.perf_counter()-start}),flush=True)
 ck(len(rows)==len({r['j'] for r in rows})==184,'complete_exact_requested_bank')
 ck(rows[0]['j']==-122448 and rows[-1]['j']==-121716 and all(r['j']%4==0 for r in rows),'previous_endpoint_excluded_new_endpoint_included')
 ck(abs(acc)+newtail<oldtail,'signed_block_plus_full_strict_remainder_nested')
 ctx.prec=60000
 correction=st(acc);ck(arb(correction).contains(acc),'signed_bank_outward')
 finite_raw=arb(old['finite_grid'])+arb(correction);finite_string=st(finite_raw);finite=arb(finite_string)
 ck(finite.contains(finite_raw),'finite_source_outward')
 ck(finite.rad()>=arb(old['finite_grid']).rad(),'complete_inherited_finite_radius_retained')
 errors=dict(old['error_components']);errors['left']=st(newtail,180)
 ck(arb(errors['left']).contains(newtail),'strict_remainder_outward')
 ck(len(errors)==20,'all_twenty_positive_allowances')
 for k,v in errors.items():
  ck(arb(v)>0,'each_positive_allowance')
  if k!='left':ck(v==old['error_components'][k],'nineteen_other_strings_exact')
 analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
 complete=finite+arb(0,analytic.upper());complete_string=st(complete);effective=complete.union(arb(complete_string))
 ck(arb(complete_string).contains(complete),'complete_source_outward')
 ck(arb(old['complete_source']).contains(effective),'complete_source_nested')
 ck('baseline_reverse_conversion_allowance' in old['reconstructed_R630_parts'],'actual_reverse_conversion_leaf_present')
 ck(old['reconstructed_R630_parts']==read('r661/refined_source.json')['reconstructed_R630_parts'],'precise_R593_R595_R596_and_all_other_finite_leaves_retained')
 ck(arb(old['reverse_conversion_explicit_radius'])>0,'positive_reverse_conversion_radius_retained')
 sm,phy,native=map(read,('r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'))
 cc=native['centers'][-1];q,q0=int(cc['q']),int(cc['qprev'])
 U0=int(Q(*map(int,cc['r']))*q);U1=(U0*q0+1)//q
 ck(U1*q-U0*q0==1,'original_unimodular_chart')
 w=Q(21217169,103212877);parent=(U0+U1*w)/(q+q0*w)
 D13,P13=2768313*q+569074*q0,2768313*U0+569074*U1
 D14,P14=100444564*q+20648095*q0,100444564*U0+20648095*U1
 D,p=D14+D13,P14+P13
 ck(parent==Q(p,D) and p*D14%D==1,'full_original_parent_and_negative_orientation_inverse')
 ck(P14*D13-P13*D14==-1,'negative_physical_orientation')
 ck(len(str(D))==1463 and len(str(((1000*parent+1)/(2001*parent+2)).denominator))==4098,'both_full_physical_denominator_sizes')
 Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
 ck(sm['smooth_floor_places']==4037,'absolute_precision_smooth_floor')
 ten=arb(10)**4037
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*ten)+arb(0,(1/(2*ten)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 def level(x,source):
  dx=aa(x-y);ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'literal_original_transport_window')
  return smooth-source+Y*dx+arb(0,green)+arb(0,(abs(dx)*(arb(31)/2-abs(dx).log())).upper())
 value=level(parent,effective)
 oldanalytic=sum((arb(v).upper() for v in old['error_components'].values()),arb(0))
 oldsource=(arb(old['finite_grid'])+arb(0,oldanalytic.upper())).union(arb(old['complete_source']))
 oldvalue=level(parent,oldsource);ck(oldvalue.contains(value),'full_parent_interval_nested')
 c=1-(2*arb.pi()).log()+arb.const_euler();delta=5*arb(D)/Y
 up=arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
 kp=-2*arb(D).log()+c+arb(2).log()+delta+1
 ck(delta<arb(1)/4 and up+kp>1,'full_parent_straddle_domain')
 window=up+(2*arb(D)).log()-(up+kp).log()
 signed=bool(value>0 or value<0);excluded=bool(signed and -(abs(value)/2).log()<window)
 B=5*q+q0;H=Q(34*q+7*q0,B)
 fa=level(Q(5*U0+U1,B),effective);qs=4*q+q0
 E2=2*(2+arb(qs).log()+5/Y)/arb(qs)**2+8/arb(qs)**3+2/arb(qs)**4
 tlo=(-fa.upper()-2*E2)*arb(B)**2/Y;thi=(-fa.lower()+2*E2)*arb(B)**2/Y
 invert=lambda t:(77057-(29675+77057*aa(H))*t)/((1076718+2795911*aa(H))*t-2795911)
 vl,vu=invert(thi),invert(tlo)
 ck(arb('0.00555287495485634')<vl<vu<arb('16.6145805733769'),'both_same_original_roots_in_inherited_band')
 if vl>1:side='both_above_1'
 elif vu<1:side='both_below_1'
 else:side='unresolved'
 inherited=read('r666/thirty_integral_return.json')
 ck(arb(inherited['retained_necessary_gap_log_lower'])>arb('3.57218044054884e4094'),'stronger_inherited_barrier_retained')
 paths=('r519/input.json','r665/refined_source.json','r501/review/scalar_flatten.py','r501/flattened_laplace.py','r563/denominator_discrepancy.py','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r661/refined_source.json','r666/thirty_integral_return.json')
 out={'scope':'independent finite K488 base-coset acquisition; physical source and supplier bridges remain conditional',
  'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in paths},'owner_r667_outputs_read':False,
  'node_bits':4096,'source_bits':60000,'historical_K_bits':488,'source_K_bits':496,'source_B_bits':512,
  'first_j':-122448,'last_j':-121716,'step_j':4,'node_count':len(rows),'nodes':rows,
  'signed_added_block':correction,'new_complete_coset_tail':st(newtail,180),'C2':str(budget[0]),'C3':str(budget[1]),
  'finite_grid':finite_string,'serialized_finite_radius':st(finite.rad(),180),'analytic_radius':st(analytic,180),
  'complete_source':complete_string,'error_components':errors,
  'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
  'parent_V15':'1','parent_native_w':str(w),'parent_level':st(value),'parent_level_bounds':[st(value.lower(),180),st(value.upper(),180)],
  'parent_sign':1 if value>0 else -1 if value<0 else 0,'parent_contains_zero':value.contains(0),'parent_straddle_excluded':excluded,
  'parent_straddle_log_window_lower':st(window.lower(),180),'parent_straddle_log_magnitude_upper':st((-(abs(value)/2).log()).upper(),180) if signed else None,
  'actual_V15_band':[st(vl.lower(),180),st(vu.upper(),180)],'actual_same_root_side_of_parent':side,
  'necessary_gap_log_lower':inherited['retained_necessary_gap_log_lower'],
  'both_original_equations_retained':True,'fixed_T0_changed':False,'literal_N_changed':False,
  'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
  'assertions':dict(CHECKS),'total_assertions':sum(CHECKS.values()),'seconds':time.perf_counter()-start}
 (HERE/'independent_base_coset.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('node_count','signed_added_block','new_complete_coset_tail','parent_level_bounds','parent_sign','parent_straddle_excluded','actual_V15_band','actual_same_root_side_of_parent','total_assertions','seconds')},indent=2),flush=True)
if __name__=='__main__':main()
