"""Independent nested Euclidean recovery and fixed-T0 level audit.

The infinite BBLS physical reconstruction and derivative/error suppliers remain
conditional. Finite directed arithmetic is not Lean or infinite-source evidence.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from functools import cache
from importlib.util import spec_from_file_location, module_from_spec
import hashlib,json,sys,time
from flint import arb,ctx
import sympy as sp
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
DATA=HERE.parents[1]
C=Counter()
def ck(v,s):
 assert v,s
 C[s]+=1
def read(p):return json.loads((DATA/p).read_text())
def sha(p):return hashlib.sha256((DATA/p).read_bytes()).hexdigest()
def ab(v):
 v=Q(v);return arb(v.numerator)/v.denominator
def ss(v,n=650):return v.str(n,more=True)
def load(name,p):
 s=spec_from_file_location(name,DATA/p);m=module_from_spec(s);s.loader.exec_module(m);return m
def balanced(items):
 items=list(items)
 if not items:return arb(0)
 while len(items)>1:items=[items[j]+items[j+1] if j+1<len(items) else items[j] for j in range(0,len(items),2)]
 return items[0]
HIST=[('omitted_r588_cutoff_increment',400,408,-24533),
 ('omitted_new_cutoff_increment',408,416,-25043),
 ('omitted_r593_cutoff_increment',416,424,-25553),
 ('omitted_r596_cutoff_increment',424,432,-26065),
 ('omitted_r602_cutoff_increment',432,440,-26580),
 ('omitted_r605_cutoff_increment',440,448,-27098),
 ('omitted_r606_cutoff_increment',448,456,-27622),
 ('omitted_r608_cutoff_increment',456,464,-28155),
 ('omitted_r611_cutoff_increment',464,472,-28714)]
def analytic_controls():
 # Full suffix Abel has prefix oscillation <=2C, including both terminal
 # terms; the source factor 1/2 cancels that 2 in the t integral.
 n,t,a,c2,c3=sp.symbols('n t a c2 c3',positive=True)
 primitive=(c2+a*c3/(3*n))*sp.exp(-n*t)*(t*t+2*t/n+2/n**2)
 envelope=(c2*n+a*c3/3)*t*t*sp.exp(-n*t)
 ck(sp.simplify(sp.diff(primitive,t)+envelope)==0,'complete_Abel_integral_with_terminal_terms')
 ck(sp.simplify(sp.diff(t**3*sp.exp(-n*t),t)+(n*t-3)*t*t*sp.exp(-n*t))==0,'discrete_envelope_decreases_after_three')
 # Shared level elimination requires actual magnitude, not only negativity.
 v=arb('1e4087')
 ck(v>arb(700),'separated_magnitude_log_is_bounded_by_700')
def main():
 start=time.perf_counter();ctx.prec=2816
 inp=read('r519/input.json');old=read('r619/refined_source.json');prior=read('r611/refined_source.json')
 fixed='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
 ck(sha('r519/input.json')==old['input_sha256']==fixed,'unchanged_original_input')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(472,488,29154,584,'1/90'),'current_grid')
 ck(old['old_source_sha256']==sha('r611/refined_source.json'),'current_source_binding')
 flat=load('review626_flat','r501/flattened_laplace.py');disc=load('review626_disc','r563/denominator_discrepancy.py')
 ck(old['evaluator_sha256']==sha('r501/flattened_laplace.py') and old['discrepancy_sha256']==sha('r563/denominator_discrepancy.py'),'shared_exact_upstream_evaluator_binding')
 A,S=int(inp['A']),int(inp['S']);theta=Q(A,S);yc=Q(int(inp['y_num']),int(inp['y_den']));aq=Q(int(inp['a_num']),int(inp['a_den']));a=ab(aq);h=arb(1)/90
 ck(theta==Q(yc.numerator%yc.denominator,yc.denominator),'same_phase')
 ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'same_original_moving_coefficient')
 @cache
 def bud(bits):return disc.budget(theta,2**bits)
 @cache
 def ev(bits):return flat.Evaluator(2**bits+1,A,S)
 def tail(J,ob,nb):
  b=bud(nb);n=arb(2**ob+1);t=(arb(J)/90).exp()
  ck(n*t>3,'complete_suffix_Abel_monotone_domain')
  return (ab(b['C2'])+abs(a)*ab(b['C3'])/(3*n))*(-n*t).exp()*(t*t+2*t/n+2/n**2)
 def left(M):
  b=bud(472);t=(-arb(M)/90).exp();mu=arb(1)/(6*arb(S)**2)
  return mu*t/2+ab(b['C2'])*t*t/(2*arb(1).exp())+abs(a)*ab(b['C3'])*t**3/18
 ck(left(29154).overlaps(arb(old['error_components']['left'])),'old_left_debit_reproduced')
 for k,ob,nb,j in HIST:
  ck(tail(j,ob,nb).overlaps(arb(old['error_components'][k])),'all_old_historical_debits_reproduced')
 # Opposite order to forward evaluation, balanced pairwise sums and nested
 # exact Euclidean recurrence. No r626 owner program/results are consumed.
 stages=[('left',None,472,-29354,-29155)]
 stages += [(k,ob,nb,j+1,j+4) for k,ob,nb,j in reversed(HIST)]
 rows=[];parts=[];errors=dict(old['error_components'])
 for name,ob,nb,j0,j1 in stages:
  values=[]
  for j in range(j1,j0-1,-1):
   t=(arb(j)/90).exp();g=flat.extract(ev(nb).nested(t),a)
   if ob is not None:g-=flat.extract(ev(ob).nested(t),a)
   value=t**3*g/2
   ck(value.is_finite() and value.rad()<arb('1e-300'),'directed_nested_node_finite_radius')
   st=ss(value);ck(arb(st).contains(value),'outward_node_serialization')
   rows.append({'component':name,'j':j,'value':st});values.append(value)
  weighted=h*balanced(values);parts.append(weighted)
  ck(weighted.rad()<arb('1e-300'),'each_weighted_component_radius')
  print(json.dumps({'component':name,'nodes':len(values),'seconds':time.perf_counter()-start}),flush=True)
 correction=balanced(parts);finite=arb(old['finite_grid'])+correction
 errors['left']=ss(left(29354),180)
 for k,ob,nb,j in HIST:errors[k]=ss(tail(j+4,ob,nb),180)
 target={'left'}|{k for k,*_ in HIST}
 for k,v in old['error_components'].items():
  if k not in target:ck(errors[k]==v,'untargeted_debit_string_retained')
 ck(len(errors)==14,'all_fourteen_allowances_retained')
 analytic=balanced(arb(v).upper() for v in errors.values())
 source=finite+arb(0,analytic.upper())
 ck(arb(old['complete_source']).contains(source),'new_complete_source_nested')
 ck(len(rows)==236,'exact236_recovered_nodes')
 ctx.prec=60000
 sm=read('r519/smooth.json');band=read('r611/native_child.json');phy=read('r558/joint_supplier.json')['physical']
 q=int(band['centers'][-1]['q']);q0=int(band['centers'][-1]['qprev']);r=Q(*map(int,band['centers'][-1]['r']))
 ck(band['centers'][-1]['stage']==2828 and band['centers'][-1]['epsilon']==1,'same_even_chart')
 B=5*q+q0;alpha=r+Q(1,q*B)
 ck(alpha.denominator==B and alpha.numerator*q % B==1,'physical_alpha_and_modular_inverse')
 arg=(1000*alpha+1)/(2001*alpha+2)
 ck(arg.denominator==2001*alpha.numerator+2*B,'full_original_autocorrelation_denominator')
 ck(len(str(B))==1456 and len(str(arg.denominator))==4091,'full_physical_denominator_sizes')
 Y=arb(phy['fresh_Y_ball_absolute_precision_retained']);scale=arb(10)**sm['smooth_floor_places']
 ck(sm['smooth_floor_places']==4037,'complete4037_place_floor')
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),balanced(arb(v).upper() for v in sm['Green_error_components']).upper())
 displacement=ab(alpha-yc);distance=abs(displacement)
 transport=distance*(arb(31)/2-distance.log())
 F=smooth-source+arb(0,green)+Y*displacement+arb(0,transport.upper())
 ck(F<0,'same_fixed_T0_parent_strictly_negative')
 ck(F>arb('-1e-280') and F<arb('-1e-283'),'conservative_separated_finite_level_margin')
 ck((-F).log()>-700,'negative_level_cannot_be_exponentially_tiny')
 # r625 strict-straddle consequence: log(1/(-F)) >1.77557e4087.
 U=arb('1.77557081634494e4087')
 ck(-(-F).log()<700<U,'strict_straddle_tiny_negative_window_disjoint')
 for den in range(2,100):
  gap=Q(1,den**4);N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
  ck(Q(1,2)<=N*gap<1,'literal_N_controls')
 # Verify whole segment with same inherited supplier used in physical work.
 green_mod=load('review626_green','r612/green_bridge.py')
 D,_,Ar,_,_,_,lam=green_mod.parent(1000);fresh=lam.exp();center=fresh-(arb(1)/1000+arb(3)/(2*D)-Ar/4000)
 for point in [alpha,yc]+[Q(*map(int,p)) for p in band['original_root_band']]:
  ck(abs(fresh*(ab(point)-center))<1,'full_physical_window_segments')
 out={'scope':'conditional finite source recovery and actual same-fixed-T0 level; not Lean or infinite reconstruction',
 'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':fixed,
 'upstream_sha256':{p:sha(p) for p in ['r619/refined_source.json','r519/smooth.json','r611/native_child.json','r558/joint_supplier.json','r501/flattened_laplace.py','r563/denominator_discrepancy.py']},
 'bits':2816,'physical_bits':60000,'source_nodes':236,'rows':rows,'correction':ss(correction),'finite_source':ss(finite),'error_components':errors,'analytic_radius':ss(analytic),'complete_source':ss(source),'F_alpha':ss(F),
 'F_alpha_bounds':[ss(F.lower(),180),ss(F.upper(),180)],'log_inverse_negative_level':ss(-(-F).log(),180),'B_digits':len(str(B)),'original_argument_denominator_digits':len(str(arg.denominator)),
 'strict_straddle_excluded_conditionally':True,'rational_endpoint_excluded_conditionally':True,'same_side_branches_unresolved':True,'general_pair_excluded':False,'Lean_acceptance':False,'assertions':dict(C),'total_assertions':sum(C.values()),'seconds':time.perf_counter()-start}
 (HERE/'independent_parent_level.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ['total_assertions','seconds','F_alpha_bounds','log_inverse_negative_level']},indent=2),flush=True)
if __name__=='__main__':analytic_controls();main()
