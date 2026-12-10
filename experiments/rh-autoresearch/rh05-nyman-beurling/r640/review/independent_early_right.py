"""Independent complete-tail and literal same-parent source verification.

Requires Python >=3.12 and python-flint. Finite checks do not establish
infinite reconstruction, original root existence, or Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import spec_from_file_location,module_from_spec
from pathlib import Path
import hashlib,json,math,sys,time
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNT=Counter()
STAGES=[('omitted_r588_cutoff_increment',400,408,-24522),
        ('omitted_new_cutoff_increment',408,416,-25030),
        ('omitted_r593_cutoff_increment',416,424,-25539),
        ('omitted_r596_cutoff_increment',424,432,-26049)]
FIXED='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
def ck(x,k):
 assert x,k
 COUNT[k]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def st(x,n=650):return x.str(n,more=True)
def load(n,p):
 s=spec_from_file_location(n,ROOT/p);m=module_from_spec(s);s.loader.exec_module(m);return m
def bern(x,k):
 x-=math.floor(x)
 return x*x-x+Q(1,6) if k==2 else x**3-Q(3,2)*x*x+x/2

def small():
 ctx.prec=1536
 prefix=load('r640_ind_small_budget','r632/review/independent_source.py')
 jet=load('r640_ind_small_jet','r501/flattened_laplace.py')
 for den in range(4,18):
  for num in (1,den//2,den-1):
   if math.gcd(num,den)!=1:continue
   phase=Q(num,den);old,new=max(1,den//4),den-1
   C2,C3=map(ab,prefix.budget(phase,new));mu=arb(1)/(6*den**2)
   for aq in (Q(-1),Q(-1,7)):
    a=ab(aq);n0=arb(old+1);h=arb(1)/3;J=7
    ev={k:jet.Evaluator(k+1,num,den) for k in (old,new)}
    coeff=C2+mu*(new-old)/2+abs(a)*C3/(3*n0)
    T=(J*h).exp();tail=coeff*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)
    ck(n0*T>3,'small_monotonicity_domain')
    total=arb(0)
    for j in range(J+1,J+16):
     t=(j*h).exp()
     direct=t**3/2*sum(((-n*t).exp()*(n*ab(bern(n*phase,2))-a*ab(bern(n*phase,3))/3) for n in range(old+1,new+1)),arb(0))
     got=t**3/2*(jet.extract(ev[new].flattened(t),a)-jet.extract(ev[old].flattened(t),a))
     ck(got.overlaps(direct),'small_sevenjet_literal_Bernoulli')
     majorant=coeff*n0*t**3*(-n0*t).exp()
     ck(abs(direct)<majorant,'small_complete_pointwise_majorant')
     preceding=((j-1)*h).exp()
     ck(majorant<coeff*n0*preceding**3*(-n0*preceding).exp(),'small_preceding_log_cell')
     total+=h*abs(direct)
    ck(total<tail,'small_absolute_tail_bound')

def acquire():
 ctx.prec=4096
 inp,old=read('r519/input.json'),read('r638/refined_source.json')
 ck(sha(ROOT/'r519/input.json')==old['input_sha256']==FIXED,'original_input_bound')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(480,496,29845,588,'1/90'),'same_source_cutoff_grid')
 A,S=int(inp['A']),int(inp['S']);phase=Q(A,S)
 aq=Q(int(inp['a_num']),int(inp['a_den']));yc=Q(int(inp['y_num']),int(inp['y_den']))
 ck(yc%1==phase,'source_phase_is_original_yc')
 ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<1,'same_moving_coefficient')
 a,h,mu=ab(aq),arb(1)/90,arb(1)/(6*arb(S)**2)
 hist=read('r630/source_increment.json')['selected_nodes']
 prefix=load('r640_ind_native_budget','r632/review/independent_source.py')
 jet=load('r640_ind_native_jet','r501/flattened_laplace.py')
 ev={b:jet.Evaluator(2**b+1,A,S) for b in (400,408,416,424,432)}
 errors=dict(old['error_components']);rows=[];parts={};stages={};start=time.perf_counter()
 for key,ob,nb,J in STAGES:
  ck(max(r['j'] for r in hist if r['stage']==key)==J,'historical_last_actual_node')
  ck(errors[key]==read('r630/refined_source.json')['error_components'][key],'old_allowance_unchanged_to_r638')
  c2,c3=map(ab,prefix.budget(phase,2**nb));n0=arb(2**ob+1)
  mean=mu*(2**nb-2**ob)/2
  coeff=c2+mean+abs(a)*c3/(3*n0)
  def tail(index):
   T=(index*h).exp();ck(n0*T>3,'native_complete_Abel_domain')
   return coeff*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)
  ck(tail(J).overlaps(arb(errors[key])),'old_tail_reconstructed_with_mean')
  end=J
  while not tail(end)<arb('1e-290'):end+=1
  ck(tail(end)<arb('1e-290')<tail(end-1),'minimal_complete_new_tail_endpoint')
  ck(mean>0,'positive_mean_retained')
  subtotal=arb(0)
  for j in range(J+1,end+1):
   t=(j*h).exp()
   value=t**3/2*(jet.extract(ev[nb].flattened(t),a)-jet.extract(ev[ob].flattened(t),a))
   ck(value.is_finite() and value.rad()<arb('1e-500'),'native_independent_signed_node')
   rows.append({'stage':key,'old_bits':ob,'new_bits':nb,'j':j,'value':st(value)})
   ck(arb(rows[-1]['value']).contains(value),'outward_node_serialization')
   subtotal+=value
  correction=h*subtotal
  ck(abs(correction)+tail(end)<arb(errors[key]),'nested_signed_block_plus_complete_tail')
  parts[key]=st(correction);errors[key]=st(tail(end),180)
  stages[key]={'old_bits':ob,'new_bits':nb,'old_last_j':J,'new_last_j':end,'nodes':end-J,'tail':errors[key],'mean':st(mean,180)}
  print(json.dumps({'stage':key,'new_last_j':end,'nodes':end-J,'seconds':round(time.perf_counter()-start,2)}),flush=True)
 for k,v in old['error_components'].items():
  if k not in parts:ck(errors[k]==v,'untargeted_allowance_byte_exact')
 ck(len(errors)==15 and all(arb(v)>0 for v in errors.values()),'fifteen_positive_allowances')
 ck(len(rows)==len({(r['stage'],r['j']) for r in rows}),'no_reacquired_duplicate_nodes')
 correction=sum((arb(v) for v in parts.values()),arb(0))
 finite=arb(old['finite_grid'])+correction
 ck(finite.rad()>=arb(old['raw_finite_radius']),'inherited_raw_radius_preserved')
 analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
 complete=finite+arb(0,analytic.upper())
 ck(arb(old['complete_source']).contains(complete),'complete_source_nested')
 return {'original_input_sha256':FIXED,'old_source_sha256':sha(ROOT/'r638/refined_source.json'),
         'stages':stages,'selected_nodes':rows,'parts':parts,'correction':st(correction),
         'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),180),
         'error_components':errors,'analytic_radius':st(analytic,180),'complete_source':st(complete),
         'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius']}

def consume(src):
 ctx.prec=60000
 inp,sm,phy,native=[read(p) for p in ('r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json')]
 c=native['centers'][-1];q,q0=int(c['q']),int(c['qprev'])
 u0=int(Q(*map(int,c['r']))*q);u1=(u0*q0+1)//q
 ck(u1*q-u0*q0==1,'original_unimodular_chart')
 B,P=5*q+q0,5*u0+u1
 D4,P4=180*q+37*q0,180*u0+37*u1
 D5,P5=467*q+96*q0,467*u0+96*u1
 p,D=16885*u0+3471*u1,16885*q+3471*q0
 inv=11101*q+2282*q0;parent=Q(p,D)
 ck(P5*D4-P4*D5==1,'positive_chart_determinant')
 ck(p==35*P5+3*P4 and D==35*D5+3*D4,'parent_S35_over3_literal')
 ck(inv==23*D5+2*D4 and p*inv%D==1,'parent_modular_inverse')
 ck(parent==(u0+u1*Q(3471,16885))/(q+q0*Q(3471,16885)),'parent_native_3471_over16885')
 ck(len(str(D))==1460,'physical_denominator_1460_digits')
 ck(len(str(((1000*parent+1)/(2001*parent+2)).denominator))==4095,'original_H_denominator_4095_digits')
 phys=lambda r:(P5*r+P4)/(D5*r+D4)
 for i in range(1,24):
  for sign in (-1,1):
   eps=sign*Q(i,100000);s=Q(35,3)+eps;x=phys(s);d=D*D*(x-parent)
   ck(d==9*eps/(1+Q(3*D5,D)*eps),'exact_parent_displacement_both_orientations')
   ck(Q(inv,D)+1/d==Q(2,3)+1/(9*eps),'exact_parent_reciprocal_phase_both_orientations')
   ck((x-parent)*eps>0,'positive_physical_orientation')
 slo,shi=Q('11.52736364738718'),Q('11.90294261658792')
 for i in range(1,19):
  for j in range(i+1,21):
   r=slo+(shi-slo)*Q(i,22);s=slo+(shi-slo)*Q(j,22)
   gap=phys(s)-phys(r)
   ck(gap>0 and s-r==gap*(D5*r+D4)*(D5*s+D4),'literal_full_denominator_gap')
   N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
   ck(Q(1,2)<=N*gap<1,'literal_original_N')
   ck(1/(4*N*(s-r))==1/(4*N*gap*(D5*r+D4)*(D5*s+D4)),'same_N_final_tail')
 yc=Q(int(inp['y_num']),int(inp['y_den']));Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
 ck(sm['smooth_floor_places']==4037,'smooth_floor_4037_places')
 scale=arb(10)**4037
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
 source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
 def level(x):
  delta=ab(x-yc);distance=abs(delta)
  ck(-1<arb(sm['original_window_coordinate'])+Y*delta<1,'original_fixed_T0_window')
  transport=distance*(arb(31)/2-distance.log())
  return smooth-source+Y*delta+arb(0,green)+arb(0,transport.upper()),transport
 value,transport=level(parent)
 cc=1-(2*arb.pi()).log()+arb.const_euler();delta=5*arb(D)/Y
 Up=arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-cc-1
 Kp=-2*arb(D).log()+cc+arb(2).log()+delta+1
 window=Up+(2*arb(D)).log()-(Up+Kp).log()
 ck(delta<arb(1)/4 and Up+Kp>1,'complete_parent_straddle_domain')
 neglog=-(-value).log() if value<0 else None
 excluded=bool(value>0 or (neglog is not None and neglog<window))
 fa,_=level(Q(P,B));Q0=4*q+q0
 E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
 tlo=(-fa.upper()-2*E2)*arb(B)**2/Y;thi=(-fa.lower()+2*E2)*arb(B)**2/Y
 blo,bhi=ab(Q(q,B))+1/thi,ab(Q(q,B))+1/tlo
 vlo,vhi=1/(bhi-7),1/(blo-7);Wlo,Whi=1/(vhi-2),1/(vlo-2)
 Vlo,Vhi=1/(Whi-1),1/(Wlo-1);Rlo,Rhi=1/(Vhi-1),1/(Vlo-1)
 ck(0<tlo<thi and 7<blo<bhi<8 and 2<vlo<vhi<3 and 1<Wlo<Whi<2,'original_cells_retained')
 Slo,Shi=1/(Rhi-2),1/(Rlo-2)
 old=read('r639/twelve_integral_return.json')['new_S_band']
 ck(Slo>arb(old[0]) and Shi<arb(old[1]),'strictly_nested_actual_S_band')
 if value<0:ck(Slo>arb(35)/3,'negative_parent_selects_upper_actual_S_branch')
 if value>0:ck(Shi<arb(35)/3,'positive_parent_selects_lower_actual_S_branch')
 return {'parent_native_w':'3471/16885','parent_S':'35/3','physical_denominator_digits':1460,'original_H_denominator_digits':4095,
         'level_bounds':[st(value.lower(),180),st(value.upper(),180)],
         'sign':'positive' if value>0 else 'negative' if value<0 else 'unresolved',
         'parent_straddle_log_window_lower':st(window.lower(),180),
         'negative_log_inverse_upper':st(neglog.upper(),180) if neglog is not None else None,
         'parent_endpoint_and_straddle_conditionally_excluded':excluded,
         'native_t_band':[st(tlo.lower(),180),st(thi.upper(),180)],
         'V_band':[st(Vlo.lower(),180),st(Vhi.upper(),180)],'R_band':[st(Rlo.lower(),180),st(Rhi.upper(),180)],
         'S_band':[st(Slo.lower(),180),st(Shi.upper(),180)],
         'Green_allowance':st(green,180),'transport_allowance':st(transport,180),
         'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False}

def main():
 small();source=acquire();consumer=consume(source)
 out={'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in ('r501/flattened_laplace.py','r632/review/independent_source.py','r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r638/refined_source.json')},'source':source,'consumer':consumer,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),'review_derived_and_written_before_owner_read':True}
 (HERE/'independent_early_right.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({'consumer':consumer,'total_assertions':out['total_assertions']},indent=2),flush=True)
if __name__=='__main__':main()
