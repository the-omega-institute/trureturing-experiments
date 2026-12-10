"""Independent future-cutoff error forecast; no future source nodes.

All infinite analytic and physical suppliers remain conditional.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info >=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,k):assert x,k;COUNT[k]+=1
def b(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(x):return x.str(180,more=True)
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m

def main():
 ctx.prec=2048
 source=read(HERE/'independent_source.json');inp=read(ROOT/'r519/input.json')
 ck(source['program_sha256']==sha(HERE/'independent_acquisition.py'),'source_producer_identity')
 ck(source['input_sha256']==sha(ROOT/'r519/input.json'),'literal_input_identity')
 ck(not source['owner_r604_read'],'blind_source')
 dp=load('r604_independent_forecast_discrepancy',ROOT/'r590/review/independent_checks.py')
 A,S=int(inp['A']),int(inp['S']);aa=b(Q(int(inp['a_num']),int(inp['a_den'])))
 mu=arb(1)/(6*arb(S)**2)
 bound={n:dp.discrepancy(A,S,2**n) for n in (408,416,424,432,440,448,456,464)}
 glob=dp.discrepancy(A,S,S-1)
 def frequency(kbits,bbits):
  K=arb(2**kbits);B=arb(2**bbits);C2,C3=bound[bbits];G2,G3=glob
  return mu/K+b(C2)/(K+1)**2+b(G2)/(B+1)**2+abs(aa)/3*(b(C3)/(K+1)**3+b(G3)/(B+1)**3)
 def left(kbits,M):
  t=(-arb(M)/90).exp();C2,C3=bound[kbits]
  return mu*t/2+b(C2)*t**2/(2*arb(1).exp())+abs(aa)*b(C3)*t**3/18
 n0=arb(2**440+1);C2,C3=bound[448]
 def omitted(J):
  t=(arb(J)/90).exp()
  ck(n0*t>3,'future_finite_Abel_terminal_monotone_domain')
  return (b(C2)+abs(aa)*b(C3)/(3*n0))*(-n0*t).exp()*(t**2+2*t/n0+2/n0**2)
 err={k:arb(v) for k,v in source['error_components'].items()}
 ck(frequency(440,456).overlaps(err['source']),'current_frequency_reproduced')
 ck(left(440,27458).overlaps(err['left']),'current_left_reproduced')
 J=-27458
 while not n0*(arb(J)/90).exp()>3:J+=1
 first_monotone=J
 while not omitted(J)<arb('1e-270'):J+=1
 ck(omitted(J)<arb('1e-270')<omitted(J-1),'first_recovery_endpoint')
 future=dict(source['error_components']);future['left']=st(left(448,27858));future['source']=st(frequency(448,464));future['omitted_r605_cutoff_increment']=st(omitted(J))
 for k,v in source['error_components'].items():
  if k not in ('left','source'):ck(future[k]==v,'all_eight_untargeted_strings_preserved')
 ck(len(future)==11,'all_eleven_prospective_debits_present')
 analytic=sum((arb(v).upper() for v in future.values()),arb(0))
 retainedfinite=arb(source['finite_grid']).rad();combined=analytic+retainedfinite+2*arb('1e-300')
 historical=sum((v.upper() for k,v in err.items() if k.startswith('omitted_')),arb(0))
 ck(historical>analytic*arb('0.99'),'historical_omissions_dominate_prospective_analytic_radius')
 combined_components=dict(future);recoveries=[]
 for obits,nbits,oldJ,key in [
  (400,408,-24570,'omitted_r588_cutoff_increment'),
  (408,416,-25085,'omitted_new_cutoff_increment'),
  (416,424,-25604,'omitted_r593_cutoff_increment'),
  (424,432,-26128,'omitted_r596_cutoff_increment'),
  (432,440,-26654,'omitted_r602_cutoff_increment')]:
  nold=arb(2**obits+1);H2,H3=bound[nbits]
  def historical_tail(j):
   t=(arb(j)/90).exp();ck(nold*t>3,'historical_recovery_Abel_monotone_domain')
   return (b(H2)+abs(aa)*b(H3)/(3*nold))*(-nold*t).exp()*(t*t+2*t/nold+2/nold**2)
  ck(historical_tail(oldJ).overlaps(err[key]),'historical_old_endpoint_reproduced')
  endpoint=oldJ
  while not historical_tail(endpoint)<arb('1e-271'):endpoint+=1
  ck(historical_tail(endpoint)<arb('1e-271')<historical_tail(endpoint-1),'minimal_historical_recovery_endpoint')
  tail=historical_tail(endpoint);combined_components[key]=st(tail)
  recoveries.append({'key':key,'old_K_bits':obits,'new_K_bits':nbits,'old_endpoint':oldJ,
                    'first':oldJ+1,'last':endpoint,'nodes':endpoint-oldJ,'tail':st(tail)})
 for key in ('omitted_increment','right','discretization'):
  ck(combined_components[key]==source['error_components'][key],'combined_untargeted_debit_string_preserved')
 combined_analytic=sum((arb(v).upper() for v in combined_components.values()),arb(0))
 combined_complete=combined_analytic+retainedfinite+7*arb('1e-300')
 combined_case={'new_left':{'first':-27858,'last':-27459,'nodes':400},
   'new_cutoff':{'first':-27458,'last':J,'nodes':J+27459},'historical_recoveries':recoveries,
   'total_prospective_nodes':400+J+27459+sum(x['nodes'] for x in recoveries),
   'error_components':combined_components,'prospective_analytic_radius':st(combined_analytic),
   'prospective_retained_finite_radius':st(retainedfinite),
   'new_arithmetic_targets':'seven weighted components each <=1e-300',
   'prospective_complete_radius_before_final_serialization':st(combined_complete),
   'future_node_evaluated':False,'future_child_sign_claimed':False}
 out={'scope':'independent prospective same-phase K448 B464 forecast; no future source node or sign',
      'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),
      'input_sha256':sha(ROOT/'r519/input.json'),'discrepancy_program_sha256':sha(ROOT/'r590/review/independent_checks.py'),
      'old_K_bits':440,'K_bits':448,'B_bits':464,'h':'1/90','right':580,'strip_half_width':'3*pi/8',
      'new_left':{'first':-27858,'last':-27459,'nodes':400,'tail':st(left(448,27858))},
      'new_cutoff':{'first':-27458,'last':J,'nodes':J+27459,'tail':st(omitted(J)),'first_monotone_index':first_monotone},
      'total_prospective_nodes':400+J+27459,'frequency_bound':st(frequency(448,464)),
      'error_components':future,'prospective_analytic_radius':st(analytic),
      'prospective_retained_finite_radius':st(retainedfinite),'new_arithmetic_targets':'two weighted components each <=1e-300',
      'prospective_complete_radius_before_final_serialization':st(combined),
      'retained_historical_omission_sum':st(historical),'historical_fraction_of_prospective_analytic':st(historical/analytic),
      'combined_historical_recovery':combined_case,'owner_r604_read':False,'future_node_evaluated':False,'future_child_sign_claimed':False,
      'root_existence_claimed':False,'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,
      'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'forecast_audit.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('error_components','combined_historical_recovery')},indent=2))
 print(json.dumps({k:v for k,v in combined_case.items() if k!='error_components'},indent=2))
if __name__=='__main__':main()
