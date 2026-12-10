"""Unacquired tail-budget alternatives for the unchanged original source.

No finite correction, digit or physical sign follows from these budgets.
"""
from __future__ import annotations
from pathlib import Path
from fractions import Fraction as Q
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):
 s=importlib.util.spec_from_file_location('r593_budget_discrepancy',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def st(x):return x.str(140,more=True)
def main():
 ctx.prec=1536;inp=read(ROOT/'r519/input.json');A,S=int(inp['A']),int(inp['S'])
 a=ab(Q(int(inp['a_num']),int(inp['a_den'])));legacy=load(ROOT/'r590/review/independent_checks.py')
 current=read(HERE/'independent_acquisition.json');er={k:arb(v) for k,v in current['error_components'].items()}
 k2,k3=legacy.discrepancy(A,S,2**424);mu=arb(1)/(6*arb(S)**2)
 def left(j):
  t=(-arb(j)/90).exp();return mu*t/2+ab(k2)*t*t/(2*arb(1).exp())+abs(a)*ab(k3)*t**3/18
 def omitted(oldbits,newbits,j):
  c2,c3=legacy.discrepancy(A,S,2**newbits);n0=arb(2**oldbits+1);t=(arb(j)/90).exp()
  assert n0*t>3
  return (ab(c2)+abs(a)*ab(c3)/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 target=arb('1e-257');plans=[];p=dict(er);assertions=0
 for key,oldbits,newbits,split in (
  ('omitted_r588_cutoff_increment',400,408,-24626),
  ('omitted_new_cutoff_increment',408,416,-25160)):
  c2,c3=legacy.discrepancy(A,S,2**newbits);n0=arb(2**oldbits+1)
  def envelope(j):
   t=(arb(j)/90).exp();assert n0*t>3
   return (ab(c2)+abs(a)*ab(c3)/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
  prev=envelope(split);assert prev>target;assertions+=1
  for count in range(1,101):
   value=envelope(split+count)
   assert value<prev;assertions+=1
   if value<target:break
   prev=value
  else:raise AssertionError('no bounded threshold crossing')
  assert prev>=target and value<target;assertions+=2
  p[key]=value
  plans.append({'component':key,'old_K_bits':oldbits,'new_K_bits':newbits,
   'old_split':split,'first_new_difference_index':split+1,'last_new_difference_index':split+count,
   'minimal_node_count_for_this_bound':count,'target_strict_upper':'1e-257',
   'previous_index':split+count-1,'previous_omission':st(prev),'prospective_omission':st(value)})
 for key in er:
  if key not in ('omitted_r588_cutoff_increment','omitted_new_cutoff_increment'):
   assert p[key] is er[key];assertions+=1
 total=sum((v.upper() for v in p.values()),arb(0))
 out={'scope':'prospective unacquired budget only; not finite correction, sign, digit, or root exclusion',
  'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
  'current_independent_acquisition_sha256':sha(HERE/'independent_acquisition.json'),
  'unchanged_parameters':{'K_bits':424,'B_bits':440,'left':26300,'right':580,'h':'1/90'},
  'plans':plans,'prospective_error_components':{k:st(v) for k,v in p.items()},
  'prospective_analytic_radius':st(total),'ratio_current_to_prospective':st(arb(current['analytic_radius'])/total),
  'all_other_debits_preserved':True,'finite_nodes_acquired':0,'assertions':assertions,
  'minimality_scope':'minimal extension for the stated strict Abel error bound, not necessary acquisition cost'}
 (HERE/'prospective_budget.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
