"""Next literal K488 first-odd coset, without acquiring its signed nodes."""
from pathlib import Path
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from collections import Counter
import json,hashlib,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
C=Counter()
def ck(v,k):
 assert v,k
 C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def st(x):return x.str(180,more=True)
def main():
 ctx.prec=4096
 inp,src,par=read('r519/input.json'),read('r657/refined_source.json'),read('r657/fixed_parent_level.json')
 ck(par['source_sha256']==sha(HERE/'refined_source.json'),'same_complete_parent_source')
 phase=Q(int(inp['A']),int(inp['S']));aq=Q(int(inp['a_num']),int(inp['a_den']))
 s=spec_from_file_location('r657_proposal_prefix',ROOT/'r563/denominator_discrepancy.py');m=module_from_spec(s);s.loader.exec_module(m)
 b=m.budget(phase,2**488);c2,c3=ab(b['C2']),ab(b['C3']);mu=1/(6*arb(phase.denominator)**2)
 def tail(j):
  t=(arb(j)/360).exp()
  return (mu*t/2+c2*t*t/(2*arb(1).exp())+abs(ab(aq))*c3*t**3/18)/4
 first_old=-121342
 ck(arb(src['error_components']['odd_left']).contains(tail(first_old)),'actual_K488_first_odd_coset_boundary')
 threshold=arb(par['single_radius_separation_threshold'])
 ck(threshold>0 and par['parent_level_contains_zero'],'actual_unseparated_parent')
 for k,v in src['error_components'].items():
  if k!='odd_left':ck(arb(v)<threshold,'every_other_individual_analytic_debit_too_small_for_scalar_refinement')
 ck(arb(src['finite_grid']).rad()<threshold,'even_entire_finite_radius_is_individually_too_small')
 target=arb('1e-296');first=first_old
 while not tail(first)<target:first-=4
 ck(first%4==2 and tail(first)<target<tail(first+4),'minimal_complete_left_coset_endpoint_at_target')
 ck(arb(src['error_components']['odd_left'])-tail(first)>threshold,'proposed_single_coset_can_cross_best_case_threshold')
 ck(2*Q(1)*Q(4)>1,'counterexample_to_extra_exponential_mean_bound')
 unchanged={k:v for k,v in src['error_components'].items() if k!='odd_left'}
 out={'scope':'proposal only; no proposed signed node acquired or separation claimed',
 'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
 'parent_sha256':sha(HERE/'fixed_parent_level.json'),'prefix_program_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
 'old_first_j':first_old,'first_j':first,'last_j':first_old-4,'j_step':4,'nodes':(first_old-first)//4,
 'coordinate_spacing':'1/360','weight':'1/360','coset':'j congruent 2 mod 4','actual_integrand_K_bits':488,
 'new_source_K_bits_retained':496,'new_source_B_bits_retained':512,'replace_only':'odd_left',
 'single_radius_separation_threshold':st(threshold),'old_coset_debit':src['error_components']['odd_left'],
 'complete_remaining_coset_tail':st(tail(first)),'previous_complete_coset_tail':st(tail(first+4)),
 'maximum_refinement_radius':st(arb(src['error_components']['odd_left'])-tail(first)),
 'unchanged_other_nineteen_strings':unchanged,'actual_finite_radius_retained':src['raw_finite_radius'],
 'both_original_equations_retained':True,'literal_N_changed':False,'acquisition_done':False,
 'parent_separation_proved':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
 'assertions':dict(C),'total_assertions':sum(C.values())}
 (HERE/'next_coset_proposal.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('first_j','last_j','j_step','nodes','single_radius_separation_threshold','complete_remaining_coset_tail','maximum_refinement_radius','total_assertions')},indent=2))
if __name__=='__main__':main()
