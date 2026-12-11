"""Exact proposed acquisition endpoints; crossing a radius threshold is not separation."""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROUND=HERE.parent;ROOT=ROUND.parent
C=Counter()
def ck(v,k):assert v,k;C[k]+=1
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(x):return x.str(180,more=True)
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def load(p):
 sp=spec_from_file_location('next653_prefix',p);m=module_from_spec(sp);sp.loader.exec_module(m);return m

def main():
 ctx.prec=8000
 src=read(ROUND/'refined_source.json');lev=read(ROUND/'fixed_parent_level.json');inp=read(ROOT/'r519/input.json')
 pref=load(ROOT/'r632/review/independent_source.py');phase=Q(int(inp['A']),int(inp['S']));aa=ab(Q(int(inp['a_num']),int(inp['a_den'])))
 mu=arb(1)/(6*arb(phase.denominator)**2)
 threshold=arb(lev['single_radius_separation_threshold'])
 stages=[('omitted_r608_cutoff_increment',456,464,-28093),('omitted_r632_cutoff_increment',472,480,-29146),('omitted_r593_cutoff_increment',416,424,-25530),('omitted_r602_cutoff_increment',432,440,-26549)]
 hist=[]
 for key,ob,nb,last in stages:
  c2,c3=map(ab,pref.budget(phase,2**nb));n0=arb(2**ob+1)
  coef=c2+mu*(2**nb-2**ob)/2+abs(aa)*c3/(3*n0)
  def tail(j):
   t=(arb(j)/90).exp();ck(n0*t>3,'historical_decreasing_domain')
   return coef*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)/4
  ck(tail(last).overlaps(arb(src['error_components'][key])),'literal_historical_old_endpoint_reconstructed')
  end=last
  while tail(end)>arb('1e-295'):end+=1
  ck(tail(end)<arb('1e-295')<tail(end-1),'minimal_historical_endpoint')
  hist.append({'debit':key,'old_bits':ob,'new_bits':nb,'first_j':last+1,'last_j':end,'nodes':end-last,'coordinate':'j/90','weight':'1/360','complete_residual':st(tail(end))})
 c2,c3=map(ab,pref.budget(phase,2**488))
 def L(j,divisor):
  t=(arb(j)/360).exp()
  return (mu*t/2+c2*t*t/(2*arb(1).exp())+abs(aa)*c3*t**3/18)/divisor
 left=[]
 for key,oldfirst,step,divisor in [('left',-121344,4,4),('second_odd_left',-121343,2,2)]:
  ck(L(oldfirst,divisor).overlaps(arb(src['error_components'][key])),'literal_fullK_left_old_endpoint_reconstructed')
  first=oldfirst
  while L(first,divisor)>arb('6e-294'):first-=step
  ck(L(first,divisor)<arb('6e-294')<L(first+step,divisor),'minimal_fullK_left_endpoint')
  js=list(range(first,oldfirst,step))
  ck(js[-1]+step==oldfirst and len(js)==(oldfirst-first)//step,'fullK_new_bank_exact_old_boundary_adjacency')
  ck(all(j%step==oldfirst%step and j<oldfirst for j in js),'fullK_new_nodes_exact_omitted_coset')
  for k in range(1,51):
   j=first-step*k
   ck(j+step<=first and Q(j+step,360)-Q(j,360)==Q(step,360),'fullK_unacquired_strict_endpoint_following_intervals')
  left.append({'debit':key,'K_bits':488,'first_j':first,'last_j':oldfirst-step,'j_step':step,'nodes':(oldfirst-first)//step,'coordinate':'j/360','weight':'1/360','complete_residual':st(L(first,divisor))})
 selected=[x['debit'] for x in hist+left]
 oldsum=sum((arb(src['error_components'][k]).upper() for k in selected),arb(0))
 newsum=sum((arb(x['complete_residual']).upper() for x in hist+left),arb(0))
 reduction=oldsum-newsum
 ck(reduction>threshold+arb('5e-294'),'selected_complete_bank_crosses_bestcase_threshold_with_explicit_margin')
 historical=sum((arb(v).upper() for k,v in src['error_components'].items() if k.startswith('omitted')),arb(0))
 ck(historical<threshold,'all_historical_only_refinements_insufficient')
 ck('source' not in selected,'no_global_source_refresh')
 ranked=sorted(((arb(v).upper(),k) for k,v in src['error_components'].items()),reverse=True)
 top3=sum((v for v,k in ranked[:3]),arb(0));top4=sum((v for v,k in ranked[:4]),arb(0))
 ck(top3<threshold<top4,'any_three_analytic_components_insufficient_four_cross_bestcase')
 allnodes=[(x['debit'],j) for x in hist+left for j in range(x['first_j'],x['last_j']+1,x.get('j_step',1))]
 ck(len(allnodes)==384==len(set(allnodes)),'exact_384_distinct_unacquired_proposed_nodes')
 out={'scope':'conditional complete acquisition proposal; no actual new nodes acquired','program_sha256':sha(Path(__file__)),'source_sha256':sha(ROUND/'refined_source.json'),'level_sha256':sha(ROUND/'fixed_parent_level.json'),'dependency_sha256':{'r632/review/independent_source.py':sha(ROOT/'r632/review/independent_source.py'),'r519/input.json':sha(ROOT/'r519/input.json')},'historical_banks':hist,'fullK_left_cosets':left,'total_new_nodes':sum(x['nodes'] for x in hist+left),'selected_old_radius':st(oldsum),'selected_remaining_radius':st(newsum),'complete_radius_reduction_lower':st(reduction.lower()),'bestcase_threshold':st(threshold),'bestcase_excess_lower':st((reduction-threshold).lower()),'historical_only_obstruction_margin':st((threshold-historical).lower()),'top_three_analytic_obstruction_margin':st((threshold-top3).lower()),'top_four_analytic_threshold_excess':st((top4-threshold).lower()),'other_fourteen_error_strings_unchanged':True,'source_tail_unchanged':True,'inherited_finite_radius_kept':True,'actual_signed_separation_guaranteed':False,'assertions':dict(C),'total_assertions':sum(C.values())}
 (HERE/'refinement_obstruction.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
