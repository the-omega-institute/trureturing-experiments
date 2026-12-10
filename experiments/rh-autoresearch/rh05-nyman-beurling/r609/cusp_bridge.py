"""Exact arithmetic controls for the rational physical cusp correspondence.

Python>=3.12; standard library. The analytic cusp is Balazard--Martin,
arXiv:1305.4395v1 Proposition24 Eq(58) and Eq(73), not proved by finite tests.
"""
from collections import Counter
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
import hashlib,json,sys
assert sys.version_info >= (3,12)
HERE=Path(__file__).resolve().parent;COUNT=Counter()
def ck(x,k):assert x,k;COUNT[k]+=1
def main():
 for a in range(1,51):
  for b in range(1,51):
   if gcd(a,b)!=1:continue
   x=Q(a,b);n=1000*x+1;d=2001*x+2;p=1000*a+b;q=2001*a+2*b
   ck(2001*p-1000*q==b and 2*p-q==-a,'unimodular_reduction_identities')
   ck(gcd(p,q)==1 and n/d==Q(p,q),'literal_reduced_Mobius_image')
   # P/sqrt(w)=2*n*d^2, |w'|=1/d^2, cusp_A=1/(2p).
   coefficient=(2*n*d*d)*Q(1,2*p)/(d*d)
   ck(coefficient==Q(1,b)>0,'physical_cusp_coefficient_is_inverse_physical_denominator')
   for h in (Q(1,10**6),Q(-1,10**6)):
    wnew=(1000*(x+h)+1)/(2001*(x+h)+2)
    ck(wnew-n/d==-h/(d*(d+2001*h)),'exact_physical_argument_increment')
 # The common-envelope-only inference admits arbitrarily short zero segments.
 # For x>=y=1/4, m(x)>=m(1/4)>31/8; Y*delta<=1/8 suffices.
 for Y in (Q(1),Q(10**6),Q(10**12),Q(10**30)):
  y=Q(1,4);delta=Q(1,8)/Y;z=y+delta;Fa=-Y*y
  def E(x):return -Y*min(max(x-y,0),delta)
  def F(x):return Fa+Y*x+E(x)
  ck(y<z<1 and Y*delta<=Q(1,8)<Q(31,8),'pointwise_envelope_margin')
  for j in range(17):
   x=y+delta*Q(j,16)
   ck(F(x)==0 and abs(E(x))<=Q(1,8),'same_anchor_multiple_roots_with_small_error')
  ck((E(y)-E(z))/(z-y)==Y,'same_source_signed_quotient_equality')
 out={'scope':'exact finite correspondence controls, analytic source theorem cited; no Lean',
  'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
  'source':'https://arxiv.org/html/1305.4395v1','locators':['Proposition24 Eq(58)','Eq(73)'],
  'physical_cusp':'F(a/b+h)-F(a/b)=-(1/b)*abs(h)*log(abs(h))+O_(a,b)(abs(h))',
  'rational_cusp_analytic_proof_by_finite_tests_claimed':False,
  'interval_wide_monotonicity_refuted_from_cited_analytic_cusp':True,
  'original_pair_exclusion_claimed':False,'root_existence_claimed':False,
  'Lean_verification_claimed':False,'verified_metric_delta':0,
  'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'cusp_bridge.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
