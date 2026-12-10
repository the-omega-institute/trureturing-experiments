"""Exact controls for the inverse-numerator BBLS77 physical source dictionary.

The infinite functional equation is a cited paper theorem, not proved by these
finite controls. No full physical Green reconstruction or Lean is claimed.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def ck(v,k):assert v,k;COUNT[k]+=1
def main():
 ctx.prec=512
 for b in list(range(1,17))+[1000]:
  d=2*b+1;inv=d-2
  ck((b*inv)%d==1,'actual_dual_numerator_is_inverse')
  for x in (Q(1,10),Q(1),Q(17,3),Q(10**30)):
   D=d*x+2;t=1/(d*D);U=x+Q(2,d)
   ck((b*x+1)/(d*x+2)-Q(b,d)==t,'literal_rational_argument_increment')
   ck(1/(d*d*t)==U and Q(inv,d)+U==x+1,'full_source_phase_is_original_x_mod_one')
   ck(D**3*(d*t)**3==1,'physical_terminal_coefficient_is_one')
   # u=1/(d^2*v), |du/dv|=1/(d^2*v^2).
   v=2*U;u=1/(d*d*v);jac=1/(d*d*v*v)
   ck(2*d**3*D**3*u*(3*u-t)*jac==6*U**3/v**4-2*U**2/v**3,'signed_reciprocal_weight_exact')
   # For a constant source k, -k+6U^3*k/(3U^3)-2U^2*k/(2U^2)=0.
   ck(-Q(1)+6*U**3/(3*U**3)-2*U**2/(2*U**2)==0,'dual_baseline_constant_cancels')
 # The signed kernel changes sign at u=t/3; its absolute integral is29t^3/54.
 for t in [Q(1),Q(1,17),Q(1,10)]:
  split=t/3;primitive=lambda u:u**3-t*u*u/2
  val=primitive(t)-2*primitive(split)
  ck(val==Q(29,54)*t**3,'absolute_kernel_integral')
 ck(Q(1)+2*Q(29,54)==Q(56,27),'complete_terminal_plus_integral_budget')
 bound=7*arb.pi()**2/81
 ck(0<bound<1,'physical_uniform_remainder_constant_below_one')
 inp=json.loads((ROOT/'r519/input.json').read_text());x=Q(int(inp['y_num']),int(inp['y_den']));b=1000;d=2001;t=1/(d*(d*x+2))
 ck(Q(d-2,d)+1/(d*d*t)-x==1,'literal_huge_anchor_same_source_phase')
 out={'scope':'exact finite dictionary controls for cited BBLS77; no infinite theorem or Lean verification','program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'source':'https://arxiv.org/pdf/math/0306251v1','source_sha256':'4c786619a6d2a81b1de6808f489a8a4f8c85de42d4a50d5c20f58f4a518fd9f9','source_locator':'printed p35 Proposition77, overbar p is the modular inverse','dual_phase':'bar_b=d-2; bar_b/d+1/(d^2*t)=x+1','terminal_coefficient':'D^3*(d*t)^3=1','Delta_uniform_difference_bound':'M=zeta(2)/4=pi^2/24','absolute_kernel_integral':'29*t^3/54','unscaled_remainder_bound':'abs(R_Delta)<=7*pi^2*d^3*t^3/81','physical_remainder_bound':bound.str(100,more=True),'exact_source_transport':'-D^3*R_Delta=-Phi(x)+6*U^3*integral_x^infty Phi(s)/(s+2/d)^4 ds-2*U^2*integral_x^infty Phi(s)/(s+2/d)^3 ds, U=x+2/d','complete_Green_transport_proved':False,'root_existence_claimed':False,'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'source_dictionary_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
