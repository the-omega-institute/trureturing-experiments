"""Small literal controls for complete finite-source increment envelopes.

Checks support, but do not replace, the uniform Abel and strip proofs.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from importlib.util import module_from_spec,spec_from_file_location
import json,hashlib,math,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
 assert v,k
 COUNT[k]+=1
def ab(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def b(k,A,S,order):
 x=Q((k*A)%S,S)
 return x*x-x+Q(1,6) if order==2 else x**3-Q(3,2)*x*x+x/2

def main():
 ctx.prec=1024
 spec=spec_from_file_location('ind657_controls_budget',ROOT/'r563/denominator_discrepancy.py')
 m=module_from_spec(spec);spec.loader.exec_module(m)
 for S in range(5,17):
  for A in (1,S-1):
   mu=arb(1)/(6*S*S);phase=Q(A,S)
   ko,kn=max(1,S//4),S-1;n0=arb(ko+1)
   old,new=m.budget(phase,ko),m.budget(phase,kn)
   c2o,c3o,c2n,c3n=map(ab,(old['C2'],old['C3'],new['C2'],new['C3']))
   for aq in (Q(-1),Q(-1,7)):
    aa=ab(aq);h=arb(1)/3
    coeff=c2n+mu*(kn-ko)/2+abs(aa)*c3n/(3*n0)
    def f(K,T):
     return T**3/2*sum(((-k*T).exp()*(k*ab(b(k,A,S,2))-aa*ab(b(k,A,S,3))/3) for k in range(1,K+1)),arb(0))
    total_left=total_right=arb(0)
    for j in range(-60,20):
     T=(j*h).exp();v=T**3/2*sum(((-k*T).exp()*(k*ab(b(k,A,S,2))-aa*ab(b(k,A,S,3))/3) for k in range(ko+1,kn+1)),arb(0))
     ck(v.overlaps(f(kn,T)-f(ko,T)),'literal_difference_matches_interval_sum')
     envelope=mu*T+(c2o+c2n)*T*T/arb(1).exp()+abs(aa)*(c3o+c3n)*T**3/6
     ck(abs(v)<envelope,'literal_difference_left_pointwise_envelope')
     if j<-3:total_left+=h*abs(v)
     if j>7:
      ck(n0*T>3,'right_decreasing_domain')
      ck(abs(v)<coeff*n0*T**3*(-n0*T).exp(),'literal_complete_right_pointwise_envelope')
      total_right+=h*abs(v)
    T=(-3*h).exp()
    left=mu*T+(c2o+c2n)*T*T/(2*arb(1).exp())+abs(aa)*(c3o+c3n)*T**3/18
    ck(total_left<left,'strictly_omitted_left_grid_subset')
    T=(7*h).exp()
    right=coeff*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)
    ck(total_right<right,'strictly_following_right_grid_subset')
    exact_increment=sum((b(k,A,S,2)/k**2-aq*b(k,A,S,3)/(3*k**3) for k in range(ko+1,kn+1)),Q(0))
    # Integral_R exp(3v)*exp(-n exp(v))/2 dv = 1/n^3.
    laplace=sum(((k*b(k,A,S,2)-aq*b(k,A,S,3)/3)/k**3 for k in range(ko+1,kn+1)),Q(0))
    ck(exact_increment==laplace,'exact_literal_integrated_increment_identity')
 out={'scope':'small finite supporting controls; no uniform or physical verification claim',
 'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'independent_tail_controls.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
