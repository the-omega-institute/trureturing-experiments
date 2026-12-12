"""Finite rational diagnostics for the original-prefix right envelope.

This checks small exact sequences only; it does not prove the actual huge prefix supplier.
"""
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
ctx.prec=512
C=Counter()
def ck(v,k):
 assert v,k
 C[k]+=1
def aa(q):
 q=Q(q);return arb(q.numerator)/q.denominator
HERE=Path(__file__).resolve().parent
for den in range(1,10):
 for num in range(den):
  alpha=Q(num,den);S=alpha.denominator;mu=Q(1,6*S*S)
  for K,L in [(0,1),(1,2),(2,3),(1,7),(3,12),(7,16)]:
   b=[Q(0)];c=[Q(0)]
   X=[Q(0)];Z=[Q(0)]
   for n in range(1,L+1):
    u=(n*alpha)%1
    b.append(u*u-u+Q(1,6));c.append(u*(u-Q(1,2))*(u-1))
    X.append(X[-1]+b[-1]-mu);Z.append(Z[-1]+c[-1])
   C2=max(map(abs,X));C3=max(map(abs,Z));n0=K+1
   for aq in [Q(-3,4),Q(0),Q(4,5)]:
    D=C2+mu*(L-K)/2+abs(aq)*C3/(3*n0)
    for s in [Q(31,10),Q(4),Q(7),Q(12)]:
     t=aa(s/n0)
     g=[arb(n)*(-n*t).exp()for n in range(L+1)]
     u=[(-n*t).exp()for n in range(L+1)]
     direct=sum((aa(b[n]-mu)*g[n]for n in range(n0,L+1)),arb(0))
     abel=aa(X[L])*g[L]-aa(X[K])*g[n0]+sum((aa(X[n])*(g[n]-g[n+1])for n in range(n0,L)),arb(0))
     ck(direct.overlaps(abel),'original_prefix_Abel_identity_with_both_endpoints')
     centered_bound=2*aa(C2)*g[n0]
     if C2==0:ck(direct.contains(0),'zero_centered_prefix_case')
     else:ck(abs(direct)<centered_bound or (L==n0 and abs(b[n0]-mu)==2*C2 and abs(direct).overlaps(centered_bound)),'centered_interval_bound')
     zsum=sum((aa(c[n])*u[n]for n in range(n0,L+1)),arb(0))
     if C3==0:ck(zsum.contains(0),'zero_B3_prefix_case')
     else:ck(abs(zsum)<2*aa(C3)*u[n0] or (L==n0 and abs(c[n0])==2*C3 and abs(zsum).overlaps(2*aa(C3)*u[n0])),'B3_interval_bound')
     value=t**3/2*sum(((arb(n)*aa(b[n])-aa(aq*c[n]/3))*u[n]for n in range(n0,L+1)),arb(0))
     env=aa(D)*n0*t**3*u[n0]
     ck(abs(value)<env or (abs(value).overlaps(env) and abs(Q(n0)*b[n0]-aq*c[n0]/3)/2==D*n0 and L==n0),'complete_unshifted_prefix_right_envelope')
out={'scope':'finite exact rational-prefix right-envelope diagnostics only','program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'checks':dict(C),'total_checks':sum(C.values()),'universal_actual_prefix_validity_verified':False,'Lean_acceptance_claimed':False}
(HERE/'original_prefix_right_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
