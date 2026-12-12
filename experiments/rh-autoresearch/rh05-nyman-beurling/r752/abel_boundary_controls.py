"""Exact generic original-prefix tail identities, extremizers and boundary controls."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from collections import Counter
import hashlib, json, sys
assert sys.version_info >= (3,12)
C=Counter()
def ck(p,k):
    assert p,k
    C[k]+=1
def weight(n,p):return Q(1,n**p)
def diff(n,p):return weight(n,p)-weight(n+1,p)

for K in range(1,5):
 for B in range(K+1,K+5):
  J=B+3
  for p in [1,2,3,4]:
   # A constant eventual prefix has an exactly finite increment tail.
   for initial in [-Q(1,2),Q(0),Q(1,2)]:
    for pattern in product([-1,0,1],repeat=4):
     pref={n:initial for n in range(K+1)}
     for n in range(K+1,J+1):pref[n]=Q(pattern[(n-K-1)%4])*(1 if n<=B else 2)
     tail=sum(((pref[n]-pref[n-1])*weight(n,p) for n in range(K+1,J+1)),Q(0))
     # All later increments vanish, but the variation representation keeps the
     # complete infinite continuation pref[J]*weight(J+1,p).
     variation=sum((pref[n]*diff(n,p) for n in range(K+1,J+1)),Q(0))
     variation+=pref[J]*weight(J+1,p)
     ck(tail==-pref[K]*weight(K+1,p)+variation,'complete_original_prefix_identity')
     ck(abs(variation)<=weight(K+1,p)-weight(B+1,p)+2*weight(B+1,p),
        'split_original_prefix_bound')
     finite=sum(((pref[n]-pref[n-1])*weight(n,p) for n in range(K+1,B+1)),Q(0))
     finite_rhs=pref[B]*weight(B,p)-pref[K]*weight(K+1,p)
     finite_rhs+=sum((pref[n]*diff(n,p) for n in range(K+1,B)),Q(0))
     ck(finite==finite_rhs,'both_finite_Abel_endpoints')
     continuation=sum(((pref[n]-pref[n-1])*weight(n,p) for n in range(B+1,J+1)),Q(0))
     cont_rhs=-pref[B]*weight(B+1,p)
     cont_rhs+=sum((pref[n]*diff(n,p) for n in range(B+1,J+1)),Q(0))+pref[J]*weight(J+1,p)
     ck(continuation==cont_rhs and tail==finite+continuation,
        'complete_global_continuation_keeps_original_B_endpoint')
   for sign in [-1,1]:
    # Arbitrary-prefix extremizer: P=C until B and P=g after B.
    original=Q(1,3);small,globalcap=Q(1),Q(2)
    actual=(sign*small-original)*weight(K+1,p)
    actual+=(sign*globalcap-sign*small)*weight(B+1,p)
    cap=small*(weight(K+1,p)-weight(B+1,p))+globalcap*weight(B+1,p)
    ck(actual+original*weight(K+1,p)==sign*cap,'sharp_arbitrary_prefix_extremizers')
   # Omission of the second boundary in a shifted variation identity is false.
   fake=-weight(K+1,p)+sum((diff(n,p) for n in range(K+1,B+1)),Q(0))
   ck(fake==-weight(B+1,p)!=0,'constant_prefix_detects_dropped_B_boundary')
   ck((weight(K+1,p)-weight(B+1,p))+2*weight(B+1,p)
      ==weight(K+1,p)+(2-1)*weight(B+1,p),
      'g_minus_C_is_algebra_not_prefix_difference_bound')

out={'scope':'exact finite controls of generic complete Abel identities; no universal Lean proof',
     'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
     'checks':dict(C),'total_checks':sum(C.values()),'Lean_acceptance_claimed':False}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
