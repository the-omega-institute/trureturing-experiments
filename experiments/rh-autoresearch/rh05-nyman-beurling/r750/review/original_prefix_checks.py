"""Exact finite indexing checks of the original-prefix Abel interfaces.

These are regression diagnostics, not proof of the infinite physical suppliers.
"""
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from pathlib import Path
import hashlib,json,sys
assert sys.version_info>=(3,12)
C=Counter()
def ck(p,k):
    assert p,k
    C[k]+=1
for L in range(1,7):
    for tup in product([-1,0,1],repeat=L):
        X=[0,*tup]
        b=[0]+[X[j]-X[j-1] for j in range(1,L+1)]
        for K in range(L):
            ck(sum(b[K+1:])==X[L]-X[K],'original_interval_prefix_difference')
            for r in [Q(1,2),Q(2,3)]:
                g=[Q(0)]+[j*r**j for j in range(1,L+1)]
                actual=sum(b[j]*g[j] for j in range(K+1,L+1))
                byparts=X[L]*g[L]-X[K]*g[K+1]+sum(X[j]*(g[j]-g[j+1]) for j in range(K+1,L))
                ck(actual==byparts,'both_original_Abel_endpoints_identity')
                variation=g[K+1]+g[L]+sum(abs(g[j]-g[j+1]) for j in range(K+1,L))
                ck(variation==2*max(g[K+1:]),'nonnegative_unimodal_exact_variation')
                c=max(map(abs,X))
                ck(abs(actual)<=2*c*max(g[K+1:]),'all_prefix_not_shifted_interval_envelope')
                third=sum(b[j]*r**j for j in range(K+1,L+1))
                cap=(max(map(abs,X[:K+1]))+max(map(abs,X)))*r**(K+1)
                ck(abs(third)<=cap,'decreasing_weight_two_prefix_budgets')
    for K in range(L):
        # Constant and triangular plateau carriers cover equality and singleton cases.
        for g in [[Q(1)]*L,[Q(min(j+1,L-j)) for j in range(L)]]:
            variation=g[K]+g[-1]+sum(abs(g[j]-g[j+1]) for j in range(K,L-1))
            ck(variation==2*max(g[K:]),'plateau_and_singleton_variation')
P=Path(__file__)
out={'scope':'finite exact original-prefix indexing diagnostics','program_sha256':hashlib.sha256(P.read_bytes()).hexdigest(),'checks':dict(C),'total_checks':sum(C.values()),'universal_prefix_validity_verified':False,'Lean_acceptance_claimed':False}
P.with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
