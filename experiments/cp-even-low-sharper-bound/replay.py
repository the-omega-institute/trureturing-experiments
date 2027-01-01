from itertools import combinations
import sympy as S
from collections import Counter
nchecks=0
for n in range(7,1002,2):
 V=set(range(1,n+1))
 edges=[frozenset((i,i%n+1)) for i in range(1,n+1)]
 K={1,2,4,5}; I=V-K
 supports=[V-set(e) for e in edges]
 J={j for j,s in enumerate(supports) if I<=s}
 assert len(J)==2 and {edges[j] for j in J}=={frozenset((1,2)),frozenset((4,5))}
 assert set.union(*(supports[j] for j in J))==V and len(I)==n-4
 assert all(s!=V for s in supports)
 nchecks+=1
 # Compare published contiguous omitted 4 vertices: three internal edges.
 other=V-{1,2,3,4}
 assert sum(other<=s for s in supports)==3
# Rank universality reduces by congruence to standard basis; exact controls.
def symvec(M):
 return S.Matrix([M[i,j] for i in range(M.rows) for j in range(i,M.cols)])
for n in (7,9,11,13,15,17):
 N=n+1
 w=S.eye(N)[:,n]
 basis=[S.eye(N)[:,j] for j in range(n)]
 mats=[v*v.T for v in basis]
 for j in (0,3):
  v=basis[j]
  for a in (S.Rational(1,5),S.Rational(3,7)):
   t=v+a*w
   mats.append(t*t.T)
 assert S.Matrix.hstack(*(symvec(m) for m in mats)).rank()==N+2
print('PASS',nchecks,'odd-cycle support panels, 6 exact outer-rank controls, induced matching minimum 2 and old contiguous count3')
