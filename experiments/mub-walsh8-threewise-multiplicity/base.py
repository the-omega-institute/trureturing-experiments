from sympy.polys.matrices import DomainMatrix
from sympy import QQ
from collections import defaultdict,Counter
def psign(a,b):
 return -1 if sum((b & ((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i&1)%2 else 1
def test(n,d):
 reps=[t for t in range(n) if t<t^d]
 V=[(t,m) for t in reps for m in range(1<<n) if (((m>>t)^(m>>(t^d)))&1)]
 vi={v:i for i,v in enumerate(V)}
 rows=defaultdict(dict)
 for t in range(n):
  r=min(t,t^d);ori=1 if r==t else -1
  for m in range(1<<n):
   if (r,m) not in vi:continue
   for y in range(1,n):
    if y==d:continue
    q=t^y; k=(1<<t)|(1<<q)
    if ((m>>t)^(m>>q))&1:continue
    # U_t U_q* = Gamma_t Gamma_q (Gamma_0 gauge cancels)
    sg=1 if t<q else -1
    row=rows[y,m^k];j=vi[r,m]
    row[j]=row.get(j,0)+ori*sg*psign(m,k)
 M=DomainMatrix({i:{j:QQ(v) for j,v in row.items() if v} for i,row in enumerate(rows.values())},(len(rows),len(V)),QQ)
 N=M.nullspace();assert M.matmul(N.transpose()).is_zero_matrix
 assert N.shape[0]==len(V)-M.rank()==N.rank()
 nz=set(j for row in N.to_dok().keys() for j in [row[1]])
 print(n,d,'vars',len(V),'null',N.shape[0],'live',len(nz),'grade',Counter(V[j][1].bit_count() for j in nz))
 for t in reps:
  print(t,Counter(V[j][1].bit_count() for j in nz if V[j][0]==t))
 assert all(V[j][1].bit_count()==n//2 for j in nz)
 return V,N
for d in range(1,8):
 V,N=test(8,d);assert N.shape[0]==42
# Grade-4 commutator projection: equal or complementary monomials
# represent the same chiral degree; trace on one sector only identifies complements.
from itertools import combinations
G=[m for m in range(256) if m.bit_count()==4]
checks=0
for a in G:
 for b in G:
  k=(a^b).bit_count()
  assert (psign(a,b)==psign(b,a))==((a&b).bit_count()%2==0)
  if psign(a,b)!=psign(b,a):assert k in (2,6) and k!=4
  checks+=1
print('PASS all seven nonzero differences and',checks,'degree-four Clifford monomial commutator controls')
