"""Exact feasible direct degree-eight centered Fourier trace relaxation, n=5,k=4.
No floating-point solver. Verifies every reduced charged word of length <=4,
every defining-source trace up to degree 8, full S5 outcome averaging,
and exact PSD by fraction-free symmetric Schur elimination."""
from fractions import Fraction as F
from itertools import product,permutations
from functools import lru_cache
from math import lcm
from collections import defaultdict
import json,pathlib
N=5
LETTERS=tuple((s,a) for s in range(4) for a in range(1,5))
def reduced(w):
 x=[]
 for s,a in w:
  if x and x[-1][0]==s:a=(a+x.pop()[1])%5
  if a:x.append((s,a))
 while len(x)>1 and x[0][0]==x[-1][0]:
  s,a=x.pop();a=(a+x.pop(0)[1])%5
  if a:x.insert(0,(s,a))
 return tuple(x)
def norm(w):
 sd={};ad={};o=[]
 for s,a in w:
  if s not in sd:sd[s]=len(sd);ad[s]=pow(a,-1,5)
  o.append((sd[s],a*ad[s]%5))
 return tuple(o)
@lru_cache(None)
def can(w):
 w=reduced(w)
 if not w:return ()
 z=tuple((s,-a%5) for s,a in w[::-1])
 return min(norm(v[i:]+v[:i]) for v in (w,z) for i in range(len(v)))
def charge(w):
 return tuple(sum(a for t,a in w if t==s)%5 for s in range(4))
def ws(L,ch):
 out=[]
 def rec(w,q):
  if tuple(q)==ch:out.append(w)
  if len(w)==L:return
  if sum(a!=b for a,b in zip(q,ch))>L-len(w):return
  for s,a in LETTERS:
   if w and w[-1][0]==s:continue
   c=q.copy();c[s]=(c[s]+a)%5
   rec(w+((s,a),),c)
 rec((),[0]*4);return out
p=pathlib.Path(__file__).with_name('degree8_moment_table.json')
data=json.loads(p.read_text())
M={tuple(tuple(z) for z in w):F(v) for w,v in data}
def moment(w):
 return 0 if any(charge(w)) else M[can(w)]
assert M[()]==1 and len(M)==70 and all(abs(x)<=1 for x in M.values())
src=0
for m in [1,2,3]:
 for q in [0,1]:
  ch=tuple(-q%5 if i==0 else 4 if 1<=i<=m else 0 for i in range(4))
  for v in ws(8-m-2,ch):
   val=0
   for pi in permutations(tuple((j,1) for j in range(1,m+1))):
    for a in range(5):
     b=(q-a)%5
     val+=moment((((0,a),) if a else ())+pi+(((0,b),) if b else ())+v)
   assert val==0;src+=1
# Full S5 Reynolds operator, exact in Q[zeta_5].
# coeffs represented as circular exponent-count vector of length5,
# denominator 5 per Fourier coefficient, 120 per permutation average.
PIS=list(permutations(range(5)))
C={}
for pi in PIS:
 for a,b in product(range(1,5),repeat=2):
  v=[0]*5
  for y in range(5):v[(a*pi[y]-b*y)%5]+=1
  C[pi,a,b]=v
def mul(a,b):
 v=[0]*5
 for i,x in enumerate(a):
  for j,y in enumerate(b):v[(i+j)%5]+=x*y
 return v
@lru_cache(None)
def reynolds(a):
 ans=[]
 for b in product(range(1,5),repeat=len(a)):
  if sum(b)%5:continue
  z=[0]*5
  for pi in PIS:
   v=[1,0,0,0,0]
   for x,y in zip(a,b):v=mul(v,C[pi,x,y])
   for j in range(5):z[j]+=v[j]
  assert z[1]==z[2]==z[3]==z[4]
  c=F(z[0]-z[1],120*5**len(a))
  if c:ans.append((b,c))
 return ans
sym=0
for w in M:
 for j in range(4):
  ix=[i for i,z in enumerate(w) if z[0]==j]
  if not ix:continue
  assert len(ix)>=2
  a=tuple(w[i][1] for i in ix)
  vv=0
  for b,c in reynolds(a):
   u=list(w)
   for i,x in zip(ix,b):u[i]=(j,x)
   vv+=c*moment(tuple(u))
  assert vv==M[w]
  sym+=1
# Gram positivity in all charge classes; translation makes cross-charge blocks zero.
# AGL(1,5) scaling independently on each setting and setting relabeling
# reduces 625 charges to five classes according to support cardinality.
den=lcm(*(v.denominator for v in M.values()))
ranks=[];counts=[]
for b in range(5):
 W=ws(4,tuple(1 if j<b else 0 for j in range(4)))
 G=[[0]*len(W) for w in W]
 for i,w in enumerate(W):
  adj=tuple((s,-a%5) for s,a in w[::-1])
  for j in range(i+1):
   G[i][j]=G[j][i]=int(den*moment(adj+W[j]))
 counts.append(len(G));prev=1;k=0
 while G:
  n=len(G)
  assert all(G[i][i]>=0 for i in range(n))
  p=next((i for i in range(n) if G[i][i]>0),None)
  if p is None:
   assert all(x==0 for row in G for x in row);break
  if p:
   G[0],G[p]=G[p],G[0]
   for row in G:row[0],row[p]=row[p],row[0]
  pivot=G[0][0];new=[[0]*(n-1) for _ in range(n-1)]
  for i in range(1,n):
   for j in range(i,n):
    z,r=divmod(pivot*G[i][j]-G[i][0]*G[0][j],prev)
    assert r==0;new[i-1][j-1]=new[j-1][i-1]=z
  prev=pivot;G=new;k+=1
 ranks.append(k)
print('PASS',len(M),'rational canonical moments; denominator',den,';',src,'defining-source contexts;',sym,'S5 Reynolds identities; full Gram sizes',counts,'ranks',ranks)
