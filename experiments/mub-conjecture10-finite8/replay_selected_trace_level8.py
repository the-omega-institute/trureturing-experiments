from fractions import Fraction as F
from itertools import permutations,product
from functools import lru_cache
from collections import defaultdict
import sys
D=8;BP=BC=0;AC=7
def red(w):
 z=[]
 for i in w:
  if not z or z[-1]!=i:z.append(i)
 return tuple(z)
def can(w):
 def norm(w):
  d={};return tuple(d.setdefault(i,len(d))for i in w)
 w=red(w);return min(norm(w),norm(w[::-1]))
K={():0}
def key(w):return K.setdefault(can(w),len(K))
def words(L):
 def rec(w):
  yield w
  if len(w)==L:return
  for i in range(3):
   if not w or w[-1]!=i:yield from rec(w+(i,))
 yield from rec(())
@lru_cache(None)
def W(L):return tuple(words(L))
rows=set()
def row(terms,L=(),R=()):
 r=defaultdict(F)
 for w,c in terms:r[key(L+w+R)]+=c
 r={k:c for k,c in r.items()if c}
 if r:
  c=r[max(r)];rows.add(tuple(sorted((k,v/c)for k,v in r.items())))
# all pair contexts
ec=0
for i,j in [(0,1)]: # setting symmetry
 for a in range(D-3+1):
  for L in W(a):
   if len(L)!=a:continue
   for R in W(D-3-a):
    if min(len(L),len(R))>BP:continue
    row([((i,j,i),F(1)),((i,),-F(1,3))],L,R);ec+=1
# all cubic contexts (literal reduced polynomial)
FC=[(w,F(1))for w in permutations(range(3),3)]+[(w,-F(1))for w in permutations(range(3),2)]+[((i,),F(2,3))for i in range(3)]+[((),-F(2,9))]
fc=0
for a in range(D-3+1):
 for L in W(a):
  if len(L)!=a:continue
  for R in W(D-3-a):
   if min(len(L),len(R))>BC:continue
   row(FC,L,R);fc+=1
# A centralizer
cc=0
for w in W(AC):
 row([((i,)+w,F(1))for i in range(3)]+[(w+(i,),-F(1))for i in range(3)]);cc+=1
# normalization and known one/two projection moments
row([((0,),F(1)),((),-F(1,3))]);row([((0,1),F(1)),((),-F(1,9))])
# add all selected moment key slots
for w in W(D):key(w)
P={}
for r in sorted(rows,key=lambda r:(len(r),r)):
 u=dict(r)
 while u:
  k=max(u);c=u[k]
  if k not in P:P[k]={j:a/c for j,a in u.items()};break
  for j,a in P[k].items():
   v=u.get(j,0)-c*a
   if v:u[j]=v
   else:u.pop(j,None)
print('D',D,'pair contexts',ec,'cubic',fc,'central',cc,'rows',len(rows),'keys',len(K),'rank',len(P),'identity',0 in P)
if len(P)==len(K)-1:
 V={0:F(1)}
 for i,r in sorted(P.items()):V[i]=-sum(c*V[j]for j,c in r.items()if j!=i)
 @lru_cache(None)
 def tr(w):
  if not w:return F(1)
  if len(w)==1:return F(1,3)
  n=len(w)
  for k in range(n):
   z=w[k:]+w[:k]
   if z[0]==z[1]:return tr(z[1:])
  if n>=3:
   for k in range(n):
    z=w[k:]+w[:k]
    if z[0]==z[2]:return tr(z[2:])/3
  if n==2:return F(1,9)
  assert n%3==0
  m=n//3;a,b=F(1,3),F(1,27)
  for _ in range(2,m+1):a,b=b,F(2,9)*b-F(1,27)*a
  return b
 assert all(V[i]==tr(w)for w,i in K.items())
 print('PASS every selected moment forced to trace')
else:
 raise AssertionError('trace moments not forced')
assert (ec,fc,cc,len(rows),len(K),len(P))==(187,187,382,103,80,79)
