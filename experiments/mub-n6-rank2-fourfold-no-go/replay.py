"""Exact finite axis graph coverage and six-outcome uniform partition obstruction.
No numerical candidates or random search; analytic filters are justified in the accompanying proof.
"""
from itertools import combinations,product,permutations
from collections import Counter
from functools import lru_cache

def parts(n):
 if n==0:yield [];return
 for p in parts(n-1):
  yield p+[{n-1}]
  for i in range(len(p)):yield p[:i]+[p[i]|{n-1}]+p[i+1:]
def comps(n,total):
 if n==1:yield(total,);return
 for i in range(1,total-n+2):
  for c in comps(n-1,total-i):yield(i,)+c

def graphs(g):
 pairs=list(combinations(range(g),2));idx={e:j for j,e in enumerate(pairs)}
 masks=[];cov={}
 for p in parts(g):
  m=sum(1<<idx[e]for c in p for e in combinations(sorted(c),2));masks.append(m);cov[m]=sum(1<<i for c in p if len(c)>1 for i in c)
 full=(1<<g)-1
 for ai,a in enumerate(masks):
  for bi in range(ai,len(masks)):
   b=masks[bi]
   if a&b:continue
   for ci in range(bi,len(masks)):
    c=masks[ci]
    if c&(a|b):continue
    d={e:1 if a>>j&1 else 2 if b>>j&1 else 3 if c>>j&1 else 0 for e,j in idx.items()}
    edge=lambda i,j:d[tuple(sorted((i,j)))]
    if any(edge(i,j)*edge(j,k)*edge(k,i)!=0 and len({edge(i,j),edge(j,k),edge(k,i)})>1 for i,j,k in combinations(range(g),3)):continue
    bad=False
    for i,j,k in combinations(range(g),3):
     col=edge(i,j)
     if col and col==edge(j,k)==edge(k,i):
      for l in range(g):
       if l in(i,j,k):continue
       v=[edge(l,z)for z in(i,j,k)]
       if sum(bool(t)for t in v)>1 and v!=[col]*3:bad=True;break
     if bad:break
    if bad:continue
    for t in combinations(range(g),4):
     if any((a0:=edge(p,q)) and (b0:=edge(q,r)) and a0!=b0 and edge(r,s)==a0 and edge(s,p)==b0 for p,q,r,s in permutations(t)):bad=True;break
    if bad:continue
    yield d

def survives(g,d,sz):
 edge=lambda i,j:d[tuple(sorted((i,j)))]
 for f in (1,2,3):
  allow=lambda i,j:i==j or edge(i,j)not in(0,f)
  square=[{j for j in range(g)if allow(i,j)}for i in range(g)]
  def pathzero(i,j,k):
   es=[edge(i,j),edge(j,k),edge(k,i)]
   return len({e for e in es if e})>=2
  def supports(i,j):
   if i==j:return square[i]
   return {k for k in range(g) if ((k in(i,j)and allow(i,j))or (k not in(i,j)and not pathzero(i,j,k)))}
  for i,j in combinations(range(g),2):
   if square[i]&square[j]:continue
   target=supports(i,j)
   if sum(sz[k]for k in target)<max(sz[i],sz[j]):return False,'product'
  # connected components; if square/product closure then uniform partition;
  # size2 components always close at n6 by weighted circle moment argument.
  rest=set(range(g));cc=[]
  while rest:
   x=rest.pop();C={x};todo=[x]
   while todo:
    x=todo.pop()
    for y in square[x]&rest:rest.remove(y);C.add(y);todo.append(y)
   cc.append(C)
  closed=[]
  for C in cc:
   if len(C)==g:continue
   dim=sum(sz[i]for i in C)
   if dim<=2 or all(supports(i,j)<=C for i,j in product(C,repeat=2)):
    if 6%(dim+1):return False,'closure'
    closed.append(dim+1)
  if any(6%(a*b)for a,b in combinations(closed,2)):return False,'independence'
 return True,'remain'
expected={2:(2,8,0,0),3:(8,48,0,0),4:(76,220,84,0),5:(1412,489,863,60)}
for g in range(2,6):
 counts=Counter()
 for d in graphs(g):
  counts['graphs']+=1
  for sz in comps(g,5):
   ok,why=survives(g,d,sz);counts[why]+=1
   if not ok:continue
   assert g==5 and sz==(1,)*5
   edge=lambda i,j:d[tuple(sorted((i,j)))]
   witness=False
   for f in (1,2,3):
    rest=set(range(g));sizes=[]
    while rest:
     i=rest.pop();C={i};todo=[i]
     while todo:
      i=todo.pop()
      for j in tuple(rest):
       if edge(i,j)not in(0,f):rest.remove(j);C.add(j);todo.append(j)
     sizes.append(sum(sz[j]for j in C))
    if sorted(sizes)==[2,3]:witness=True
   assert witness
 assert (counts['graphs'],counts['product'],counts['independence'],counts['remain'])==expected[g]
 assert counts['closure']==0
 print('graph controls',g,dict(counts))
# Size-two component weighted-moment multiplicity arithmetic and saturation.
from fractions import Fraction as F
for d in (1,2):assert 6//(d+1)==(3 if d==1 else 2)
count=0
for p in product((1,2),repeat=4):
 if sum(p)==6:assert 2 in p;count+=1
assert count==6
assert [p for p in product((1,2),repeat=3)if sum(p)==6]==[(2,2,2)]
# Dot=-1 on circle radius sqrt2 gives exactly two relative phases: cos=-1/2.
import sympy as S
x,y=S.symbols('x y',real=True)
assert S.solve([x*x+y*y-2, S.sqrt(2)*x+1],[x,y])==[(-S.sqrt(2)/2,-S.sqrt(6)/2),(-S.sqrt(2)/2,S.sqrt(6)/2)]
# Exact partition/orthogonality arithmetic for all uniform cell counts.
assert [d for d in range(1,5)if 6%(d+1)==0]==[1,2]
assert [(a,b)for a,b in product((2,3),repeat=2)if 6%(a*b)==0]==[(2,3),(3,2)]
# All possible balanced sign columns and dot products, no orthogonal pair.
plus=list(combinations(range(6),3));assert len(plus)==20
for a,b in product(plus,repeat=2):
 h=len(set(a)^set(b));assert h%2==0 and 6-2*h!=0
print('PASS exact six-outcome certificate: 60 remaining graphs all size2+size3 components; circle saturation and 400 balanced-sign dot products.')
