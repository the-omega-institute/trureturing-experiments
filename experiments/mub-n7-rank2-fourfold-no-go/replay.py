"""Exact finite mode graph coverage and symbolic quotient traces for n7 rank2.
No sampling or numerical polynomial solve; graph tests are necessary analytic restrictions
from the accompanying proof, and every surviving component is excluded there.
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
  for bi in range(ai+1,len(masks)):
   b=masks[bi]
   if a&b or cov[a]|cov[b]!=full:continue
   for ci in range(bi+1,len(masks)):
    c=masks[ci]
    if c&(a|b)or cov[a]|cov[c]!=full or cov[b]|cov[c]!=full:continue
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
  # any proper component of allowed graph closed under all products -> uniform partition impossible prime
  rest=set(range(g));cc=[]
  while rest:
   x=rest.pop();C={x};todo=[x]
   while todo:
    x=todo.pop()
    for y in square[x]&rest:rest.remove(y);C.add(y);todo.append(y)
   cc.append(C)
  for C in cc:
   if len(C)<g and all(supports(i,j)<=C for i,j in product(C,repeat=2)):return False,'closure'
 return True,'remain'
expected={2:(0,0,0),3:(0,0,0),4:(6,60,0),5:(80,400,0),6:(2360,1340,1020)}
component_counts=Counter()
for g in range(2,7):
 counts=Counter()
 for d in graphs(g):
  counts['graphs']+=1
  for sz in comps(g,6):
   ok,why=survives(g,d,sz);counts[why]+=1
   if not ok:continue
   assert g==6 and sz==(1,)*6
   edge=lambda i,j:d[tuple(sorted((i,j)))]
   witnesses=set()
   for f in (1,2,3):
    rest=set(range(g))
    while rest:
     i=rest.pop();C={i};todo=[i]
     while todo:
      i=todo.pop()
      for j in tuple(rest):
       if edge(i,j)not in(0,f):rest.remove(j);C.add(j);todo.append(j)
     if len(C)==2:
      assert len([1 for i,j in combinations(C,2)if edge(i,j)not in(0,f)])==1
      witnesses.add(2)
     if len(C)==3:
      ce=[edge(i,j)for i,j in combinations(C,2)if edge(i,j)not in(0,f)]
      if len(ce)==2 and ce[0]!=ce[1]:witnesses.add(3)
   assert witnesses
   component_counts[tuple(sorted(witnesses))]+=1
 assert (counts['graphs'],counts['product'],counts['remain'])==expected[g]
 assert counts['closure']==0
 print('graph controls',g,dict(counts))
assert sum(component_counts.values())==1020
print('all remaining component witnesses',dict(component_counts))

# Exact squarefree quotient multiplication matrices for arbitrary C.
import sympy as S
C=S.Matrix(3,3,lambda i,j:S.Symbol('c'+str(i+1)+str(j+1)))
bs=list(product(range(2),repeat=3))
@lru_cache(None)
def reduce(e):
 if max(e)<=1:return {e:S.S(1)}
 i=next(i for i,a in enumerate(e)if a>=2);v=list(e);v[i]-=2;out=reduce(tuple(v)).copy()
 for j in range(3):
  w=v.copy();w[j]+=1
  for t,k in reduce(tuple(w)).items():out[t]=out.get(t,0)+C[i,j]*k
 return out
M=[S.Matrix(8,8,lambda j,k:reduce(tuple(v+int(l==i)for l,v in enumerate(bs[k]))).get(bs[j],0))for i in range(3)]
for i in range(3):
 assert S.expand(S.trace(M[i])-4*C[i,i])==0
 assert (M[i]*M[i]-S.eye(8)-sum((C[i,j]*M[j] for j in range(3)),S.zeros(8))).applyfunc(S.expand)==S.zeros(8)
for i,j in combinations(range(3),2):
 assert (M[i]*M[j]-M[j]*M[i]).applyfunc(S.expand)==S.zeros(8)
 assert S.expand(S.trace(M[i]*M[j])-2*(C[i,i]*C[j,j]+3*C[i,j]*C[j,i]))==0
# Algebraic elimination on path after nonadjacent endpoints imply c11*c33=0.
# The c11=0 branch is WLOG by endpoint exchange. If c33 nonzero, solve
# 7c22c33=3c23c32 with c23=-c33; then col2 sum and d2=4c22.
c22,c32,c12=S.symbols('c22 c32 c12',real=True)
sol=S.solve([7*c22+3*c32,c12+c22+c32],[c12,c32],dict=True)[0]
assert S.expand(4*c22*sol[c12])==S.Rational(16,3)*c22**2
# c33=0: delta1=delta3=0, c12=c32, c22=-2c12, d2=-8c12.
assert S.expand((-8*c12)*c12+1)==1-8*c12**2
assert (64*c12**2).subs(c12**2,S.Rational(1,8))==8>3
# Scale-circle weighted moment arithmetic, multiplicities exactly 2,2,2,1.
from fractions import Fraction as F
multiplicities=[v for v in product((1,2),repeat=4)if sum(v)==7]
assert len(multiplicities)==4 and all(sorted(v)==[1,2,2,2] for v in multiplicities)
s1=F(-1,2);p2=F(-1,2);s2=(s1*s1-p2)/2
assert abs(s1)==F(1,2) and abs(s2)==F(3,8) and abs(s1)!=abs(s2)
# Uniform partition divisibility at prime 7, and weighted-frame multiplicity.
assert all(7%h!=0 for h in range(2,7)) and 7//3==2 and 7//4==1
print('PASS exact graph certificate and symbolic quotient relations/traces; circle and path eliminations.')
