from itertools import product, combinations
from math import comb
from collections import Counter
from functools import reduce
from random import Random
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from sympy.matrices import Matrix
from sympy.polys.domains import ZZ
rng=Random(292913)
def parity(x):return x.bit_count()%2
def b(l,x):return parity(l&x)
def span(L):
 S={0}
 for l in L:S|={x^l for x in list(S)}
 return S
def rank2(L):return len(span(L)).bit_length()-1
def rows_conj(k,faces):
 # distinct moment rows; empty conjunction always included if menu nonempty
 n=1<<k;seen=set()
 for F in faces:
  for t in range(len(F)+1):
   for T in combinations(F,t):
    seen.add(tuple(int(all(b(l,x) for l in T)) for x in range(n)))
 return sorted(seen)
def rows_literal(k,faces):
 n=1<<k;out=[]
 for F in faces:
  for a in product([0,1],repeat=len(F)):
   out.append(tuple(int(all(b(l,x)==v for l,v in zip(F,a))) for x in range(n)))
 return out
def snf(rows,n):
 if not rows:return []
 D=smith_normal_form(Matrix(rows),domain=ZZ)
 return [abs(int(D[i,i])) for i in range(min(D.shape)) if D[i,i]]
def coeff(row):
 a=list(row);k=len(a).bit_length()-1
 for i in range(k):
  for m in range(len(a)):
   if m>>i&1:a[m]-=a[m^(1<<i)]
 return a
fullPanels=literalPanels=coeffChecks=0
for k in range(1,5):
 n=1<<k;L=range(1,n)
 for r in range(1,k+1):
  F=[a for t in range(1,r+1)for a in combinations(L,t)]
  rows=rows_conj(k,F);expected=sorted(2**max(a.bit_count()-r,0) for a in range(n))
  assert snf(rows,n)==expected,(k,r,snf(rows,n),expected)
  fullPanels+=1
  for row in rows:
   for a,c in enumerate(coeff(row)):assert c%2**max(a.bit_count()-r,0)==0;coeffChecks+=1
  if k<=3:
   assert snf(rows_literal(k,F),n)==expected
   literalPanels+=1
def subsets(n):
 return [m for m in range(1<<n)]
# Independent finite-difference diagonal generator tests from face conjunctions.
generatorPanels=generatorValues=0
for k in range(1,9):
 for t in range(100):
  r=rng.randrange(1,k+1);A=rng.randrange(1,1<<k)
  bits=[i for i in range(k) if A>>i&1];g=min(r,len(bits));G=[0]*g
  for j,i in enumerate(bits):G[j%g]|=1<<i
  choices=[[l for l in range(1<<k)if l and l&~m==0]for m in G]
  for x in range(1<<k):
   # product of signed subset sums factorizes independent groups; also direct conjunction for small k
   val=1
   for m,LL in zip(G,choices):val*=sum((-1)**(m.bit_count()-l.bit_count())*b(l,x) for l in LL)
   want=(-2)**(A.bit_count()-g)*int(x&A==A)
   assert val==want
   if k<=4:
    assert sum((-1)**sum(m.bit_count()-l.bit_count()for m,l in zip(G,LL))*int(all(b(l,x)for l in LL)) for LL in product(*choices))==want
   generatorValues+=1
  generatorPanels+=1
# Arbitrary linear menus + exact Smith and exterior rank<=2.
general=lowrank=rankChecks=dyadicChecks=liftChecks=0
for k in range(1,6):
 n=1<<k
 for trial in range(80):
  L=range(1,n);faces=[]
  for _ in range(1+rng.randrange(7)):
   d=rng.randrange(1,min(k,2 if trial%2==0 else 4)+1)
   faces.append(tuple(rng.sample(list(L),d)))
  rows=rows_literal(k,faces);D=snf(rows,n)
  U=[span(F)for F in faces];V=set.union(*U);assert len(D)==len(V);rankChecks+=1
  assert all((x&(x-1))==0 and x<=2**(k-1)for x in D);dyadicChecks+=len(D)
  if all(len(u)<=4 for u in U):
   vdim=rank2(set.union(*U)-{0})
   pairs=list(combinations(range(k),2))
   def wedge(a,b):return sum(((a>>i&1)*(b>>j&1)^(a>>j&1)*(b>>i&1))<<t for t,(i,j) in enumerate(pairs))
   W=rank2([wedge(a,b) for u in U for a,b in combinations(u-{0},2)])
   assert D.count(1)==1+vdim+W,(k,faces,D,vdim,W)
   lowrank+=1
  w=[rng.randrange(-8,9)for _ in range(n)]
  g=[sum(a*b for a,b in zip(rr,w))for rr in rows]
  f={v:sum((-1)**b(v,x)*w[x]for x in range(n)) for v in V}
  p=sum(w)%2;F=[f.get(v,p) for v in range(n)]
  scaled=[sum((-1)**b(v,x)*F[v]for v in range(n)) for x in range(n)]
  assert all(z%2==0 for z in scaled)
  lift=[z//2 for z in scaled]
  assert all(sum(a*b for a,b in zip(rr,lift))==2**(k-1)*gg for rr,gg in zip(rows,g))
  liftChecks+=len(rows);general+=1
# Direct modular kernels on all conjunction rows, using canonical zeta moments as enumeration coordinates.
kernelPanels=kernelVectors=0
for k in range(1,4):
 n=1<<k
 for r in range(1,k+1):
  F=[a for t in range(1,r+1)for a in combinations(range(1,n),t)]
  rows=[coeff(z)for z in rows_conj(k,F)]
  for s in range(1,3):
   q=2**s;count=0
   for M in product(range(q),repeat=n):
    if all(sum(a*b for a,b in zip(row,M))%q==0 for row in rows):count+=1
    kernelVectors+=1
   want=2**sum(comb(k,j)*min(s,max(j-r,0)) for j in range(k+1))
   assert count==want,(k,r,s,count,want);kernelPanels+=1
print(dict(fullPanels=fullPanels,literalPanels=literalPanels,coeffChecks=coeffChecks,generatorPanels=generatorPanels,generatorValues=generatorValues,general=general,lowrank=lowrank,rankChecks=rankChecks,dyadicChecks=dyadicChecks,liftChecks=liftChecks,kernelPanels=kernelPanels,kernelVectors=kernelVectors))