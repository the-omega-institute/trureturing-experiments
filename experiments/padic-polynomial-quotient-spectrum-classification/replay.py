from itertools import combinations,product,permutations
from math import gcd
from sympy.ntheory.modular import crt
from sympy import factorint, primerange
from fractions import Fraction

def vp(n,p):
 assert n
 n=abs(n);k=0
 while n%p==0:n//=p;k+=1
 return k
def sc(n,p):
 assert n
 v=vp(n,p); u=n//p**v
 return (v%2,u%8 if p==2 else pow(u%p,(p-1)//2,p))
def reps(p):
 if p==2:return [1,3,5,7,2,6,10,14]
 u=next(u for u in range(2,p) if pow(u,(p-1)//2,p)==p-1)
 return [1,u,p,p*u]*2
def pickroots(S, gamma, h):
 mods=[p**(h[p]+6) for p in S]
 out=[]
 for i in range(8):
  # even exponent >= h preserves squareclass, +6 leaves its unit class stable.
  vals=[(gamma+p**(2*((h[p]+1)//2))*reps(p)[i])%mod for p,mod in zip(S,mods)]
  a,M=map(int,crt(mods,vals))
  while a in [0,gamma]+out:a+=M
  out.append(a)
 b,M=map(int,crt(mods,[(gamma+p**(2*((h[p]+1)//2)))%mod for p,mod in zip(S,mods)]))
 while b in [0,gamma]+out:b+=M
 return b,out
def fval(x,fs,p):
 v=0
 for root,m in fs:
  if root==x:return None
  v+=m*vp(x-root,p)
 return v
def lead(root,fs):
 a=1
 for r,m in fs:
  if r!=root:a*=pow(root-r,m)
 return a
def bad(fs):
 return set(q for (r,_),(s,_) in combinations(fs,2) for q in factorint(abs(r-s)))
panels=deletions=goodcontrols=0
for S in [(2,),(3,),(2,3),(2,5,7),(11,13)]:
 b,aa=pickroots(S,0,{p:0 for p in S})
 fs=[(0,15),(b,10)]+[(a,6) for a in aa]
 for p in S:
  # exact squareclasses of leading coefficient ratios (A/B has class A*B)
  A={sc(lead(a,fs)*lead(b,fs),p) for a in aa}
  assert A=={sc(r,p) for r in reps(p)}
  assert gcd(6,10)==2
  panels+=1
 B=bad(fs);E=B-set(S)
 a=-1
 while a in [r for r,m in fs]:a-=1
 M=1
 for p in E:M*=int(p)**(fval(a,fs,int(p))+1)
 for p in E:
  for x in [-3,-1,0,1,2,9]:
   assert fval(a+M*x,fs,int(p))==fval(a,fs,int(p))
   deletions+=1
 for p in S:assert M%p
 for p in list(primerange(2,50)):
  if p in B:continue
  for x in range(3*p):
   v=fval(x,fs,p)
   if v is not None:
    assert v==0 or any(v%m==0 for m in (6,10,15))
    goodcontrols+=1
# General gadget: nonconstant cubed-type factors, target roots near gamma, leading square classes.
def G(x):return (x*x-13)*(x*x-17)*(x*x-221)
globalpanels=0
for S in [(2,),(3,5),(2,7),(3,11,13)]:
 gamma=1
 h={}
 for p in S:
  h[p]=vp(G(gamma),p)+3
 b,aa=pickroots(S,gamma,h)
 fs=[(0,110),(gamma,105),(b,14)]+[(a,6) for a in aa]
 for p in S:
  A=set()
  for a in aa:
   assert sc(G(a)*G(b),p)==sc(1,p)
   c=lead(a,fs)*lead(b,fs)*pow(G(a)*G(b),273)
   A.add(sc(c,p))
  assert A=={sc(r,p) for r in reps(p)}
  globalpanels+=1
assert [(m,n) for m,n in combinations((6,14,105,110,273),2) if gcd(m,n)==1]==[(110,273)]
# R,T subgroup cover arithmetic
density=0
for b in range(2,26):
 for a in range(1,b):
  k=2
  while a*2**k//b<1 or a*2**k//b+a*2**k%b>2**k:k+=1
  N=2**k;r,s=divmod(a*N,b)
  R=range(r);T=range(r,r+s)
  C=set()
  for v in R:C.update(product(range(b),{0,v}))
  for v in T:C.update(product([0],{0,v}))
  assert len(C)==a*N and Fraction(len(C),b*N)==Fraction(a,b)
  density+=1
# Nonabelian conjugacy/power-closed iff union of cyclic subgroup conjugates, S_n n=2,3,4.
def mul(a,b):return tuple(a[i] for i in b)
def inv(a):return tuple(a.index(i) for i in range(len(a)))
def conj(a,g):return mul(mul(g,a),inv(g))
groupchecks=0
for n in (2,3,4):
 Gs=list(permutations(range(n))); e=tuple(range(n))
 Hs={};Cs={}
 for a in Gs:
  H={e};b=a
  while b not in H:H.add(b);b=mul(b,a)
  Hs[a]=H;Cs[a]={conj(a,g) for g in Gs}
 cls=list({frozenset(c) for c in Cs.values()})
 for mask in range(1<<len(cls)):
  C=set().union(*(cls[i] for i in range(len(cls)) if mask>>i&1))
  if any(not Hs[a]<=C for a in C):continue
  U=set().union(*({conj(x,g) for x in Hs[a] for g in Gs} for a in C))
  assert U==C
  groupchecks+=1
# Anchor and companion intersective fixtures at exact exceptional primes.
for A,B in [(13,17),(41,73)]:
 assert (A%8==1 or B%8==1 or A*B%8==1)
 assert any(i*i%A==B%A for i in range(A))
 assert any(i*i%B==A%B for i in range(B))
 for p in primerange(3,150):
  if p in (A,B):continue
  assert any(any(i*i%p==D%p for i in range(p)) for D in (A,B,A*B))
print('PASS',panels,'finite-spectrum squareclass controls;',globalpanels,'general gadget squareclass controls;',deletions,'exact deletion valuations;',goodcontrols,'good-prime valuations;',density,'rational-density group covers;',groupchecks,'nonabelian power-cover sets')
