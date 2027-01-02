"""Exact Clifford identity and row-rigidity replay; no physical quartet claimed."""
from fractions import Fraction as F
from itertools import product,permutations
from random import Random
import sympy as s
rng=Random(20270102)
N=6
def add(*vs):
 r={}
 for v in vs:
  for m,x in v.items():r[m]=r.get(m,F(0))+x
 return {m:x for m,x in r.items() if x}
def scale(v,a):return {m:x*a for m,x in v.items() if x*a}
def neg(v):return scale(v,-1)
def mul(a,b):
 r={}
 for i,x in a.items():
  for j,y in b.items():
   sign=(-1)**sum((j&((1<<k)-1)).bit_count() for k in range(N) if i>>k&1)
   m=i^j;r[m]=r.get(m,F(0))+sign*x*y
 return {m:x for m,x in r.items() if x}
def vec(u):return {1<<i:a for i,a in enumerate(u) if a}
def dot(u,v):return sum(a*b for a,b in zip(u,v))
def wed(u,v):return add(mul(vec(u),vec(v)),{0:-dot(u,v)})
def unit():
 x=[F(rng.randrange(-5,6),rng.randrange(1,6)) for _ in range(N-1)];d=1+dot(x,x)
 return tuple([2*t/d for t in x]+[(1-dot(x,x))/d])
count=0
for _ in range(400):
 u,u0,v=unit(),unit(),unit()
 x=dot(u,v);y=dot(u0,v)
 lhs=mul(wed(u,v),wed(u0,v))
 rhs=add({0:-dot(u,u0)+x*y},scale(wed(u,v),y),scale(wed(u0,v),-x),neg(wed(u,u0)))
 assert lhs==rhs
 count+=1
common=0
for i in range(N):
 u=tuple(F(j==i) for j in range(N))
 for _ in range(12):
  xx=[tuple(F(0 if j==i else rng.randrange(-3,4)) for j in range(N)) for _ in range(3)]
  b=[wed(u,x) for x in xx];terms=[]
  for p in permutations(range(3)):
   sg=(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
   terms.append(scale(mul(mul(b[p[0]],b[p[1]]),b[p[2]]),F(sg,6)))
  alt=add(*terms)
  assert all(m.bit_count()==4 for m in alt)
  common+=1
panels=0
for _ in range(100):
 V=s.Matrix(5,5,lambda i,j:rng.randrange(-3,4))
 K=s.Matrix(5,5,lambda i,j:rng.randrange(1,6)*rng.choice([-1,1]))
 if not V.det() or not K.det():continue
 mu=[rng.randrange(1,5) for _ in range(5)]
 U=V*K.T*s.diag(*(s.Rational(1,m) for m in mu))
 X=U.T*V
 b,b0=rng.sample(range(5),2)
 W=V*s.diag(*(K[b,c]*K[b0,c] for c in range(5)))*V.T
 assert W*U[:,b]==V*s.Matrix([K[b,c]*K[b0,c]*X[b,c] for c in range(5)])
 panels+=1
rankpanels=0
for _ in range(100):
 z=[F(i) for i in rng.sample(range(-10,11),5)]
 k=[F(rng.randrange(1,7)*rng.choice([-1,1])) for _ in range(5)]
 Xrows=[[z[c]/k[c] for c in range(5)]]
 for j in range(4):
  a=F(rng.randrange(1,5));b=F(rng.randrange(1,5),7);ap=F(rng.randrange(-4,5));bp=F(rng.randrange(-4,5))
  kp=[a*k[c]/(z[c]-b) for c in range(5)]
  rp=[ap*kp[c]/k[c]+bp for c in range(5)]
  row=[rp[c]/kp[c] for c in range(5)]
  assert row==[(ap*a+bp*(z[c]-b))/(a*k[c]) for c in range(5)]
  Xrows.append(row)
 assert s.Matrix(Xrows).rank()<=2
 rankpanels+=1
odds=0
for a,b in product(product([-1,1],repeat=5),repeat=2):
 assert sum(x*y for x,y in zip(a,b))%2==1;odds+=1
print('PASS',count,'exact Clifford cross-row products;',common,'common-line alternating products;',panels,'basis-coordinate controls;',rankpanels,'two-span rigidity panels;',odds,'odd sign dot products')
