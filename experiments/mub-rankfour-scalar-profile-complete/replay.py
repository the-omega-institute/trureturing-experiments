"""Exact replay of new incidence/Clifford constraints beyond full-support branch.
All results rational identities, not numerical evidence of nonexistence."""
from fractions import Fraction as F
from itertools import product,combinations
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
def mul(a,b):
 r={}
 for i,x in a.items():
  for j,y in b.items():
   sg=(-1)**sum((j&((1<<k)-1)).bit_count() for k in range(N) if i>>k&1)
   m=i^j;r[m]=r.get(m,F(0))+sg*x*y
 return {m:x for m,x in r.items() if x}
def vec(u):return {1<<i:a for i,a in enumerate(u) if a}
def dot(u,v):return sum(a*b for a,b in zip(u,v))
def wed(u,v):return add(mul(vec(u),vec(v)),{0:-dot(u,v)})
def grade(v,g):return {m:x for m,x in v.items() if m.bit_count()==g}
def rnd(a,b):return tuple(F(rng.randrange(-3,4)) if a<=i<b else F(0) for i in range(N))
def projmass(v,inds):return {m:x for m,x in v.items() if all(not (m>>i&1) or i in inds for i in range(N))}
# Shared-vector product and exceptional outside mixed term, internal bivectors arbitrary.
mixed=0
for _ in range(150):
 z=rnd(3,6);z0=rnd(3,6);m=rnd(0,3)
 A=wed(rnd(0,3),rnd(0,3));B=wed(rnd(0,3),rnd(0,3))
 R=add(A,wed(z,m));C=add(B,wed(z0,m))
 prod0=mul(R,C)
 assert projmass(grade(prod0,2),{3,4,5})==scale(wed(z,z0),-dot(m,m))
 mixed+=1
# Outside row against inside row sharing the same v; scalar + mixed projection
# identity follows exactly with arbitrary rational normalized v.
inside=0
for _ in range(150):
 # normalized v,t perpendicular via two rational orthogonal coordinates in S4
 q=F(rng.randrange(-5,6),rng.randrange(1,6));d=1+q*q
 v=(2*q/d,(1-q*q)/d,F(0),F(0),F(0),F(0))
 t=(-(1-q*q)/d,2*q/d,F(0),F(0),F(0),F(0))
 assert dot(v,v)==dot(t,t)==1 and dot(v,t)==0
 u=tuple(F(rng.randrange(-5,6)) for _ in range(6));k=F(rng.randrange(1,6))
 P=mul(scale(wed(u,v),k),wed(t,v))
 assert P.get(0,0)==-k*dot(u,t)
 up=tuple(u[i] if i>=4 else F(0) for i in range(6))
 cross={m:x for m,x in grade(P,2).items() if (m&15).bit_count()==1 and (m&48).bit_count()==1}
 assert cross==scale(wed(up,t),-k)
 inside+=1
# Exact quotient projection on outside vertex pairs:
# when W supported in V0, projected bivector identity forces S=0
# for independent quotient directions, and mixed projection gives W u=W u'=0.
quot=0
for _ in range(150):
 W=s.zeros(6);A=s.Matrix(4,4,lambda i,j:rng.randrange(-3,4));A=A+A.T
 W[:4,:4]=A
 u=s.Matrix([rng.randrange(-3,4) for _ in range(4)]+[1,0])
 v=s.Matrix([rng.randrange(-3,4) for _ in range(4)]+[0,1])
 S=s.trace(W)
 def sk(a,b):return a*b.T-b*a.T
 M=sk(u,W*v)-sk(v,W*u)-S*sk(u,v)
 assert M[4,5]==-S
 # With S=0 the mixed blocks give Wv and Wu separately.
 M0=sk(u,W*v)-sk(v,W*u)
 assert M0[4,:4]==(W*v)[:4,:].T and M0[5,:4]==-(W*u)[:4,:].T
 quot+=1
# Exact mixed projection for one outside one inside forces Wu'=S u'.
cross=0
for _ in range(150):
 W=s.zeros(6);A=s.Matrix(4,4,lambda i,j:rng.randrange(-3,4));A=A+A.T;W[:4,:4]=A
 u=s.Matrix([rng.randrange(-3,4) for _ in range(4)]+[1,0])
 v=s.Matrix([rng.randrange(-3,4) for _ in range(4)]+[0,0])
 S=s.trace(W)
 def sk(a,b):return a*b.T-b*a.T
 M=sk(u,W*v)-sk(v,W*u)-S*sk(u,v)
 assert M[4,:4]==(W*v-S*v)[:4,:].T
 cross+=1
# SVD row-plane support logic: if each of two nonparallel axes is present
# only in a unique row pair, column orthogonality fails.
patterns=0
for c in range(5):
 for i,j in combinations(range(4),2):
  # exact nonzero coefficients in the singled-out row, remaining products zero
  U=s.zeros(5,4);U[c,i]=F(2,3);U[c,j]=F(-3,5)
  for b in range(5):
   if b!=c:U[b,i if b%2 else j]=F(b+1,7)
  assert (U.T*U)[i,j]==-F(2,5)
  patterns+=1
print('PASS',mixed,'exceptional mixed-grade identities;',inside,'outside/inside mixed-scalar identities;',quot,'independent quotient and',cross,'one-outside quotient identities;',patterns,'real modal support controls')
