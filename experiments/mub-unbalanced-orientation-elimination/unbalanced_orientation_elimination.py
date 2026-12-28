#!/usr/bin/env python3
"""Exact controls for elimination of common-S physical quaternion orientations."""
from fractions import Fraction as F
from itertools import product
# Exact square-root quotient arithmetic, no floating point.
P=(2,3,5,7,-1);N=32
def bas(k=0,t=1):
 a=[F(0)]*N;a[k]=F(t);return tuple(a)
O=bas(t=0);ONE=bas();SQ2=bas(1);SQ3=bas(2);SQ5=bas(4);SQ7=bas(8);II=bas(16)
def a(x,y):return tuple(u+v for u,v in zip(x,y))
def n(x):return tuple(-u for u in x)
def sc(x,k):return tuple(u*k for u in x)
def m(x,y):
 z=[F(0)]*N
 for i,u in enumerate(x):
  if not u:continue
  for j,v in enumerate(y):
   if not v:continue
   t=u*v
   for k,p in enumerate(P):
    if ((i&j)>>k)&1:t*=p
   z[i^j]+=t
 return tuple(z)
def c(x):return tuple(-u if j&16 else u for j,u in enumerate(x))
def sm(xs):
 q=O
 for x in xs:q=a(q,x)
 return q
def sub(x,y):return a(x,n(y))
def real(x):return sc(a(x,c(x)),F(1,2))
def imag(x):return m(sc(sub(x,c(x)),F(-1,2)),II)
def ns(x):return m(x,c(x))
def dot(x,y):return sm(m(u,v) for u,v in zip(x,y))
def cross(x,y):return tuple(sub(m(x[(i+1)%3],y[(i+2)%3]),m(x[(i+2)%3],y[(i+1)%3])) for i in range(3))
def qm(q,r):
 x,y=q;u,v=r
 return sub(m(x,u),m(y,c(v))),a(m(x,v),m(y,c(u)))
def qs(q):return c(q[0]),n(q[1])
def qn(q):return a(ns(q[0]),ns(q[1]))
def ce(x):return x,O
def qsc(q,z):return m(q[0],z),m(q[1],z)
def rot_raw(q,x):
 v=(m(II,x[0]),a(x[1],m(II,x[2])))
 u=qm(qm(q,v),qs(q));assert real(u[0])==O
 return imag(u[0]),real(u[1]),imag(u[1])
def nz(v):return any(x!=O for x in v)
def parallel(x,y):return not nz(cross(x,y))
W=[ONE,a(bas(t=F(-1,2)),sc(m(II,SQ3),F(1,2))),O];W[2]=c(W[1])
def w(k):return W[k%3]
inv2=sc(SQ2,F(1,2));inv3=sc(SQ3,F(1,3))


# All rank tests use exact field arithmetic and nonzero projective vectors.
def va(u,v):return tuple(a(x,y) for x,y in zip(u,v))
def vs(u,k):return tuple(sc(x,k) for x in u)
def vm(u,k):return tuple(m(x,k) for x in u)
def rank(vs0):
 nzv=[x for x in vs0 if nz(x)]
 if not nzv:return 0
 for u in nzv[1:]:
  z=cross(nzv[0],u)
  if nz(z):return 3 if any(dot(z,v)!=O for v in nzv) else 2
 return 1
def normal(vs0):
 for i,j in product(range(len(vs0)),repeat=2):
  z=cross(vs0[i],vs0[j])
  if nz(z):return z
 raise AssertionError("no rank2 normal")
def det(u,v,z):return dot(cross(u,v),z)
from random import Random
R=Random(209)
def vec():
 while True:
  z=tuple(bas(t=R.randrange(-5,6)) for _ in range(3))
  if nz(z):return z
def plane():
 while True:
  u,v=vec(),vec()
  if nz(cross(u,v)):return [u,v,va(vs(u,2),vs(v,-3))]
def quaternion():
 while True:
  q=(a(bas(t=R.randrange(-3,4)),sc(II,R.randrange(-3,4))),
     a(bas(t=R.randrange(-3,4)),sc(II,R.randrange(-3,4))))
  if qn(q)!=O:return q
# Quaternion rotations below are unnormalized; positive scalar has no effect on ranks or vanishing.
passes=0;fails=0
for trial in range(400):
 P0=plane();nP=normal(P0);q=quaternion()
 if trial%2==0:
  # Design a target plane whose normal is transverse to nP.
  while True:
   nQ=cross(nP,vec())
   if nz(nQ):break
  while True:
   u=cross(nQ,vec())
   if nz(u):break
  v=cross(nQ,u)
  T=[u,v,va(u,v)]
  Q0=[rot_raw(qs(q),x) for x in T]
 else:Q0=plane()
 T=[rot_raw(q,x) for x in Q0]
 nQ=normal(Q0)
 direct=dot(nP,rot_raw(q,nQ))==O
 assert direct==(dot(nP,normal(T))==O)
 H=[[dot(v,z) for z in T] for v in P0]
 minors=[]
 for i,i1 in ((0,1),(0,2),(1,2)):
  for j,j1 in ((0,1),(0,2),(1,2)):
   D=sub(m(H[i][j],H[i1][j1]),m(H[i][j1],H[i1][j]))
   assert D==dot(cross(P0[i],P0[i1]),cross(T[j],T[j1]))
   minors.append(D)
 assert direct==all(d==O for d in minors)
 passes+=direct;fails+=not direct
assert passes>=200 and fails>0
print("400 mixed Gram rank/normal comparisons, 3600 exact minor identities",passes,fails)
# Exceptional line plus three known opposite normals: deterministic reconstruction or full-rank rejection.
good=bad=0
for tr in range(400):
 if tr%2==0:
  vv=plane();vectors=vv+[va(vs(vv[0],-5),vs(vv[1],2))]
 else:vectors=[vec() for _ in range(4)]
 minors=[det(vectors[i],vectors[j],vectors[k]) for i,j,k in ((0,1,2),(0,1,3),(0,2,3),(1,2,3))]
 feasible=all(t==O for t in minors);rr=rank(vectors)
 assert feasible==(rr<=2)
 if feasible:
  if rr==2:n0=normal(vectors)
  else:
   while True:
    n0=cross(vectors[0],vec())
    if nz(n0):break
  assert all(dot(n0,z)==O for z in vectors)
  good+=1
 else:bad+=1
assert good>=200 and bad>0
print("400 exceptional rank/determinant feasibility controls",good,bad)
# Rank-one cyclic profile: signs immaterial; t,z exact axis/transverse/mixed panels.
count=0
for p0 in range(3):
 for n0 in [(ONE,O,O),(O,ONE,O),(O,ONE,ONE),(ONE,ONE,O),(ONE,ONE,ONE),(bas(t=2),bas(t=3),bas(t=-1))]:
  for signs in product((-1,1),repeat=3):
   A=[vs(rot_raw(ce(w(p0*i)),n0),signs[i]) for i in range(3)]
   rr=[rank([rot_raw(ce(w(-p*i)),A[i]) for i in range(3)]) for p in range(3)]
   if n0[1]==n0[2]==O:expect=[1]*3
   else:
    expect=[2 if n0[0]==O else 3]*3;expect[p0]=1
   assert rr==expect
   if n0[0]==O:
    for p in range(3):
     if p!=p0:assert parallel(normal([rot_raw(ce(w(-p*i)),A[i]) for i in range(3)]),(ONE,O,O))
   count+=1
print(count,"exact cyclic-rank profiles with arbitrary ray signs")
# A two-element support has exactly one nonzero term in either nontrivial cyclic autocorrelation.
for j in range(3):
 for phases in product((ONE,II,n(ONE),w(1),w(2)),repeat=2):
  X=[];k=0
  for i in range(3):
   if i==j:X.append(O)
   else:X.append(phases[k]);k+=1
  for d in (1,2):
   terms=[m(X[(i+d)%3],c(X[i])) for i in range(3)]
   assert sum(z!=O for z in terms)==1 and sm(terms)!=O
print("150 exact two-support cyclic autocorrelations nonzero")
