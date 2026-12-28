#!/usr/bin/env python3
"""Exact generic balanced-family same-S clockless physical triple witness."""
from fractions import Fraction as F
from itertools import product
# Q(sqrt2,sqrt3,sqrt73,sqrt1249,i), independent squareclasses
# (1249 nonsquare coprime to 2,3,73); all arithmetic exact.
P=(2,3,73,1249,-1);N=32
def bas(k=0,t=1):
 a=[F(0)]*N;a[k]=F(t);return tuple(a)
O=bas(t=0);ONE=bas();SQ2=bas(1);SQ3=bas(2);SQ73=bas(4);SQ1249=bas(8);II=bas(16)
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
q=inv2,inv2;qp=qm(q,(II,O));axis=(ONE,O,O)
AA=[(O,bas(t=F(3,5)),bas(t=F(4,5)))]*3
ib=sc(SQ1249,F(1,1249));ic=sc(SQ73,F(1,73))
BB=[(sc(ib,-7),sc(m(SQ3,ib),16),sc(m(SQ3,ib),-12)),axis,axis]
CC=[(sc(ic,-3),real(sc(m(ic,w(-1-j*j)),8)),imag(sc(m(ic,w(-1-j*j)),8))) for j in range(3)]
for v in AA+BB+CC:assert dot(v,v)==ONE
# Raw quaternion representative r=1-nI, actual normalized r/sqrt(normSq r).
def gauge(v):
 t,z,k=v
 rr=(a(ONE,t),m(a(z,m(II,k)),II))
 nr=qn(rr);assert nr!=O
 assert rot_raw(rr,axis)==tuple(m(nr,x) for x in v)
 return rr
ar,br,cr=map(lambda L:list(map(gauge,L)),(AA,BB,CC))
AQ=[[ar[i] if i==j else (O,O) for j in range(3)] for i in range(3)]
BQ=[[qm(ce(m(inv3,w(i*j))),br[j]) for j in range(3)] for i in range(3)]
CQ=[[qm(qsc(qm(q,ce(w(i*i+i*j))),inv3),cr[j]) for j in range(3)] for i in range(3)]
def Q(M):
 N0=[[O]*6 for _ in range(6)]
 for i,j in product(range(3),repeat=2):
  x,y=M[i][j]
  N0[2*i][2*j]=x;N0[2*i][2*j+1]=y
  N0[2*i+1][2*j]=n(c(y));N0[2*i+1][2*j+1]=c(x)
 return N0
A,B,C=map(Q,(AQ,BQ,CQ))
NR=[[qn(r) for r in L for _ in range(2)] for L in (ar,br,cr)]
def ipcol(X,Y,i,j):return sm(m(c(X[k][i]),Y[k][j]) for k in range(6))
for X,NN in zip((A,B,C),NR):
 for i,j in product(range(6),repeat=2):
  assert ipcol(X,X,i,j)==(NN[i] if i==j else O)
for i,j in ((0,1),(0,2),(1,2)):
 X,Y=(A,B,C)[i],(A,B,C)[j]
 for p,r in product(range(6),repeat=2):
  assert ns(ipcol(X,Y,p,r))==sc(m(NR[i][p],NR[j][r]),F(1,6))
print("108 exact raw complex Gram and108 relative norm controls, normalized physical entries 1/6")
# Exhaustive fixed-S clock pair criterion applied to all three dephased pairs.
assert not parallel(AA[0],axis) and not parallel(BB[0],axis)
for i in range(3):
 Anew=rot_raw(qm(ce(w(-i*i)),qs(q)),AA[i])
 assert not parallel(Anew,axis) and not parallel(CC[i],axis)
# B-C: L_p=omega^(p²)q'^*, R_j=omega^(j²), Fourier field axis s.
saxis=rot_raw(qm(ce(w(1)),qs(qp)),axis)
assert saxis[0]==O
bn0=rot_raw(qs(qp),BB[0])
assert not parallel(bn0,saxis)
for p,j in product(range(3),repeat=2):
 g=qm(qm(ce(w(-p*j)),qp),ce(w(-p*p-j*j)))
 L=qm(ce(w(p*p)),qs(qp));R=ce(w(j*j))
 h=qm(qm(L,g),R)
 fixed=qm(ce(w(1)),qs(qp))
 assert h==qm(qm(fixed,ce(w(-p*j))),qs(fixed))
 Cnew=rot_raw(qs(R),CC[j])
 assert not parallel(Cnew,saxis)
print("all 3 pairs in tracked Fourier gauges fail both possible fixed-basis same-S clock criteria")
