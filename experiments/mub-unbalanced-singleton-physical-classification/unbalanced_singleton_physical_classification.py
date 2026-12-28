#!/usr/bin/env python3
"""Exact physical unbalanced singleton-spectrum branch and literal MUB triple."""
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


def va(u,v):return tuple(a(x,y) for x,y in zip(u,v))
def vs(u,k):return tuple(sc(x,k) for x in u)
axis=(ONE,O,O);jaxis=(O,ONE,O);kaxis=(O,O,ONE)
J=(O,ONE)
half=bas(t=F(1,2));q0=(sc(SQ3,F(1,2)),n(half))
U=[q0,J,J]
assert all(qn(q)==ONE for q in U)
def g(p,j):
 q=(sm(m(m(w(-p*i),U[i][0]),w(i*j)) for i in range(3)),
    sm(m(m(w(-p*i),U[i][1]),w(-i*j)) for i in range(3)))
 return qsc(q,inv3)
for p,j in product(range(3),repeat=2):
 z=g(p,j)
 assert z==(half,sc(SQ3,F(1,2) if (p+j)%3==0 else F(-1,2)))
 assert ns(z[0])==bas(t=F(1,4)) and ns(z[1])==bas(t=F(3,4))
# Conic y=1, tau=(1-x²)/sqrt3; raw orientations are exact homogeneous vectors.
for k in range(-24,25):
 x=F(k,12);y=F(1);tau=sc(SQ3,(1-x*x)/3)
 AAX=[(tau,bas(t=x),ONE),axis,axis]
 y2=bas(t=x*x/2)
 BX=(O,n(ONE),bas(t=x))
 CX=(O,n(y2),bas(t=x))
 if not nz(CX):CX=kaxis
 assert nz(BX) and nz(CX)
 assert rot_raw(qs(q0),AAX[0])[1:]==(bas(t=x),y2)
 for i,j in product(range(3),repeat=2):
  assert dot(AAX[i],rot_raw(ce(w(i*j)),BX))==O
  assert dot(AAX[i],rot_raw(qm(U[i],ce(w(i*j))),CX))==O
  assert dot(BX,rot_raw(g(i,j),CX))==O
# Missing projective conic point y=x=0, A0 axial.
for i,j in product(range(3),repeat=2):
 assert dot(axis,rot_raw(ce(w(i*j)),kaxis))==O
 assert dot(axis,rot_raw(qm(U[i],ce(w(i*j))),jaxis))==O
 assert dot(kaxis,rot_raw(g(i,j),jaxis))==O
print("50 complete actual conic profiles,1350 physical AB/AC/BC gates")
# t!=0 obstruction exact matrix difference, positive diagonal self-dot.
for k in range(-20,21):
 t0=F(k,20);den=1+t0*t0
 al=sc(SQ3,(1-t0*t0)/(2*den));tt=sc(SQ3,t0/den)
 be=a(n(half),m(II,tt));u=(al,be)
 assert qn(u)==ONE
 h0=qsc((al,a(be,bas(t=2))),inv3);h1=qsc((al,sub(be,ONE)),inv3)
 assert qn(h0)==qn(h1)==ONE
 hj=qm(h0,J);assert real(hj[0])==sc(SQ3,F(-1,2))
 for v in [axis,jaxis,kaxis,(ONE,ONE,ONE),(O,ONE,ONE)]:
  # <v,R_hj v> >= ||v||²/2: explicit positive square term
  z=rot_raw(hj,v)
  rr=sub(dot(v,z),sc(dot(v,v),F(1,2)))
  imhj=(imag(hj[0]),real(hj[1]),imag(hj[1]))
  assert rr==sc(m(dot(v,imhj),dot(v,imhj)),2)
 for v in [jaxis,kaxis,(O,ONE,ONE)]:
  z=a(v[1],m(II,v[2]))
  diff=tuple(sub(x,y) for x,y in zip(rot_raw(h0,v),rot_raw(h1,v)))
  val=m(sc(m(II,tt),2),c(z))
  assert diff[1:]==(real(val),imag(val))
 assert sub(real(m(sub(be,ONE),sub(be,ONE))),ns(al))==bas(t=F(3,2))
print("41 normalized algebraic singleton panels,205 diagonal and123 transverse difference controls")
# Literal actual C6 witness A0=(0,1,1), A1/A2 axis, B line(-1,1), C line(-1,2).
def raw_trans(z,norm):
 rr=(norm,m(II,z))
 assert qn(rr)==sc(m(norm,norm),2)
 return rr
ar=[raw_trans(a(ONE,II),SQ2),ce(ONE),ce(ONE)]
br=[raw_trans(a(n(ONE),II),SQ2)]*3
cr=[raw_trans(a(n(ONE),sc(II,2)),SQ5)]*3
for rr,v in [(ar[0],(O,ONE,ONE)),(br[0],(O,n(ONE),ONE)),(cr[0],(O,n(ONE),sc(ONE,2)))]:
 assert parallel(rot_raw(rr,axis),v)
AQ=[[ar[i] if i==j else (O,O) for j in range(3)] for i in range(3)]
BQ=[[qm(ce(m(inv3,w(i*j))),br[j]) for j in range(3)] for i in range(3)]
CQ=[[qm(qsc(qm(U[i],ce(w(i*j))),inv3),cr[j]) for j in range(3)] for i in range(3)]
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
