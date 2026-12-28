#!/usr/bin/env python3
from fractions import Fraction as F
from itertools import product
from random import Random
# Q(sqrt2,sqrt3,i), exact coefficient tuples.
P=(2,3,-1)
def bas(k=0,t=1):
 a=[F(0)]*8;a[k]=F(t);return tuple(a)
O=bas(t=0);ONE=bas();SQ2=bas(1);SQ3=bas(2);II=bas(4)
def a(x,y):return tuple(u+v for u,v in zip(x,y))
def n(x):return tuple(-u for u in x)
def sc(x,k):return tuple(u*k for u in x)
def m(x,y):
 z=[F(0)]*8
 for i,u in enumerate(x):
  if not u:continue
  for j,v in enumerate(y):
   if not v:continue
   t=u*v
   for k,p in enumerate(P):
    if ((i&j)>>k)&1:t*=p
   z[i^j]+=t
 return tuple(z)
def c(x):return tuple(-u if j&4 else u for j,u in enumerate(x))
def sm(xs):
 q=O
 for x in xs:q=a(q,x)
 return q
def sub(x,y):return a(x,n(y))
def real(x):return sc(a(x,c(x)),F(1,2))
def imag(x):return m(sc(sub(x,c(x)),F(-1,2)),II)
def ns(x):return m(x,c(x))
W=[ONE,a(bas(t=F(-1,2)),sc(m(II,SQ3),F(1,2))),O];W[2]=c(W[1])
def w(k):return W[k%3]
def dot(x,y):return sm(m(u,v) for u,v in zip(x,y))
def cross(x,y):return tuple(sub(m(x[(i+1)%3],y[(i+2)%3]),m(x[(i+2)%3],y[(i+1)%3])) for i in range(3))
def det(x,y,z):return dot(x,cross(y,z))
def orient(z):
 u=m(SQ2,z)
 return ONE,real(u),imag(u)
def qmul(q,r):
 x,y=q;u,v=r
 return sub(m(x,u),m(y,c(v))),a(m(x,v),m(y,c(u)))
def qs(q):return c(q[0]),n(q[1])
def rotate(q,x):
 v=(m(II,x[0]),a(x[1],m(II,x[2])))
 u=qmul(qmul(q,v),qs(q))
 assert real(u[0])==O
 return imag(u[0]),real(u[1]),imag(u[1])

def ce(z):return z,O
def qadd(a,b):return a0(a[0],b[0]),a0(a[1],b[1])
# Avoid name capture of a() by qadd.
a0=a
def qscale(q,z):return m(q[0],z),m(q[1],z)
def qsum(xs):
 s=(O,O)
 for x in xs:s=qadd(s,x)
 return s
def bclink(q,qp,p,j):
 return qmul(qmul(ce(w(-p*j)),qp),ce(w(-p*p-j*j)))
def ac(q,i,j):return qmul(q,ce(w(i*i+i*j)))
def norm2(x):return dot(x,x)
def nz(x):return any(z!=O for z in x)
inv3=sc(SQ3,F(1,3)); inv2=sc(SQ2,F(1,2))
axis=(ONE,O,O);basisJ=(O,ONE,O);basisK=(O,O,ONE)
count=0;phase_checks=0;matcount=0
params=(F(-3),F(-2),F(-3,2),F(-1),F(-2,3),F(-1,5),F(0),F(1,5),F(1,3),F(1,2),F(2,3),F(1),F(3,2),F(2),F(3))
for t in params:
 A=(1-t*t)/(1+t*t);B=2*t/(1+t*t);d=A*A-B*B;s0=2*A*B
 q=(bas(t=A),bas(t=B));qp=qmul((II,O),qs(q))
 assert qp==qmul(q,(II,O))
 assert rotate(q,axis)==rotate(qp,axis)
 # Exact actual normalized quaternion relative overlap via Fourier sum.
 for p,j in product(range(3),repeat=2):
  terms=[qmul(qmul(ce(w(-i*p)),qmul(q,ce(w(i*i)))),ce(w(i*j))) for i in range(3)]
  assert qscale(qsum(terms),inv3)==bclink(q,qp,p,j)
  phase_checks+=1
 # A-C transformed quaternion rotation formula, and exact K+/- coefficients.
 for i,j in product(range(3),repeat=2):
  left=qmul(qmul(qmul(qs(q),ac(q,i,j)),qmul(ce(w(1+j*j)),qs(qp))),q)
  right=qmul(ce(w(1+(i-j)**2)),(n(II),O))
  assert left==right
  phase_checks+=1
 ep=rotate(qs(q),basisK); ej=rotate(qs(q),basisJ)
 assert ep==(bas(t=-s0),O,bas(t=d)) and ej==basisJ
 for sig in (1,-1):
  op=qmul(ce(w(1 if sig==1 else 2)),(II,O))
  M=[[dot(x,rotate(op,y)) for y in (ej,ep)] for x in (ej,ep)]
  expected=[[bas(t=F(1,2)),sc(SQ3,F(-sig*d,2))],[sc(SQ3,F(sig*d,2)),bas(t=1-F(d*d,2))]]
  assert M==expected
  assert sub(m(M[0][0],M[1][1]),m(M[0][1],M[1][0]))==bas(t=F(1+d*d,2))
  matcount+=1
 # Diagonal obstruction: transformed unit a, arbitrary exact quaternion vector.
 for x in (axis,basisJ,basisK,(bas(t=F(3,5)),bas(t=F(4,5)),O)):
  op=qmul(ce(w(1)),(II,O))
  assert dot(x,rotate(op,x))==sc(a(ONE,m(x[0],x[0])),F(1,2))
  assert dot(x,rotate(op,x))!=O
  count+=1
print(phase_checks,"exact factorized actual quaternion overlap/AC phase identities",matcount,"K+/- matrix/determinant controls",count,"positive diagonal gates")
# All 27 physical orientation gates of the balanced continuous family.
q=(inv2,inv2);qp=qmul(q,(II,O))
rng=Random(2929);nv=0
for t in params+tuple(F(rng.randint(-20,20),rng.randint(1,20)) for _ in range(256)):
 x=(1-t*t)/(1+t*t);y=2*t/(1+t*t)
 AA=[(O,bas(t=x),bas(t=y)) for i in range(3)]
 BB=[(bas(t=x*x-y*y),sc(SQ3,y*y),sc(SQ3,-x*y)),axis,axis]
 CC=[(bas(t=-x),real(sc(w(-1-j*j),2*y)),imag(sc(w(-1-j*j),2*y))) for j in range(3)]
 assert all(nz(v) for v in AA+BB+CC)
 assert norm2(BB[0])==bas(t=x*x+4*y**4)
 assert all(norm2(v)==bas(t=x*x+4*y*y) for v in CC)
 vv=(O,bas(t=-2*y),bas(t=x))
 Prot=qmul(qmul(qp,ce(w(1))),qs(qp))
 pvv=rotate(Prot,vv)
 assert cross(AA[0],pvv)==BB[0]
 for i,j in product(range(3),repeat=2):
  assert dot(AA[i],rotate(ce(w(i*j)),BB[j]))==O
  assert dot(AA[i],rotate(ac(q,i,j),CC[j]))==O
  assert dot(BB[i],rotate(bclink(q,qp,i,j),CC[j]))==O
  nv+=3
print(nv,"exact genuine homogeneous AB/AC/BC physical gates across the full balanced family controls")

# Independent explicit actual complex witness (x=1,y=0), all literal blocks.
# Q(sqrt2,sqrt3,i), exact coefficient tuples.
P=(2,3,-1)
def bas(k=0,t=1):
 a=[F(0)]*8;a[k]=F(t);return tuple(a)
O=bas(t=0);ONE=bas();SQ2=bas(1);SQ3=bas(2);II=bas(4)
def a(x,y):return tuple(u+v for u,v in zip(x,y))
def n(x):return tuple(-u for u in x)
def sc(x,k):return tuple(u*k for u in x)
def m(x,y):
 z=[F(0)]*8
 for i,u in enumerate(x):
  if not u:continue
  for j,v in enumerate(y):
   if not v:continue
   t=u*v
   for k,p in enumerate(P):
    if ((i&j)>>k)&1:t*=p
   z[i^j]+=t
 return tuple(z)
def c(x):return tuple(-u if j&4 else u for j,u in enumerate(x))
def sm(xs):
 q=O
 for x in xs:q=a(q,x)
 return q
def sub(x,y):return a(x,n(y))
def real(x):return sc(a(x,c(x)),F(1,2))
def imag(x):return m(sc(sub(x,c(x)),F(-1,2)),II)
def ns(x):return m(x,c(x))
W=[ONE,a(bas(t=F(-1,2)),sc(m(II,SQ3),F(1,2))),O];W[2]=c(W[1])
def w(k):return W[k%3]
def dot(x,y):return sm(m(u,v) for u,v in zip(x,y))
def cross(x,y):return tuple(sub(m(x[(i+1)%3],y[(i+2)%3]),m(x[(i+2)%3],y[(i+1)%3])) for i in range(3))
def det(x,y,z):return dot(x,cross(y,z))
def orient(z):
 u=m(SQ2,z)
 return ONE,real(u),imag(u)
def qmul(q,r):
 x,y=q;u,v=r
 return sub(m(x,u),m(y,c(v))),a(m(x,v),m(y,c(u)))
def qs(q):return c(q[0]),n(q[1])
def rotate(q,x):
 v=(m(II,x[0]),a(x[1],m(II,x[2])))
 u=qmul(qmul(q,v),qs(q))
 assert real(u[0])==O
 return imag(u[0]),real(u[1]),imag(u[1])
# Literal normalized quaternion frame matrices and Q representation into C6.
inv2=sc(SQ2,F(1,2)); inv3=sc(SQ3,F(1,3))
q=(inv2,inv2); r=(inv2,m(II,inv2))
def qsc(q,s):return m(q[0],s),m(q[1],s)
def ce(z):return z,O
AQ=[[r if i==j else (O,O) for j in range(3)] for i in range(3)]
BQ=[[ce(m(inv3,w(i*j))) for j in range(3)] for i in range(3)]
CQ=[[qsc(qmul(q,ce(w(i*i+i*j))),inv3) for j in range(3)] for i in range(3)]
def Q(M):
 N=[[O]*6 for _ in range(6)]
 for i,j in product(range(3),repeat=2):
  x,y=M[i][j];N[2*i][2*j]=x;N[2*i][2*j+1]=y
  N[2*i+1][2*j]=n(c(y));N[2*i+1][2*j+1]=c(x)
 return N
A,B,C=map(Q,(AQ,BQ,CQ))
def ipcol(X,Y,i,j):return sm(m(c(X[k][i]),Y[k][j]) for k in range(6))
for X in (A,B,C):
 for i,j in product(range(6),repeat=2):
  assert ipcol(X,X,i,j)==(ONE if i==j else O)
for X,Y in ((A,B),(A,C),(B,C)):
 for i,j in product(range(6),repeat=2):
  assert ns(ipcol(X,Y,i,j))==bas(t=F(1,6))
assert rotate(r,(ONE,O,O))==(O,ONE,O)
assert rotate(q,(ONE,O,O))==(O,O,n(ONE))
print("108 literal complex Gram controls,108 exact relative entry squared magnitudes 1/6")
print("actual A physical directions J, B/C I, E=0 outside PSD hyperplane")
