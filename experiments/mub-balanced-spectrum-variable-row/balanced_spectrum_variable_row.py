#!/usr/bin/env python3
"""Balanced Fourier variable row actual MUB witness and exact phase controls."""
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

inv6=sc(m(SQ2,SQ3),F(1,6))
X=[ONE,ONE,II]; Y=[ONE,ONE,n(ONE)]
def trace(x):return sm(m(x[(k+1)%3],c(x[k])) for k in range(3))
def dft(x):return [m(inv6,sm(m(x[k],w(i*k)) for k in range(3))) for i in range(3)]
assert trace(X)==ONE and trace(Y)==n(ONE)
A0,B0=dft(X),dft(Y);U=list(zip(A0,B0))
rho=[sc(SQ5,F(1,6)),sc(SQ2,F(1,3)),sc(SQ2,F(1,3))]
for i,(al,be) in enumerate(U):
 assert qn(U[i])==ONE
 assert ns(al)==bas(t=[F(5,6),F(1,3),F(1,3)][i])
 assert ns(m(al,be))==m(rho[i],rho[i])
# r=(rho, i alpha beta) makes actual A-axis transverse, parallel alpha beta J.
AR=[(rho[i],m(II,m(al,be))) for i,(al,be) in enumerate(U)]
axis=(ONE,O,O)
for i,(al,be) in enumerate(U):
 v=rot_raw(AR[i],axis);z=rot_raw(U[i],axis)
 assert not nz(cross(v,(O,real(m(al,be)),imag(m(al,be)))))
 assert v[0]==O and dot(v,z)==O and nz(v)
# Actual complex frames, raw A columns divided by positive sqrt(qn(r)).
AQ=[[AR[i] if i==j else (O,O) for j in range(3)] for i in range(3)]
BQ=[[ce(m(inv3,w(i*j))) for j in range(3)] for i in range(3)]
CQ=[[qsc(qm(U[i],ce(w(i*j))),inv3) for j in range(3)] for i in range(3)]
def Q(M):
 N0=[[O]*6 for _ in range(6)]
 for i,j in product(range(3),repeat=2):
  x,y=M[i][j]
  N0[2*i][2*j]=x;N0[2*i][2*j+1]=y
  N0[2*i+1][2*j]=n(c(y));N0[2*i+1][2*j+1]=c(x)
 return N0
A,B,C=map(Q,(AQ,BQ,CQ))
R=[qn(z) for z in AR for _ in range(2)]
NR=[R,[ONE]*6,[ONE]*6]
def ipcol(X,Y,i,j):return sm(m(c(X[k][i]),Y[k][j]) for k in range(6))
for X,NN in zip((A,B,C),NR):
 for i,j in product(range(6),repeat=2):
  assert ipcol(X,X,i,j)==(NN[i] if i==j else O)
for i,j in ((0,1),(0,2),(1,2)):
 X,Y=(A,B,C)[i],(A,B,C)[j]
 for p,r in product(range(6),repeat=2):
  assert ns(ipcol(X,Y,p,r))==sc(m(NR[i][p],NR[j][r]),F(1,6))
print("108 exact raw complex Gram and108 relative norm controls, normalized physical entries 1/6")
# Parametrize the real trace segment: X=(1,1,u), Y=(1,1,v), |u|=|v|=1.
# The formal quotient substitutions use u=c+i sqrt(1-c²) and v=d+i sqrt(1-d²).
for j in range(-20,21):
 T=F(j,20);cu=(T-1)/2;cv=(-T-1)/2
 P=(2,3,1-cu*cu,1-cv*cv,-1)
 u=a(bas(t=cu),m(II,SQ5));v=a(bas(t=cv),m(II,SQ7))
 X=[ONE,ONE,u];Y=[ONE,ONE,v]
 assert ns(u)==ns(v)==ONE
 assert trace(X)==bas(t=T) and trace(Y)==bas(t=-T)
 for i,(al,be) in enumerate(zip(dft(X),dft(Y))):
  assert ns(al)==bas(t=F(1,2)+T*(F(1,3) if i==0 else F(-1,6)))
  assert a(ns(al),ns(be))==ONE
  z=m(al,be);nA=(O,real(z),imag(z))
  assert nz(nA) and dot(nA,rot_raw((al,be),axis))==O
 for p,j0 in product(range(3),repeat=2):
  # raw sqrt3 times normalized Fourier coefficient = sum row component times omega/sqrt3
  aa=sm(m(al,w(i*(j0-p))) for i,al in enumerate(dft(X)))
  bb=sm(m(be,w(-i*(j0+p))) for i,be in enumerate(dft(Y)))
  assert ns(aa)==ns(bb)==bas(t=F(3,2))
 assert T**4+18*T*T+8*abs(T**3)<=27
print("41 rational real-trace slices, 123 exact row mass/orientation +369 Fourier balance controls")
# All orderings of the zero-trace cyclic unit ratios generate cubic chirps.
from itertools import permutations
for rr in permutations(range(3)):
 assert sum(rr)%3==0
 seq=(0,rr[0],(rr[0]+rr[1])%3)
 cand=[(e,t) for e in (1,2) for t in range(3) if all(seq[i]==(e*i*i+t*i)%3 for i in range(3))]
 assert len(cand)==1
print("6 zero-trace chirp permutations exact")
