#!/usr/bin/env python3
"""Exact clock-anchor invariant and rebase controls; no floating point."""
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
axis=(ONE,O,O); J=(O,ONE)
def qimag(q):return imag(q[0]),real(q[1]),imag(q[1])
def qadd(q,r):return a(q[0],r[0]),a(q[1],r[1])
def qsum(L):
 z=(O,O)
 for e in L:z=qadd(z,e)
 return z
def qeq(q,r):return q==r
def hfun(X,Y):
 return lambda p,j:(m(inv2,X[(p-j)%3]),m(inv2,Y[(p+j)%3]))
def dephase(H):
 L=[qs(H(p,0)) for p in range(3)];R=[qm(qs(H(0,j)),H(0,0)) for j in range(3)]
 D=lambda p,j:qm(qm(L[p],H(p,j)),R[j])
 z=D(1,1);assert real(z[0])==bas(t=F(-1,2)) and qn(z)==ONE
 Z=[ce(ONE),z,qs(z)]
 for p,j in product(range(3),repeat=2):assert D(p,j)==Z[(p*j)%3]
 S=tuple(m(sc(SQ3,F(2,3)),v) for v in qimag(z))
 assert dot(S,S)==ONE
 masses=[sc(a(ONE,dot(S,rot_raw(L[p],axis))),F(1,2)) for p in range(3)]
 return L,R,z,S,masses
for n0 in range(-20,21):
 T=F(n0,20);cu=(T-1)/2;cv=(-T-1)/2
 P=(2,3,1-cu*cu,1-cv*cv,-1)
 u=a(bas(t=cu),m(II,SQ5));v=a(bas(t=cv),m(II,SQ7))
 H=hfun([ONE,ONE,u],[ONE,ONE,v])
 L,R,Z,S,M=dephase(H)
 # ζ transverse coefficient = (Re(uv)-1)/2 + i(t-s)/2.
 expected=a(sc(sub(real(m(u,v)),ONE),F(1,2)),m(II,sc(sub(SQ7,SQ5),F(1,2))))
 assert Z[1]==expected
 m01=a(bas(t=F(1,2)),m(sc(SQ3,F(1,6)),sub(SQ7,SQ5)))
 D=sub(sc(SQ7,cu),sc(SQ5,cv))
 m2=a(bas(t=F(1,2)),m(sc(SQ3,F(1,6)),D))
 assert M==[m01,m01,m2]
 ap=sc(sm(M),F(1,3));SS=a(SQ5,SQ7)
 assert m(sc(m(SQ3,SS),12),sub(ap,bas(t=F(1,2))))==sc(sub(m(SS,SS),bas(t=3)),T)
 # Derivative of m1-m0 with respect to Im T has exact nonzero magnitude for interior traces.
 if -1<T<1:
  factor=-F(1,1)/(1-cu)-F(1,1)/(1-cv)
  derivative=sc(m(SQ3,real(Z[1])),-factor/3)
  assert derivative!=O
 # Opposite anchor dephase also exact.
 dephase(lambda p,j:qs(H(j,p)))
print("41 exact real trace rebases (both alternative anchors),738 dephase entries,41 mass identities")
# Literal rebase of T=1 witness, preserve actual complex ray columns.
P=(2,3,5,7,-1)
X=[ONE,ONE,II];Y=[ONE,ONE,n(ONE)]
H=hfun(X,Y);L,R,Z,S,M=dephase(H)
assert M==[sub(bas(t=F(1,2)),sc(SQ3,F(1,6)))]*2+[a(bas(t=F(1,2)),sc(SQ3,F(1,6)))]
def pure(v):return m(II,v[0]),a(v[1],m(II,v[2]))
k=qadd(ce(ONE),qsc(qm(ce(II),pure(S)),n(ONE)))
K=qn(k);assert K!=O
assert qm(k,Z)==qm(ce(w(1)),k)
inv6=sc(m(SQ2,SQ3),F(1,6))
def dft(x):return [m(inv6,sm(m(x[k0],w(i*k0)) for k0 in range(3))) for i in range(3)]
U=list(zip(dft(X),dft(Y)));rho=[sc(SQ5,F(1,6)),sc(SQ2,F(1,3)),sc(SQ2,F(1,3))]
AR=[(rho[i],m(II,m(al,be))) for i,(al,be) in enumerate(U)]
def mm(X,Y):
 return [[qsum(qm(X[i][k0],Y[k0][j]) for k0 in range(3)) for j in range(3)] for i in range(3)]
F3=[[ce(m(inv3,w(i*j))) for j in range(3)] for i in range(3)]
def diag(L):return [[L[i] if i==j else (O,O) for j in range(3)] for i in range(3)]
def adj(X):return [[qs(X[j][i]) for j in range(3)] for i in range(3)]
AU=diag(AR);BU=F3;CU=mm(diag(U),F3)
KL=[qm(k,l) for l in L];KR=[qm(k,qs(r)) for r in R]
common=mm(diag(KL),adj(F3))
BN=diag(KL);CN=mm(F3,diag(KR));AN=mm(mm(diag(KL),F3),diag([AR[-j%3] for j in range(3)]))
assert mm(common,BU)==BN and mm(common,CU)==CN
Atrans=mm(common,AU);assert [[Atrans[i][-j%3] for j in range(3)] for i in range(3)]==AN
for p in range(3):
 assert ns(KL[p][0])==m(K,M[p]);assert qn(KL[p])==K
def Q(M):
 N0=[[O]*6 for _ in range(6)]
 for i,j in product(range(3),repeat=2):
  x,y=M[i][j]
  N0[2*i][2*j]=x;N0[2*i][2*j+1]=y
  N0[2*i+1][2*j]=n(c(y));N0[2*i+1][2*j+1]=c(x)
 return N0
A,B,C=map(Q,(AN,BN,CN))
NR=[[m(K,qn(AR[-j%3])) for j in range(3) for _ in range(2)],[K]*6,[K]*6]
def ipcol(X,Y,i,j):return sm(m(c(X[k][i]),Y[k][j]) for k in range(6))
for X,NN in zip((A,B,C),NR):
 for i,j in product(range(6),repeat=2):
  assert ipcol(X,X,i,j)==(NN[i] if i==j else O)
for i,j in ((0,1),(0,2),(1,2)):
 X,Y=(A,B,C)[i],(A,B,C)[j]
 for p,r in product(range(6),repeat=2):
  assert ns(ipcol(X,Y,p,r))==sc(m(NR[i][p],NR[j][r]),F(1,6))
print("108 exact raw complex Gram and108 relative norm controls, normalized physical entries 1/6")
# All row/column permutations: exact normalizer gauge freedom, component swap only.
from itertools import permutations
count=0
for sigma,tau,chi in product(permutations(range(3)),repeat=3):
 s=(sigma[1]-sigma[0])%3;u=sigma[0];t=(tau[1]-tau[0])%3;v=tau[0];f=(chi[1]-chi[0])%3;d=chi[0]
 q=ce(ONE) if (s*t)%3==1 else J
 E=ce(ONE) if (s*f)%3==1 else J
 LL=[qm(q,ce(w(-s*v*i-u*v))) for i in range(3)]
 RB=[qm(ce(w(-u*t*j)),qs(q)) for j in range(3)]
 RC=[qm(ce(w(-u*f*j)),E) for j in range(3)]
 UU=[qm(qm(LL[i],U[sigma[i]]),qm(ce(w(s*d*i+u*d)),E)) for i in range(3)]
 swap=((s*t)%3!=1)!=((s*f)%3!=1)
 for i,j in product(range(3),repeat=2):
  assert qm(qm(LL[i],ce(w(sigma[i]*tau[j]))),RB[j])==ce(w(i*j))
  assert qm(qm(qm(LL[i],U[sigma[i]]),ce(w(sigma[i]*chi[j]))),RC[j])==qm(UU[i],ce(w(i*j)))
 for i in range(3):
  assert ns(UU[i][0])==ns(U[sigma[i]][int(swap)])
 count+=1
print(count,"normalizer permutation triples,3888 abstract gauge overlap identities")
