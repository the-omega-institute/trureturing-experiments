#!/usr/bin/env python3
"""Exact singleton common-S fourth extension and physical involution obstruction controls."""
from fractions import Fraction as F
from itertools import product
# Exact square-root quotient arithmetic, no floating point.
RAD=(2,3,5,7,-1);N=32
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
   for k,p in enumerate(RAD):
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
ROOTS=[ONE,a(bas(t=F(-1,2)),sc(m(II,SQ3),F(1,2))),O];ROOTS[2]=c(ROOTS[1])
def w(k):return ROOTS[k%3]
inv2=sc(SQ2,F(1,2));inv3=sc(SQ3,F(1,3))



def qadd(q,r):return a(q[0],r[0]),a(q[1],r[1])
def qsub(q,r):return sub(q[0],r[0]),sub(q[1],r[1])
def qsum(L):
 q=(O,O)
 for z in L:q=qadd(q,z)
 return q
def qcorr(L,j):return sm(m(L[k][j],c(L[(k+1)%3][j])) for k in range(3))
def cq(z):return z,O
J=(O,ONE);axis=(ONE,O,O);q0=(sc(SQ3,F(1,2)),bas(t=F(-1,2)));U=[q0,J,J]
from random import Random
rng=Random(251)
def rawq():
 return (a(bas(t=rng.randrange(-3,4)),sc(II,rng.randrange(-3,4))),a(bas(t=rng.randrange(-3,4)),sc(II,rng.randrange(-3,4))))
for _ in range(300):
 V=[rawq() for k in range(3)]
 W1=[qm(qs(U[k]),V[k]) for k in range(3)]
 D=qsub(W1[0],qm(qs(J),V[0]))
 dc=sub(sc(m(SQ3,V[0][0]),F(1,2)),sc(c(V[0][1]),F(3,2)))
 dd=a(sc(m(SQ3,V[0][1]),F(1,2)),sc(c(V[0][0]),F(3,2)))
 assert D==(dc,dd)
 assert sub(qcorr(W1,0),c(qcorr(V,1)))==a(m(dc,V[1][1]),m(c(dc),c(V[2][1])))
 assert sub(qcorr(W1,1),c(qcorr(V,0)))==n(a(m(dd,V[1][0]),m(c(dd),c(V[2][0]))))
 if V[0]!=(O,O):assert D!=(O,O)
print("300 exact fourth autocorrelation differences and nonzero delta controls")
# Scalar two-equal-support autocorrelation identity.
for k in range(3):
 for z0 in [w(k),m(II,w(k)),a(bas(t=F(3,5)),sc(II,F(4,5)))]:
  for t in (-2,0,3):
   m0=F(2,3);a0=a(bas(t=t),sc(II,F(1,7)));seq=[a0,sc(z0,m0),sc(c(z0),m0)]
   co=sm(m(seq[i],c(seq[(i+1)%3])) for i in range(3))
   assert co==a(sc(m(z0,z0),m0*m0),sc(c(z0),2*m0*t))
print("27 equal-modulus scalar correlation identities")
# All independent cubic component ratios, including zero component cases.
for r,s in product(range(3),repeat=2):
 l=(-2*(r+s))%3;t=(-2*(r-s))%3 # division by2 =2 mod3
 for q in [(inv2,inv2),(ONE,O),(O,ONE)]:
  V=[q0,q,(m(q[0],w(r)),m(q[1],w(s)))]
  VP=[qm(qm(cq(w(l*i)),V[i]),cq(w(t*i))) for i in range(3)]
  assert VP[1]==VP[2]
  assert [qm(qm(cq(w(l*i)),U[i]),cq(w(l*i))) for i in range(3)]==U
  for i,j in product(range(3),repeat=2):
   assert m(w(l*i),w(i*(j-l)))==w(i*j)
   assert qm(qm(cq(w(l*i)),U[i]),cq(w(i*(j+l))))==qm(U[i],cq(w(i*j)))
   assert qm(qm(cq(w(l*i)),V[i]),cq(w(i*(j+t))))==qm(VP[i],cq(w(i*j)))
print("27 ratio/pure modulation panels,729 exact frame gauge relations")
# Mixed repeated D row: A1,A2 axes I force same nonzero D1/D2 cross normal line.
def unitq(vals):
 den=sum(v*v for v in vals);assert den==1
 return (a(bas(t=vals[0]),sc(II,vals[1])),a(bas(t=vals[2]),sc(II,vals[3])))
count=0
for q in [(inv2,inv2),unitq([F(1,2)]*4),unitq([F(3,5),0,F(4,5),0]),unitq([0,F(5,13),0,F(12,13)])]:
 v0=rot_raw(qs(q),axis);assert not parallel(v0,axis)
 z1=rot_raw(cq(w(-1)),v0);z2=rot_raw(cq(w(-2)),v0)
 b1=cross(z1,z2);b2=cross(z2,z1)
 assert nz(b1) and b2==tuple(n(v) for v in b1)
 count+=1
print(count,"mixed repeated fourth orientation swap checks")
# Literal singleton physical triple, P row reflection acts on actual quaternion columns.
inv5=sc(SQ5,F(1,5))
def raw_trans(z,norm):return (norm,m(II,z))
ar=[raw_trans(a(ONE,II),SQ2),cq(ONE),cq(ONE)]
br=[raw_trans(a(n(ONE),II),SQ2)]*3
cr=[raw_trans(a(n(ONE),sc(II,2)),SQ5)]*3
AQ=[[ar[i] if i==j else (O,O) for j in range(3)] for i in range(3)]
BQ=[[qm(cq(m(inv3,w(i*j))),br[j]) for j in range(3)] for i in range(3)]
CQ=[[qm(qsc(qm(U[i],cq(w(i*j))),inv3),cr[j]) for j in range(3)] for i in range(3)]
# Synthetic repeated mixed prospective D, same orientation in orbit pair; shows exact P action.
VV=[q0,(inv2,inv2),(inv2,inv2)];DR=[cq(ONE),cq(ONE),cq(ONE)]
DQ=[[qm(qsc(qm(VV[i],cq(w(i*j))),inv3),DR[j]) for j in range(3)] for i in range(3)]
for X in (AQ,BQ,CQ,DQ):
 for i,j in product(range(3),repeat=2):
  assert X[-i%3][j]==X[i][-j%3]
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
# Constant-row chirp rebase of the singleton abstract triple, exact normalized gauge.
zeta=(bas(t=F(-1,2)),sc(SQ3,F(1,2)));g1=(bas(t=F(1,2)),sc(SQ3,F(-1,2)));g0=(bas(t=F(1,2)),sc(SQ3,F(1,2)))
k=(inv2,sc(m(II,inv2),-1));assert qm(qm(k,J),qs(k))==cq(II)
def H(p,j):return g0 if (p+j)%3==0 else g1
L=[qs(H(p,0)) for p in range(3)];RR=[qm(qs(H(0,j)),H(0,0)) for j in range(3)]
qprime=qm(cq(w(-1)),qm(k,qs(g1)))
assert ns(qprime[0])==ns(qprime[1])==bas(t=F(1,2))
Z=[cq(ONE),zeta,qs(zeta)]
for p,j in product(range(3),repeat=2):
 assert qm(qm(L[p],H(p,j)),RR[j])==Z[(p*j)%3]
 assert qm(k,L[p])==qm(cq(w(p*p)),qprime)
print("9 exact singleton-to-balanced-chirp rebase entries")
# Tetrahedral qubit axes, exact Bargmann products and phase-cycle contradiction.
tet=[tuple(sc(inv3,t) for t in signs) for signs in ((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))]
for i,j in product(range(4),repeat=2):assert dot(tet[i],tet[j])==bas(t=1 if i==j else F(-1,3))
def P2(v):
 x,y,z=v
 return [[sc(a(ONE,z),F(1,2)),sc(sub(x,m(II,y)),F(1,2))],[sc(a(x,m(II,y)),F(1,2)),sc(sub(ONE,z),F(1,2))]]
def mm2(X,Y):return [[sm(m(X[i][k],Y[k][j]) for k in range(2)) for j in range(2)] for i in range(2)]
for i,j,k in product(range(4),repeat=3):
 if len({i,j,k})<3:continue
 Q0=mm2(mm2(P2(tet[i]),P2(tet[j])),P2(tet[k]));tr=a(Q0[0][0],Q0[1][1])
 assert real(tr)==O and tr!=O
 # complement tetrahedron projectors also pure-imaginary Bargmann.
 Q0=mm2(mm2(P2(tuple(n(v) for v in tet[i])),P2(tuple(n(v) for v in tet[j]))),P2(tuple(n(v) for v in tet[k])))
 tr2=a(Q0[0][0],Q0[1][1]);assert real(tr2)==O and tr2!=O and imag(m(tr,c(tr2)))==O
for signs in product((-1,1),repeat=3):
 phase=m(m(sc(II,signs[0]),sc(II,signs[1])),sc(II,signs[2]));assert real(phase)==O and phase!=O
print("24 ordered tetrahedral Bargmann products (and complements),8 imaginary triangle sign cycles")
