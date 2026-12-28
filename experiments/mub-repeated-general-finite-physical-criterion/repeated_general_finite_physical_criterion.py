#!/usr/bin/env python3
"""Exact general repeated-row finite physical criterion and mixed example controls."""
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

# Polynomials in (alpha,beta,A,B,X,Y,Z) with exact multiquadratic complex coefficients.
RAD=(2,3,5,7,-1)
ZERO=(0,)*7
def pc(v):return {} if v==O else {ZERO:v}
def pv(j):
 k=list(ZERO);k[j]=1;return {tuple(k):ONE}
def pa(f,g):
 out=dict(f)
 for k,v in g.items():out[k]=a(out.get(k,O),v)
 return {k:v for k,v in out.items() if v!=O}
def pn(f):return {k:n(v) for k,v in f.items()}
def ps(f,g):return pa(f,pn(g))
def pm(f,g):
 out={}
 for k,v in f.items():
  for l,w0 in g.items():
   ll=tuple(x+y for x,y in zip(k,l));out[ll]=a(out.get(ll,O),m(v,w0))
 return {k:v for k,v in out.items() if v!=O}
def pp(f,k):
 z=pc(ONE)
 for _ in range(k):z=pm(z,f)
 return z
def psc(f,k):return pm(f,pc(k))
def prsc(f,k):return psc(f,bas(t=k))
def psm(L):
 z={}
 for f in L:z=pa(z,f)
 return z
def pconj(f):return {k:c(v) for k,v in f.items()}
def pre(f):return prsc(pa(f,pconj(f)),F(1,2))
def pim(f):return psc(prsc(ps(f,pconj(f)),F(-1,2)),II)
def pqm(q,r):
 x,y=q;u,v=r
 return ps(pm(x,u),pm(y,pconj(v))),pa(pm(x,v),pm(y,pconj(u)))
def pqs(q):return pconj(q[0]),pn(q[1])
def pqsc(q,z):return psc(q[0],z),psc(q[1],z)
def pdot(x,y):return psm(pm(u,v) for u,v in zip(x,y))
def pcross(x,y):return tuple(ps(pm(x[(i+1)%3],y[(i+2)%3]),pm(x[(i+2)%3],y[(i+1)%3])) for i in range(3))
def prot(q,x):
 v=(psc(x[0],II),pa(x[1],psc(x[2],II)))
 u=pqm(pqm(q,v),pqs(q));assert pre(u[0])=={}
 return pim(u[0]),pre(u[1]),pim(u[1])

AL,BE,AA,BB,XX,YY,ZZ=[pv(i) for i in range(7)]
def red(f):
 out={}
 for k,v in f.items():
  l=list(k);kb=l[1]//2;kB=l[3]//2;l[1]%=2;l[3]%=2
  term=pm(pm({tuple(l):v},pp(ps(pc(ONE),pp(AL,2)),kb)),pp(ps(pc(bas(t=F(3,4))),pp(AA,2)),kB))
  out=pa(out,term)
 return out
def eq(f,g):assert red(ps(f,g))=={}
def eqv(f,g):
 for x,y in zip(f,g):eq(x,y)
DEL=ps(pp(AL,2),pp(BE,2));TT=ps(pp(AA,2),pp(BB,2));KAP=prsc(pm(AL,BE),2)
Q0=(AL,BE)
def rows(A,B):return [Q0,Q0,(pa(prsc(AL,F(-1,2)),psc(A,II)),pa(prsc(BE,F(-1,2)),psc(B,II)))]
def pg(U,p,j):
 return psc(psm(psc(U[k][0],w(k*(j-p))) for k in range(3)),inv3),psc(psm(psc(U[k][1],w(-k*(p+j))) for k in range(3)),inv3)
def gates(U,n0,n1):
 NN={p:pcross(n0,prot((pc(w(-p)),{}),n0)) for p in (1,2)}
 MM={j:pcross(n1,prot((pc(w(-j)),{}),n1)) for j in (1,2)}
 return {(p,j):pdot(NN[p],prot(pg(U,p,j),MM[j])) for p,j in product((1,2),repeat=2)}
U0=rows(AA,BB)
# Intrinsic general repeated-row rebase spectral fraction identities.
def prebase(H):
 L=[pqs(H(p,0)) for p in range(3)];R=[pqm(pqs(H(0,j)),H(0,0)) for j in range(3)]
 z=pqm(pqm(L[1],H(1,1)),R[1])
 eq(pre(z[0]),pc(bas(t=F(-1,2))))
 S=[psc(v,sc(SQ3,F(2,3))) for v in (pim(z[0]),pre(z[1]),pim(z[1]))]
 return prsc(psm(pdot(S,prot(l,(pc(ONE),{},{}))) for l in L),F(1,6))
H=lambda p,j:pg(U0,p,j)
eq(prebase(H),psc(ps(pm(AA,pp(AL,3)),pm(BB,pp(BE,3))),inv3))
eq(prebase(lambda p,j:pqs(H(j,p))),psc(pn(pa(pm(AA,pp(AL,3)),pm(BB,pp(BE,3)))),inv3))
# Plane theorem.
n0=(pa(pm(AL,XX),pm(BE,ZZ)),{},pa(pn(pm(BE,XX)),pm(AL,ZZ)))
n1=(ps(pm(AL,XX),pm(BE,ZZ)),{},pa(pm(BE,XX),pm(AL,ZZ)))
eqv(prot(pqs(Q0),n0),n1)
G=gates(U0,n0,n1)
P0=pa(pp(XX,2),pp(ZZ,2));N0=ps(pm(pp(AL,2),pp(ZZ,2)),pm(pp(BE,2),pp(XX,2)))
C0=ps(pa(pc(bas(t=18)),prsc(pp(DEL,2),F(9,2))),prsc(pm(DEL,TT),6))
L0=prsc(ps(prsc(DEL,27),prsc(TT,20)),F(1,2));M0=prsc(pm(AA,BB),16)
br=psm([pm(C0,P0),pm(L0,ps(pp(XX,2),pp(ZZ,2))),prsc(pm(pm(M0,XX),ZZ),2)])
eq(ps(G[1,2],G[1,1]),prsc(pm(N0,br),F(-1,8)))
eq(ps(pp(C0,2),pa(pp(L0,2),pp(M0,2))),prsc(ps(pc(bas(t=128)),pm(ps(pc(ONE),pp(DEL,2)),pp(ps(prsc(DEL,3),prsc(TT,4)),2))),F(9,4)))
# Transverse transformed direction.
n1=({},YY,ZZ);n0=(pm(KAP,ZZ),YY,pm(DEL,ZZ))
eqv(prot(pqs(Q0),n0),n1)
G=gates(U0,n0,n1);P0=pa(pp(YY,2),pp(ZZ,2))
eq(pa(G[1,1],G[1,2]),prsc(pm(pm(pm(pm(AL,YY),ZZ),P0),ps(pm(pm(BB,AL),BE),pm(AA,pp(BE,2)))),6))
for sg in (-1,1):
 U1=rows(psc(AL,sc(SQ3,F(sg,2))),psc(BE,sc(SQ3,F(sg,2))))
 G=gates(U1,n0,n1);E=pa(pm(pa(pc(ONE),pp(KAP,2)),pp(ZZ,2)),pp(YY,2))
 eq(ps(G[1,2],G[1,1]),prsc(pm(pm(DEL,P0),E),F(-3,2)))
print("2 intrinsic spectral,2 in-plane,3 transverse symbolic identities including all signs")
# Exact plus/minus block quaternion formulas for 16 abstract repeated triples.
def qsm(L):return qsum2(L)
def qsum2(L):
 z=(O,O)
 for u in L:z=qadd(z,u)
 return z
def qip(X,Y):return qsum2(qm(qs(x),y) for x,y in zip(X,Y))
def vv(v,k):return [qsc(z,k) for z in v]
def vap(v,w):return [qadd(a0,b0) for a0,b0 in zip(v,w)]
def Qpair(p):return p
def plus_models(P,Q,R):
 V=qsc(qadd(qsc(R,SQ3),qm(P,Q)),bas(t=F(1,2)))
 W=qsc(qadd(qsc(Q,SQ3),qsc(qm(P,R),n(ONE))),bas(t=F(1,2)))
 Z=qsc(qadd(qsc(P,SQ3),qm(Q,R)),bas(t=F(1,2)))
 M=qsc(qadd(ce(SQ3),qsc(qm(qm(P,R),Q),n(ONE))),bas(t=F(1,2)))
 return V,W,Z,M
for a0,b0 in [(F(3,5),F(4,5)),(F(5,13),F(12,13)),(F(7,25),F(24,25)),(F(4,5),F(3,5))]:
 for A0,B0 in [(1,0),(0,1),(F(3,5),F(4,5)),(F(-5,13),F(12,13))]:
  q=(bas(t=a0),bas(t=b0));A0=sc(SQ3,F(A0,2));B0=sc(SQ3,F(B0,2))
  r=(a(bas(t=-a0/2),m(II,A0)),a(bas(t=-b0/2),m(II,B0)));U=[q,q,r]
  t0=m(II,w(2));P=ce(II);Q=qm(qm(q,P),qs(q));R=qsc(qm(qm(qm(P,qadd(q,qsc(r,bas(t=2)))),qs(P)),qs(q)),inv3)
  assert real(R[0])==O and real(R[1])==O and qn(R)==ONE
  F3=[[ce(m(inv3,w(i*j))) for i in range(3)] for j in range(3)]
  c1=[qm(U[i],F3[1][i]) for i in range(3)];c2=[qm(U[i],F3[2][i]) for i in range(3)]
  aplus=[ce(inv2),ce(inv2),ce(O)]
  bplus=[qm(qsc(qadd(F3[1][i],qm(F3[2][i],ce(w(1)))),inv2),ce(c(t0))) for i in range(3)]
  cplus=[qm(qsc(qadd(c1[i],qm(c2[i],ce(w(1)))),inv2),qs(qm(q,ce(t0)))) for i in range(3)]
  assert qip(aplus,bplus)==qsc(P,inv3)
  assert qip(aplus,cplus)==qsc(Q,inv3)
  assert qip(bplus,cplus)==qsc(R,inv3)
  V,W,Z,M=plus_models(P,Q,R);assert all(qn(h)==ONE for h in (V,W,Z,M))
  cc=m(SQ2,inv3)
  SA=[ce(ONE),ce(O)];FA=[ce(O),ce(ONE)]
  SB=[qsc(P,inv3),ce(cc)];FB=[ce(cc),qsc(P,inv3)]
  SC=[qsc(Q,inv3),qsc(V,cc)];FC=[ce(cc),qsc(qm(V,Q),inv3)]
  for s0,f0 in [(SA,FA),(SB,FB),(SC,FC)]:assert qip(s0,f0)==ce(O) and qip(s0,s0)==ce(ONE) and qip(f0,f0)==ce(ONE)
  for X,Y,h in [(FA,SB,ce(ONE)),(FA,SC,V),(FB,SA,ce(ONE)),(FB,SC,W),(FC,SA,ce(ONE)),(FC,SB,Z)]:assert qip(X,Y)==qsc(h,cc)
  for X,Y,h in [(FA,FB,P),(FA,FC,qm(V,Q)),(FB,FC,M)]:assert qip(X,Y)==qsc(h,inv3)
print("16 exact repeated abstract panels,240 plus/minus overlap identities")
# Repeated-block gate identities for arbitrary exact raw quaternion representatives.
from random import Random
rng=Random(71)
def rawq():
 while True:
  q=(a(bas(t=rng.randrange(-2,3)),sc(II,rng.randrange(-2,3))),a(bas(t=rng.randrange(-2,3)),sc(II,rng.randrange(-2,3))))
  if qn(q)!=O:return q
for _ in range(200):
 r0,r1=rawq(),rawq()
 p0=rng.choice([ce(II),(O,ONE),(O,II),(sc(II,F(3,5)),sc(II,F(4,5)))])
 h=qm(qs(r0),r1);g=qm(qm(qs(r0),p0),r1);u=rot_raw(r0,axis);v=rot_raw(r1,axis);pv=qimag(p0);NN0=m(qn(r0),qn(r1))
 for j in (0,1):
  actual=sub(a(ns(h[j]),sc(ns(g[j]),F(1,3))),sc(NN0,F(2,3)))
  de=sc(a(dot(u,v),m(dot(pv,u),dot(pv,v))),F(1 if j==0 else -1,3))
  assert actual==de
  cross0=real(m(g[j],c(h[j])));assert cross0==sc(dot(u,cross(pv,v)),F(1 if j==0 else -1,2))
print("200 exact repeated pair physical identity panels,800 component-mass/cross identities")
# Exact equilateral all-three-imbalance point and complete conic roots/fixed gate obstruction.
P=ce(II);Q=(sc(II,F(1,2)),sc(m(II,SQ3),F(-1,2)));R=(sc(II,F(1,2)),sc(m(II,SQ3),F(1,2)))
V,W,Z,M=plus_models(P,Q,R)
def lin(u,v):
 return (u,v)
def dot2(x,y):return sm(m(a0,b0) for a0,b0 in zip(x,y))
def add2(x,y):return tuple(a(a0,b0) for a0,b0 in zip(x,y))
p=(ONE,O);q=(bas(t=F(1,2)),sc(SQ3,F(-1,2)));r=(bas(t=F(1,2)),sc(SQ3,F(1,2)))
def K(u,v,p):return a(dot2(u,v),m(dot2(u,p),dot2(v,p)))
roots=[(bas(t=F(-3,2)),sc(SQ3,F(-1,6))),(bas(t=F(-1,2)),sc(SQ3,F(1,6))),(bas(t=F(-1,2)),sc(SQ3,F(5,6))),(bas(t=F(1,2)),sc(SQ3,F(-1,6)))]
expected=[F(19,12),F(-5,12),F(19,12),F(19,12)]
for v,k0 in zip(roots,expected):
 u=v;b0=add2(v,p);c0=add2(v,q);assert K(u,b0,p)==K(u,c0,q)==K(b0,c0,r)==bas(t=k0)
for sg in (-1,1):
 h=sc(m(SQ3,SQ5),F(2*sg,5));nA=(sc(h,F(-1,2)),ONE,m(h,sc(SQ3,F(1,6))))
 nB=(sc(h,F(1,2)),ONE,m(h,sc(SQ3,F(1,6))));nC=(O,ONE,m(h,sc(SQ3,F(-1,3))))
 mA=cross(nB,rot_raw(V,nC));mB=cross(nA,rot_raw(W,nC));mC=cross(nA,rot_raw(Z,nB))
 assert all(dot(z,z)==bas(t=F(243,100)) for z in [mA,mB,mC])
 assert dot(mA,rot_raw(P,mB))==bas(t=F(-243,100))
 assert dot(mA,rot_raw(qm(V,Q),mC))==bas(t=F(243,100))
 assert dot(mB,rot_raw(M,mC))==bas(t=F(-243,100))
print("4 exact equilateral conic roots,2 mixed candidates,6 nonzero fixed physical gates")
# Binary quadratic criterion exact discriminant equivalence and rank cases.
for a0,b0,c0 in product(range(-4,5),repeat=3):
 determinant=a0*c0-b0*b0
 if a0!=0:
  disc=b0*b0-a0*c0
  assert (determinant<=0)==(disc>=0)
 else:
  # Projective point (1,0) is always a root when a0=0.
  assert determinant<=0
print("729 exact binary quadratic determinant/discriminant checks")

# Literal physical reconstruction on a feasible balanced repeated-row endpoint.
q=(inv2,inv2);A0=sc(m(SQ2,SQ3),F(1,4));r=(a(sc(inv2,F(-1,2)),m(II,A0)),a(sc(inv2,F(-1,2)),m(II,A0)));U=[q,q,r]
def mm(X,Y):
 return [[qsum2(qm(X[i][k],Y[k][j]) for k in range(3)) for j in range(3)] for i in range(3)]
def diag(L):return [[L[i] if i==j else (O,O) for j in range(3)] for i in range(3)]
AR=[(bas(t=F(1,2)),m(II,m(al,be))) for al,be in U]
F3=[[ce(m(inv3,w(i*j))) for j in range(3)] for i in range(3)]
BR=[ce(ONE),ce(ONE),ce(w(1))];CR=BR
AQ=diag(AR);BQ=mm(F3,diag(BR));CQ=mm(mm(diag(U),F3),diag(CR))
# (Orbit symmetric + antisymmetric)/sqrt2 and the difference reconstruct literal columns.
for X in (AQ,BQ,CQ):
 i,j=(0,1) if X is AQ else (1,2)
 # ray frames at A0/A1 already same, B2/C2 include P-swap phase.
 plus=[qsc(qadd(X[k][i],X[k][j]),inv2) for k in range(3)]
 minus=[qsc(qadd(X[k][i],qsc(X[k][j],n(ONE))),inv2) for k in range(3)]
 for k in range(3):
  assert qsc(qadd(plus[k],minus[k]),inv2)==X[k][i]
  assert qsc(qadd(plus[k],qsc(minus[k],n(ONE))),inv2)==X[k][j]
def Q(M):
 N0=[[O]*6 for _ in range(6)]
 for i,j in product(range(3),repeat=2):
  x,y=M[i][j]
  N0[2*i][2*j]=x;N0[2*i][2*j+1]=y
  N0[2*i+1][2*j]=n(c(y));N0[2*i+1][2*j+1]=c(x)
 return N0
A,B,C=map(Q,(AQ,BQ,CQ))
NR=[[qn(z) for z in L for _ in range(2)] for L in (AR,BR,CR)]
def ipcol(X,Y,i,j):return sm(m(c(X[k][i]),Y[k][j]) for k in range(6))
for X,NN in zip((A,B,C),NR):
 for i,j in product(range(6),repeat=2):
  assert ipcol(X,X,i,j)==(NN[i] if i==j else O)
for i,j in ((0,1),(0,2),(1,2)):
 X,Y=(A,B,C)[i],(A,B,C)[j]
 for p,r in product(range(6),repeat=2):
  assert ns(ipcol(X,Y,p,r))==sc(m(NR[i][p],NR[j][r]),F(1,6))
print("108 exact raw complex Gram and108 relative norm controls, normalized physical entries 1/6")
