#!/usr/bin/env python3
"""Exact full-support repeated-row balanced-component slice exclusion controls."""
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

# Polynomials in (A,B,x,y,z) with exact multiquadratic complex coefficients.
P=(2,3,5,7,-1)
ZERO=(0,)*5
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
AA,BB,xx,yy,zz=[pv(i) for i in range(5)]
# B²=3/4-A² reduction for the exact normalized circle.
def red(f):
 out={}
 for k,v in f.items():
  l=list(k);kk=l[1]//2;l[1]%=2
  term=pm({tuple(l):v},pp(ps(pc(bas(t=F(3,4))),pp(AA,2)),kk))
  out=pa(out,term)
 return out
def eq(f,g):assert red(ps(f,g))=={}
q=(pc(inv2),pc(inv2));r=(pa(pc(sc(inv2,F(-1,2))),psc(AA,II)),pa(pc(sc(inv2,F(-1,2))),psc(BB,II)))
U=[q,q,r]
n0=(xx,yy,zz);n1=(pn(zz),yy,xx)
assert prot(pqs(q),n0)==n1
def g(p,j):
 return psc(psm(psc(U[k][0],w(k*(j-p))) for k in range(3)),inv3),psc(psm(psc(U[k][1],w(-k*(p+j))) for k in range(3)),inv3)
NN={p:pcross(n0,prot((pc(w(-p)),{}),n0)) for p in (1,2)}
M={j:pcross(n1,prot((pc(w(-j)),{}),n1)) for j in (1,2)}
L={(p,j):pdot(NN[p],prot(g(p,j),M[j])) for p,j in product((1,2),repeat=2)}
eq(L[1,1],L[2,2]);eq(L[1,2],L[2,1])
P0=psm(pp(v,2) for v in n0);p=pm(xx,zz);Y2=pp(yy,2);D=ps(prsc(pp(AA,2),8),pc(bas(t=3)))
S0=ps(pm(pm(AA,ps(xx,zz)),ps(P0,p)),pm(pm(BB,pa(xx,zz)),pa(P0,p)))
eq(pa(L[1,1],L[1,2]),psc(pm(yy,S0),sc(SQ2,F(-3,2))))
E=pa(pm(D,pa(pm(Y2,P0),prsc(pp(p,2),5))),pm(p,psm([prsc(pm(pm(AA,BB),ps(pp(xx,2),pp(zz,2))),16),prsc(P0,18),prsc(Y2,-6)])))
eq(ps(L[1,2],L[1,1]),prsc(E,F(-1,8)))
# Exact squared sign identity with general P0.
ss=pa(pp(xx,2),pp(zz,2))
lhs=ps(pm(pp(AA,2),pm(pp(ps(xx,zz),2),pp(ps(P0,p),2))),pm(pp(BB,2),pm(pp(pa(xx,zz),2),pp(pa(P0,p),2))))
rhs=ps(pm(ps(pp(AA,2),pp(BB,2)),pa(pm(ss,pa(pp(P0,2),pp(p,2))),prsc(pm(P0,pp(p,2)),4))),prsc(pm(pm(pa(pp(AA,2),pp(BB,2)),p),psm([pm(ss,P0),pp(P0,2),pp(p,2)])),2))
eq(lhs,rhs)
# Degenerate projection phase factors and lower positive real coefficients.
ap=pa(pc(sc(m(SQ3,inv2),F(1,2))),psc(AA,m(II,inv3)))
bp=pa(pc(sc(m(SQ3,inv2),F(1,2))),psc(BB,m(II,inv3)))
eq(pre(pm(ap,pconj(bp))),pa(pc(bas(t=F(3,8))),prsc(pm(AA,BB),F(1,3))))
eq(pim(pm(ap,pconj(bp))),psc(ps(AA,BB),sc(inv2,F(1,2))))
eq(pre(pm(ap,bp)),ps(pc(bas(t=F(3,8))),prsc(pm(AA,BB),F(1,3))))
eq(pim(pm(ap,bp)),psc(pa(AA,BB),sc(inv2,F(1,2))))
print("4 quartic gate combinations, exact squared sign and4 degenerate phase coefficient identities")
# Exact abstract point with all three anchor imbalances nonzero.
q=(inv2,inv2);r=(a(sc(inv2,F(-1,2)),m(II,sc(SQ3,F(1,2)))),sc(inv2,F(-1,2)));U=[q,q,r]
def H(p,j):
 return (m(inv3,sm(m(U[k][0],w(k*(j-p))) for k in range(3))),
         m(inv3,sm(m(U[k][1],w(-k*(p+j))) for k in range(3))))
for p,j in product(range(3),repeat=2):
 h=H(p,j);assert qn(h)==ONE and ns(h[0])==bas(t=F(5,8)) and ns(h[1])==bas(t=F(3,8))
L,R,Z,S,MB=dephase(H);L,R,Z,S,MC=dephase(lambda p,j:qs(H(j,p)))
assert sc(sm(MB),F(1,3))==a(bas(t=F(1,2)),sc(SQ2,F(1,8)))
assert sc(sm(MC),F(1,3))==sub(bas(t=F(1,2)),sc(SQ2,F(1,8)))
assert all(ns(u[0])!=O and ns(u[1])!=O for u in U)
print("exact all-three-imbalance point: 1/8,sqrt2/8,sqrt2/8; 27 abstract flat/dephase entries")
# Balanced endpoints A²=B²=3/8, all actual orientation gates.
for sa,sb in product((-1,1),repeat=2):
 A0=sc(m(SQ2,SQ3),F(sa,4));B0=sc(m(SQ2,SQ3),F(sb,4))
 U=[q,q,(a(sc(inv2,F(-1,2)),m(II,A0)),a(sc(inv2,F(-1,2)),m(II,B0)))]
 AX=[(O,real(m(u[0],u[1])),imag(m(u[0],u[1]))) for u in U]
 for i,j in product(range(3),repeat=2):
  assert dot(AX[i],rot_raw(ce(w(i*j)),axis))==O
  assert dot(AX[i],rot_raw(qm(U[i],ce(w(i*j))),axis))==O
  assert dot(axis,rot_raw(H(i,j),axis))==O
  assert nz(AX[i])
print("4 balanced endpoint profiles,108 exact actual physical gates")
