#!/usr/bin/env python3
"""Exact multiquadratic replay of spin-2 Schur inertia on opposite-chirp branch."""
from fractions import Fraction as F
from itertools import product
from random import Random
# Q(sqrt2,sqrt3,i), monomials by bitmask.
P=(2,3,-1)
def bas(k=0,c=1):
 a=[F(0)]*8;a[k]=F(c);return tuple(a)
O=bas(c=0);ONE=bas();SQ2=bas(1);SQ3=bas(2);II=bas(4)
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
def cp(xs):
 q=ONE
 for x in xs:q=m(q,x)
 return q
def sub(x,y):return a(x,n(y))
def sign(k):return -1 if k%2 else 1
def real(x):
 assert x[4:]==(F(0),)*4
 return x
def ns(x):return m(x,c(x))
def dot(x,y):return sm(m(c(u),v) for u,v in zip(x,y))
def mat(A,B):return [[sm(m(A[i][k],B[k][j]) for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def trans(A):return list(zip(*A))
def dag(A):return [[c(x) for x in r] for r in trans(A)]
def outer(x,y):return [[m(u,v) for v in y] for u in x]
def matadd(A,B):return [[a(u,v) for u,v in zip(x,y)] for x,y in zip(A,B)]
def matsc(A,k):return [[m(u,k) for u in r] for r in A]
def frob(A,B):return dot([u for r in A for u in r],[u for r in B for u in r])
W=[ONE,a(bas(c=F(-1,2)),sc(m(II,SQ3),F(1,2))),O];W[2]=c(W[1])
def w(k):return W[k%3]
assert m(W[1],W[1])==W[2] and m(W[1],W[2])==ONE
inv2=sc(SQ2,F(1,2));inv3=sc(SQ3,F(1,3));inv6=m(inv2,inv3)
axis=(ONE,O,O);uplus=(O,inv2,n(m(II,inv2)));uminus=tuple(c(x) for x in uplus)
E={0:[[sc(inv6,2),O,O],[O,n(inv6),O],[O,O,n(inv6)]]}
for k,u in ((1,uplus),(-1,uminus)):
 E[k]=matsc(matadd(outer(axis,u),outer(u,axis)),inv2)
 E[2*k]=outer(u,u)
weights=[-2,-1,0,1,2];NN=[-2,-1,1,2]
for p,q in product(weights,repeat=2):assert frob(E[p],E[q])==(ONE if p==q else O)
def rep(R):
 return {(p,q):frob(E[p],mat(mat(R,E[q]),trans(R))) for p,q in product(weights,repeat=2)}
def rot_axis(z):
 zz=m(z,z);co=sc(a(zz,c(zz)),F(1,2));si=m(sc(sub(zz,c(zz)),F(-1,2)),II)
 return [[ONE,O,O],[O,co,n(si)],[O,si,co]]
Dw=rep(rot_axis(W[1])); Di=rep(rot_axis(II))
for p,q in product(weights,repeat=2):
 assert Dw[p,q]==(w(2*p) if p==q else O)
 assert Di[p,q]==(bas(c=sign(p)) if p==q else O)
G={n0:sc(sm(w(2*n0*i*i) for i in range(3)),F(1,3)) for n0 in NN}
ell={n0:sub(bas(c=sign(n0)),G[n0]) for n0 in NN}
en={n0: m(m(bas(c=sign(n0)),a(ONE,G[n0])),sc(c(ell[n0]),F(3,4))) for n0 in NN}
un={n0:sc(m(SQ3,sub(en[n0],ONE)),-2) for n0 in NN}
assert all(ns(ell[q])==bas(c=F(4,3)) and ns(en[q])==ONE for q in NN)
# Complex conjugate relation via normalized p-index relabel exact.
def transN(x,n0,p):
 return sc(cp([ell[n0], w(-2*n0*p*p), sm(cp([w(p*j-2*n0*j*j),x[j]]) for j in range(3))]),F(1,2))
def F3(x,p):return m(inv3,sm(m(w(p*j),x[j]) for j in range(3)))
rng=Random(2929)
def rand():return a(bas(c=rng.randint(-3,3)),bas(4,rng.randint(-3,3)))
def norm(x):return dot(x,x)
count=0;scount=0
for t in (F(1,5),F(1,3),F(1,2),F(2,3),F(3,4),F(1),F(4,3),F(2),F(3)):
 A=(1-t*t)/(1+t*t);B=2*t/(1+t*t)
 if not A or not B: continue
 co=A*A-B*B;si=2*A*B
 Rq=[[bas(c=co),O,bas(c=si)],[O,ONE,O],[bas(c=-si),O,bas(c=co)]]
 D=rep(Rq);Dp=rep(mat(rot_axis(II),trans(Rq)))
 assert all(Dp[p,q]==sc(D[p,q],sign(q)) for p,q in product(weights,repeat=2))
 for p,q in product(weights,repeat=2):
  assert dot([D[k,p] for k in weights],[D[k,q] for k in weights])==(ONE if p==q else O)
 for k in (-2,2):
  assert ns(D[0,k])==bas(c=6*A**4*B**4) and ns(D[0,k])!=O
  vv=m(un[k],D[0,k])
  assert ns(vv)==bas(c=72*A**4*B**4)
  # z_u=1, only C transformed nonzero weight y_k(0)=-conj(vv)/2.
  yneg=sc(c(vv),F(-1,2))
  witness=sm([sc(ns(yneg),2),m(vv,yneg),c(m(vv,yneg))])
  assert witness==bas(c=-36*A**4*B**4)
 def L(p,m0,j,n0):
  x=cp([D[m0,n0],bas(c=sign(n0)),w(-2*m0*p*j-2*n0*(p*p+j*j))])
  y=cp([D[m0,n0],sc(sm(w(2*n0*i*i+2*(n0*j-m0*p)*i) for i in range(3)),F(1,3))])
  return sub(x,y)
 for p,m0,j,n0 in product(range(3),weights,range(3),weights):
  x=L(p,m0,j,n0)
  if m0 and n0:
   val=cp([D[m0,n0],ell[n0],w(-2*m0*p*j-2*n0*(p*p+j*j))])
  elif m0 and not n0:
   val=m(D[m0,0],sub(w(m0*p*j),bas(c=int(p==0))))
  elif not m0 and n0:
   val=cp([D[0,n0],sub(sc(w(-2*n0*p*p),sign(n0)),G[n0]),w(-2*n0*j*j)])
  else:val=O
  assert x==val
  count+=1
 # Test exact transformed Schur form on B weight0 hyperplane x0(1)+x0(2)=0.
 for _ in range(2):
  X={(p,m0):rand() for p,m0 in product(range(3),weights)}
  X[2,0]=n(X[1,0])
  Y={(j,n0):rand() for j,n0 in product(range(3),weights)}
  def Pterm(Z0):
   return sm([sc(sm(ns(Z0[p,m0]) for p,m0 in product(range(3),NN)),2),
              sc(sm(ns(Z0[p,0]) for p in range(3)),3),
              n(ns(sm(Z0[p,0] for p in range(3))))])
  link=sm(cp([c(X[p,m0]),L(p,m0,j,n0),Y[j,n0]]) for p,m0,j,n0 in product(range(3),weights,range(3),weights))
  lhs=sm([Pterm(X),Pterm(Y),a(link,c(link))])
  Xp={(p,m0):X[(pow(m0%3,-1,3)*p)%3,m0] for p,m0 in product(range(3),NN)}
  Yp={(p,n0):transN([Y[j,n0] for j in range(3)],n0,p) for p,n0 in product(range(3),NN)}
  Y0=[F3([Y[j,0] for j in range(3)],p) for p in range(3)]
  rr=O
  for p in (1,2):
   x=[Xp[p,k] for k in NN]
   y=[Yp[p,k] for k in NN]
   Astarx=[sm(m(c(D[k,n0]),x[i]) for i,k in enumerate(NN)) for n0 in NN]
   cx=sm(m(c(D[k,0]),x[i]) for i,k in enumerate(NN))
   rr=sm([rr,sc(norm([a(y[i],Astarx[i]) for i in range(4)]),2),sc(ns(a(Y0[p],m(inv3,cx))),3),ns(cx)])
  xt=[Xp[0,k] if k else X[0,0] for k in weights]
  Dy=[sm(m(D[k,n0],Yp[0,n0]) for n0 in NN) for k in weights]
  zanti=m(inv2,sub(X[1,0],X[2,0]))
  rr=sm([rr,sc(norm([a(u,v) for u,v in zip(xt,Dy)]),2),sc(ns(zanti),3)])
  assert lhs==rr,(lhs,rr)
  scount+=1
print(count,"exact Schur entry identities,",scount,"exact hyperplane SOS quadratic controls")
print("exact weight basis, phase-conjugation relation, and nonzero +/-2 coupling verified")
