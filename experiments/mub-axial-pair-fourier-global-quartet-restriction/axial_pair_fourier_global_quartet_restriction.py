#!/usr/bin/env python3
"""Exact axial pair Fourier-family bridge and global axial incidence controls."""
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




def qadd(x,y):return a(x[0],y[0]),a(x[1],y[1])
def qsum(L):
 z=(O,O)
 for v in L:z=qadd(z,v)
 return z
def rawblock(q):
 x,y=q
 return [[m(SQ2,x),m(SQ2,y)],[n(m(SQ2,c(y))),m(SQ2,c(x))]]
def H(A,B):
 blocks={(i,j):rawblock(qm(qm(qs(A[i]),ce(w(i*j))),B[j])) for i,j in product(range(3),repeat=2)}
 return [[blocks[i,j][a0][b0] for j,b0 in product(range(3),range(2))] for i,a0 in product(range(3),range(2))]
def reverse_second(H):
 return [[H[2*i+a0][2*((-j)%3 if b0 else j)+b0] for j,b0 in product(range(3),range(2))] for i,a0 in product(range(3),range(2))]
def CRT(H):
 return [[H[2*((2*k)%3)+k%2][2*(l%3)+l%2] for l in range(6)] for k in range(6)]
def jaming(d):
 # Equation(3): F6 times d_(k mod3) on odd columns, with d0=1.
 return [[m(sc(w(2*k*l),-1 if k*l%2 else 1),d[k%3] if l%2 else ONE) for l in range(6)] for k in range(6)]
def check_complex(H):
 for i,j in product(range(6),repeat=2):
  assert ns(H[i][j])==ONE
  assert sm(m(c(H[k][i]),H[k][j]) for k in range(6))==(bas(t=6) if i==j else O)
phase=[ONE,II,w(1),a(bas(t=F(3,5)),sc(II,F(4,5))),a(bas(t=F(-5,13)),sc(II,F(12,13)))]
# All-B-axis branch, arbitrary unit transverse phases in A representatives.
for zs in product(phase[:3],phase[2:4],phase):
 A=[(inv2,m(inv2,z)) for z in zs];B=[ce(ONE)]*3;H0=H(A,B);check_complex(H0)
 K=reverse_second(H0)
 for i,a0,j,b0 in product(range(3),range(2),range(3),range(2)):
  if a0:K[2*i+a0][2*j+b0]=m(zs[i],K[2*i+a0][2*j+b0])
  if b0:K[2*i+a0][2*j+b0]=m(n(c(zs[0])),K[2*i+a0][2*j+b0])
  assert K[2*i+a0][2*j+b0]==m(sc(w(i*j),-1 if a0*b0 else 1),m(zs[i],c(zs[0])) if b0 else ONE)
 assert CRT(K)==jaming([ONE,m(zs[2],c(zs[0])),m(zs[1],c(zs[0]))])
print("30 all-axial physical pairs,1080 exact Fourier entry identifications")
# Partial axial branch, A all J after tracked gauge, exceptional B0 in I,K plane.
A=[(inv2,m(II,inv2))]*3
for d in phase:
 B=[(real(d),imag(d)),ce(ONE),ce(ONE)];H0=H(A,B);check_complex(H0)
 K=reverse_second(H0)
 for i,a0,j,b0 in product(range(3),range(2),range(3),range(2)):
  z=K[2*i+a0][2*j+b0]
  if a0:z=m(II,z)
  if b0:z=m(II,z)
  if j==0:z=m(c(d),z)
  if a0:z=m(m(d,d),z)
  K[2*i+a0][2*j+b0]=z
  assert z==m(sc(w(i*j),-1 if a0*b0 else 1),m(d,d) if a0 and j else ONE)
 J0=jaming([ONE,m(d,d),m(d,d)]);assert CRT(K)==[[J0[j][i] for j in range(6)] for i in range(6)]
print("5 partial-axial physical pairs,180 exact transposed Fourier entry identifications")
# Tracked row modulation, column shift, and global complex rotation for arbitrary exceptional index.
for p0,l in product(range(3),phase):
 d=phase[-1];B=[(real(d),imag(d)),ce(ONE),ce(ONE)]
 # inverse gauge: common left row ω^(i p0) conj(l), reorder B columns j->j-p0.
 AA=[qm(ce(m(w(i*p0),c(l))),A[i]) for i in range(3)]
 BB=[qm(ce(c(l)),B[(j-p0)%3]) for j in range(3)]
 M0=H(AA,BB);M1=H(A,B)
 for i,a0,j,b0 in product(range(3),range(2),range(3),range(2)):
  assert M0[2*i+a0][2*((j+p0)%3)+b0]==M1[2*i+a0][2*j+b0]
print("15 inverse gauge panels,540 exact physical relative entries preserved")
# At most one rank-one rotated pair of transverse projective lines.
for z in phase:
 for i,k in [(0,1),(0,2),(1,2)]:
  for z2 in phase:
   vals=[real(m(II,m(m(c(z),z2),w(2*(k-i)*j)))) for j in range(3)]
   assert sum(v==O for v in vals)<=1
print("75 two-transverse rank profiles, nontrivial cubic ratio")
# Balanced partial axial propagation and global double-transverse phase controls.
for eps in product((-1,1),repeat=3):
 if eps[0]*eps[1]*eps[2]!=1:continue
 cnt=[1+e for e in eps]
 assert cnt==[2,2,2] or sorted(cnt)==[0,0,2]
# Nonconstant real/pure-imag row types give exactly one real nonzero term in correlation.
for eps in product((0,1),repeat=3):
 if len(set(eps))==1:continue
 A0=[m(bas(t=F(i+1,4)),II if eps[i] else ONE) for i in range(3)]
 terms=[m(A0[i],c(A0[(i+1)%3])) for i in range(3)]
 assert sum(real(z)!=O for z in terms)==1 and real(sm(terms))!=O
# x0,y0 signs; real rows => x2=conj x1, y2=conj y1. Quadrature contradiction.
def tr(X):return sm(m(X[(k+1)%3],c(X[k])) for k in range(3))
for e,d,sg,z in product((-1,1),(-1,1),(-1,1),phase):
 y=sc(m(II,z),sg)
 X=[bas(t=e),z,c(z)];Y=[bas(t=d),y,c(y)]
 assert a(tr(X),tr(Y))==sc(m(z,a(bas(t=e),sc(II,sg*d))),2)
 assert a(tr(X),tr(Y))!=O
print("4 balanced sign patterns,6 mixed real/imag patterns,40 quadrature trace identities")
# No axes, one exactly transverse side: exact constructive slope formula.
for t,rad in [(F(3,5),F(4,5)),(F(5,13),F(12,13)),(F(7,25),F(24,25))]:
 for z0 in phase:
  z1=sc(z0,rad);z2=n(c(z1));T=bas(t=t)
  A0=[(O,ONE,O),(T,real(z1),imag(z1)),(T,real(z2),imag(z2))]
  BB=[(sc(real(m(m(II,c(z1)),w(2*j))),-1/t),O,ONE) for j in range(3)]
  assert sm(B[0] for B in BB)==O
  for i,j in product(range(3),repeat=2):assert dot(A0[i],rot_raw(ce(w(i*j)),BB[j]))==O
print("15 one-transverse constructive slope profiles,135 actual physical gates")
