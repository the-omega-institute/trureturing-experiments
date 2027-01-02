#!/usr/bin/env python3
"""Exact new-core scalar and literal polynomial checks; no numerical eigensolver/SDP."""
from fractions import Fraction as F
from itertools import permutations,product
from collections import defaultdict
import sympy as s
# exact root and density interval checks
def mu3(x):return x**3-3*x*x+2*x-F(2,9)
def mu4(x):return x**3-4*x*x+4*x-F(8,9)
L=(F(2586,1000),F(2587,1000))
R=[(F(a,1000),F(b,1000))for a,b in [(138,139),(764,765),(2096,2097)]]
assert all(mu3(a)*mu3(b)<0 for a,b in R)
assert R[0][1]<R[1][0]<R[1][1]<R[2][0]
assert mu4(L[0])<0<mu4(L[1])
assert mu4(0)<0<mu4(F(2,3)) and mu4(2)<0
assert L[0]>2
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):
 v=[a*b for a in x for b in y];return min(v),max(v)
def scale(x,c):return mul(x,(c,c))
HH=[]
for T in R:
 C=add(L,(-F(2),-F(2)))
 G=add(add(mul(T,T),mul(add(L,(-F(10,3),-F(10,3))),T)),add(mul(C,C),scale(add(L,(-F(3),-F(3))),F(1,3))))
 D=add(T,add(scale(L,F(2)),(-F(3),-F(3))))
 assert D[0]>0
 HH.append(scale(mul(G,(1/D[1],1/D[0])),F(3)))
assert HH==[(F(180841,1156500),F(4201,26250)),(F(326073,1469500),F(332893,1468000)),(F(4547181,2135500),F(82909,38800))]
assert 0<HH[0][0]<HH[0][1]<HH[1][0]<HH[1][1]<HH[2][0]<HH[2][1]
l,x,y,z=s.symbols('l x y z',real=True);c=l-2;d=2*l-3
b=l-s.Rational(10,3);e=c**2+(l-3)/3
g=lambda x:x**2+b*x+e
assert s.factor(g(x)*(y+d)-g(y)*(x+d)-(x-y)*(x*y+d*(x+y)+b*d-e))==0
assert s.expand((2-3*z+z*z)+d*(3-z)+b*d-e-(l-z)**2)==0
assert s.expand((x-l)*(x*x+(l-4)*x+c*c)-(x**3-4*x*x+4*x-s.Rational(8,9)))==-(l**3-4*l*l+4*l-s.Rational(8,9))
# low-order selected expectations from singleton relations
t1=l-2;t2=(3*l-8)/9;t3=(3*l-10)/27
m1=4*t1;m2=4*t1+12*t2;m3=8*t1+24*t2+24*t3
assert s.expand(m3-4*m2+4*m1-s.Rational(8,9)*(3*l-4))==0

# exact noncommutative projective-word identities
def red(w):
 v=[]
 for j in w:
  if not v or v[-1]!=j:v.append(j)
 return tuple(v)
def norm(p):
 out=defaultdict(lambda:0)
 for w,c in p.items():out[red(w)]+=c
 return {w:s.expand(c)for w,c in out.items()if s.expand(c)!=0}
def plus(*a):
 r=defaultdict(lambda:0)
 for p in a:
  for w,c in p.items():r[w]+=c
 return norm(r)
def scaleP(p,c):return norm({w:x*c for w,x in p.items()})
def mulP(p,q):
 r=defaultdict(lambda:0)
 for w,a in p.items():
  for z,b in q.items():r[w+z]+=a*b
 return norm(r)
one={():s.S(1)}
def X(i):return {(i,):s.S(1)}
def S(J):return { (i,):s.S(1)for i in J}
def sq(p):return mulP(p,p)
def cb(p):return mulP(p,sq(p))
def eij(i,j):return {(i,j,i):s.S(1),(i,):-s.Rational(1,3)}
for J in [tuple(range(3)),tuple(range(4))]:
 A=S(J);k=len(J)
 mu=plus(cb(A),scaleP(sq(A),-k),scaleP(A,2 if k==3 else 4),scaleP(one,-s.Rational(2,9)if k==3 else -s.Rational(8,9)))
 FF=plus({w:s.S(1)for w in permutations(J,3)},scaleP({w:s.S(1)for w in permutations(J,2)},-1 if k==3 else -2),scaleP(A,s.Rational(2,3)if k==3 else 2),scaleP(one,-s.Rational(2,9)if k==3 else -s.Rational(8,9)))
 assert mu==plus(FF,*[eij(i,j)for i,j in permutations(J,2)])
P=X(3);A=S(range(3));q=plus(P,scaleP(one,-s.Rational(1,3)))
SP=plus(A,P)
pS=plus(sq(SP),scaleP(SP,l-4),scaleP(one,c*c))
gA=plus(sq(A),scaleP(A,l-s.Rational(10,3)),scaleP(one,c*c+(l-3)/3))
assert pS==plus(gA,mulP(A,q),mulP(q,A),scaleP(q,l-3))
for i,j,k in permutations(range(3),3):
 E=eij(i,j)
 assert mulP(E,X(i))==E
 assert mulP(E,X(j))==mulP(X(i),eij(j,i))
 assert mulP(mulP(E,X(k)),X(i))==plus(mulP(mulP(X(i),X(j)),eij(i,k)),scaleP(eij(i,k),-s.Rational(1,3)),scaleP(E,s.Rational(1,3)))
 # all immediate terminal ABA reductions used by induction
 assert plus(mulP(mulP(X(j),X(k)),X(j)),scaleP(X(j),-s.Rational(1,3)))==eij(j,k)

# commutative holonomy characteristic identity, exact symbolic product
u=s.sqrt(3)/3;H=s.symbols('H',nonzero=True)
G=s.Matrix([[1,u,u],[u,1,u*H],[u,u/H,1]])
C=G**3-3*G**2+2*G-s.Rational(2,9)*s.eye(3)-(u**3*(H+1/H)-s.Rational(2,9))*s.eye(3)
assert all(s.simplify(v)==0 for v in C)
assert s.simplify(G.det()-u**3*(H+1/H))==0
assert s.simplify(G[:2,:2].det())==s.Rational(2,3)
# Local compression from actual pair/sum identities:
# X μ3(A) X = X(YZ+ZY)X - 2X/9, after pair reductions.
def pairred(w):
 v=red(w);c=s.S(1)
 while any(v[i]==v[i+2]for i in range(len(v)-2)):
  j=next(i for i in range(len(v)-2)if v[i]==v[i+2]);v=red(v[:j]+v[j+2:]);c/=3
 return v,c
def pairnorm(p):
 r=defaultdict(lambda:0)
 for w,c in p.items():
  q,a=pairred(w);r[q]+=a*c
 return {w:s.expand(c)for w,c in r.items()if s.expand(c)!=0}
A=S(range(3));mu=plus(cb(A),scaleP(sq(A),-3),scaleP(A,2),scaleP(one,-s.Rational(2,9)))
assert pairnorm(mulP(mulP(X(0),mu),X(0)))=={(0,1,2,0):s.S(1),(0,2,1,0):s.S(1),(0,):-s.Rational(2,9)}
# Vandermonde moments: sum of roots=3, quadratic symmetric sum=2 -> total squared sum=5.
assert s.expand((x+y+z)**2-2*(x*y+y*z+z*x)-(x*x+y*y+z*z))==0
print('PASS exact root brackets, disjoint density intervals, divided difference, selected moments')
print('PASS exact literal cubic reductions, density expansion, pair transport identities, holonomy Cayley-Hamilton and local compression')
print('Density intervals:',HH)
