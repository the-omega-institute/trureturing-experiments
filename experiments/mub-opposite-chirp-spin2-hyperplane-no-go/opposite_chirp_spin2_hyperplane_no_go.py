#!/usr/bin/env python3
"""Exact controls of the physical E=0 hyperplane exclusion."""
from fractions import Fraction as F
from itertools import product
from random import Random
# Quadratic obstruction identity: B^2 = 4(A+1)(C+1).
for d,h in product((F(-1),F(-3,5),F(0),F(2,3),F(1)),repeat=2):
 A=3*d*d-1;B=-6*d*h;C=3*h*h-1
 assert B*B==4*(A+1)*(C+1)
 assert not (A==B==C==0)
# Exact cyclic-index statement (unit phase cosine duplicate => remaining ±1).
for j,k in product(range(3),repeat=2):
 if j==k:continue
 l=3-j-k
 assert (j+k-2*l)%3==0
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
# Each possible exception index and chirp offset.
count=0
for j0 in range(3):
 for i in range(3):
  b1=w(j0-i);b2=w(i-j0)
  if i==j0: assert b1==b2==ONE
  else:
   assert {b1,b2}=={w(1),w(2)}
   assert dot(orient(ONE),orient(b1))==O and dot(orient(ONE),orient(b2))==O
   assert cross(orient(b1),orient(b2))!=(O,O,O)
  for sigma in (-1,1):
   exps=[(-1-(j-i)**2+(sigma if j==j0 else 0))%3 for j in range(3)]
   if i!=j0:
    if sigma==-1:
     assert len(set(exps))==3
     assert det(*(orient(w(e)) for e in exps))!=O
    else:
     assert set(exps)=={1,2}
     assert all(dot(orient(ONE),orient(w(e)))==O for e in exps)
     assert cross(orient(w(1)),orient(w(2)))!=(O,O,O)
   count+=1
print(count,"exact relative exception/cubic-phase rank panels")
# Relative quaternion overlap phase and final nonparallel witness.
rng=Random(2929); count=0
for _ in range(96):
 t=F(rng.randint(1,9),rng.randint(1,9)); A=(1-t*t)/(1+t*t);B=2*t/(1+t*t)
 if not A or not B:continue
 q=(bas(t=A),bas(t=B));qp=qmul((II,O),qs(q))
 assert qp==qmul(q,(II,O))
 assert rotate(q,(ONE,O,O))==rotate(qp,(ONE,O,O))
 z=F(rng.randint(-9,9),rng.randint(1,9)); eta=a(bas(t=(1-z*z)/(1+z*z)),bas(4,2*z/(1+z*z)))
 assert ns(eta)==ONE
 v0=orient(eta);vq=rotate(q,v0);vp=rotate(qp,v0)
 cr=cross(vq,vp)
 assert dot(cr,cr)==bas(t=8)
 count+=1
print(count,"exact nonparallel R_q/R_q' magic-angle witnesses with cross norm squared 8")
