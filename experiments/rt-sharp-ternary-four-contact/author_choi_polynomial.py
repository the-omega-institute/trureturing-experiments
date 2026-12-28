#!/usr/bin/env python3
"""Symbolic polynomial certificate for exact generalized Choi witness."""
import sympy as S
from fractions import Fraction as F
from random import Random
r,u,v,w,x,y,z=S.symbols('r u v w x y z')
D=r*r-r+1;d=2*r*r-3*r+2
R0=d*x+y+r*r*z;R1=r*r*x+d*y+z;R2=x+r*r*y+d*z
P=R0*R1*R2-D*(x*R1*R2+y*R2*R0+z*R0*R1)
assert S.expand(P-P.subs({x:y,y:z,z:x},simultaneous=True))==0
rhs=(r-1)**2*((r*u-v)**2*(r*r*v+u)+w*D*D*(u*u-u*v+v*v))
assert S.expand(P.subs({x:w+u,y:w+v,z:w},simultaneous=True)-rhs)==0
rng=Random(290199)
N=zeros=0
def calc(r,x,y,z):
 D=r*r-r+1;d=2*r*r-3*r+2
 R=[d*x+y+r*r*z,r*r*x+d*y+z,x+r*r*y+d*z]
 return R[0]*R[1]*R[2]-D*(x*R[1]*R[2]+y*R[2]*R[0]+z*R[0]*R[1])
for r0 in [F(i,40) for i in range(1,40)]+[F(99,100)]:
 for _ in range(120):
  p=[F(rng.randrange(20),rng.randrange(1,9)) for _ in range(3)]
  if not any(p):p[0]=1
  idx=min(range(3),key=lambda i:p[i]);x0,y0,z0=p[(idx+1)%3],p[(idx+2)%3],p[idx]
  u0,v0,w0=x0-z0,y0-z0,z0
  D0=r0*r0-r0+1
  left=calc(r0,*p)
  right=(r0-1)**2*((r0*u0-v0)**2*(r0*r0*v0+u0)+w0*D0*D0*(u0*u0-u0*v0+v0*v0))
  assert left==right>=0
  expzero=(x0==y0==z0) if w0>0 else v0==r0*u0
  assert (left==0)==expzero
  N+=1
 for p in [(F(1),F(1),F(1)),(F(1),r0,F(0)),(F(0),F(1),r0),(r0,F(0),F(1))]:
  assert calc(r0,*p)==0;zeros+=1
print('PASS symbolic identity and cyclic invariance;',N,'exact nonnegative/equality controls',zeros,'exact intended zero rays')
