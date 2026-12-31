#!/usr/bin/env python3
import sympy as S
from fractions import Fraction as F
from itertools import product
H=S.Matrix([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]])
assert H*H.T==4*S.eye(4)
for a,j,k in product(range(4),repeat=3):
 assert sum(H[a,b]*H[j,b]*H[a,b]*H[k,b]for b in range(4))==4*(j==k)
C=S.Matrix([[H[i,b]*H[j,b]for i,j in ((1,2),(1,3),(2,3))]for b in range(4)])
assert C.T*C==4*S.eye(3)
print('literal Walsh contrast checks',4**3,'and coordinate-axis contrast Gram PASS')
# Derive exact Rodrigues scalar formulas modulo unit k and ||s||²=3.
a,b,c,x,y,z,t=S.symbols('a b c x y z t',real=True)
k=S.Matrix([a,b,c]);s=S.Matrix([x,y,z]);R=-s/2+S.Rational(3,2)*k*(k.dot(s))+t*k.cross(s)
g=S.groebner([a*a+b*b+c*c-1,x*x+y*y+z*z-3,4*t*t-3],a,b,c,x,y,z,t,domain=S.QQ)
def ck(lhs,rhs):assert g.reduce(S.expand(lhs-rhs))[1]==0,(lhs,rhs)
d=k.dot(s)
w=sum((e.cross(-e/2+S.Rational(3,2)*k*(k.dot(e))+t*k.cross(e)) for e in S.eye(3).columnspace()),S.zeros(3,1))
for j in range(3):ck(w[j],2*t*k[j])
ck(s.dot(R),-S.Rational(3,2)+S.Rational(3,2)*d*d)
ck((s-R).dot(w),0)
ck(s.dot(-R),S.Rational(3,2)-S.Rational(3,2)*d*d)
ck((s+R).dot(-w),-4*t*d)
ck(s.cross(-R).dot(-w),S.Rational(9,2)-S.Rational(3,2)*d*d)
assert S.expand((3-3*d*d-4*t*d)-2*(S.Rational(3,2)-S.Rational(3,2)*d*d-4*t*d))==S.expand(4*t*d)
print('Rodrigues identities and reversing orientation contradiction PASS')
# Spin quaternions: vector coordinates carry the same sqrt(3) factor.
Q=[(F(1,2),tuple(F(s,2)if a==i else F(0)for a in range(3)))for i in range(3)for s in (-1,1)]
counts={}
for p,q in product(Q,repeat=2):
 dot=p[0]*q[0]+3*sum(x*y for x,y in zip(p[1],q[1]))
 trace=4*dot*dot-1
 assert trace!=-1
 counts[dot]=counts.get(dot,0)+1
assert counts=={F(1):6,F(-1,2):6,F(1,4):24}
print('exact spin relative trace exclusion all',len(Q)**2,'pairs',counts)
