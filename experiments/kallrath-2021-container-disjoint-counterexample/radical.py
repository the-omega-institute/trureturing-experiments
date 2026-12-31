#!/usr/bin/env python3
import sympy as S
from itertools import combinations
b,q=S.symbols("b q",real=True)
P=[(2,0),(1,q),(2*(2-b*b)/b**2,4*q/b**2),(4/b**2-3,q*(4/b**2-1)),(-1,-q),(1,-q)]
r=[b-1,1,b-1,1,1,1]
def norm(p):return p[0]**2+p[1]**2
def reduce(f):
    num,den=S.fraction(S.together(f))
    return S.factor(S.rem(S.Poly(num,q),S.Poly(q*q-b*b+1,q)).as_expr()/den)
for i,p in enumerate(P):
    assert reduce(norm(p)-(b+1-r[i])**2)==0
T={(0,1):0,(0,2):4*(b-1)*(4+4*b+b*b-b**3)/b**2,
   (0,3):16*(b-1)*(b+1)/b**2,(0,4):8,(0,5):0,
   (1,2):0,(1,3):4*(b*b-2),(1,4):4*(b-1)*(b+1),(1,5):4*(b*b-2),
   (2,3):0,(2,4):8,(2,5):16*(b-1)*(b+1)/b**2,
   (3,4):0,(3,5):4*(3*b*b-4)/b**2,(4,5):0}
zeros=[]
for i,j in combinations(range(6),2):
    a,c=P[i],P[j]
    f=reduce(norm((a[0]-c[0],a[1]-c[1]))-(r[i]+r[j])**2)
    assert S.simplify(f-T[(i,j)])==0
    if f==0:zeros.append((i,j))
assert zeros==[(0,1),(0,5),(1,2),(2,3),(3,4),(4,5)]
assert S.Rational(5,2)**2*S.Rational(3,2)<12
print("six exact radial norms; fifteen exact pair slack polynomial identities")
print("six tangent pairs",zeros,"nine strict factors for 2<=b<=5/2")
print("PASS")
