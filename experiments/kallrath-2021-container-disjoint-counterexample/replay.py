#!/usr/bin/env python3
import sympy as S
from itertools import combinations

e=S.symbols("e",real=True)
b=2+e
rt=S.sqrt(3)
x=S.acos(1/b)
y=2*S.asin((1+e)/b)
T=2*x+y+S.pi/3
def at0(f):return S.simplify(f.subs(e,0))
def vec(r,t):return S.Matrix([r*S.cos(t),r*S.sin(t)])
p2=vec(b,x);p3=vec(b,x+y);p5=vec(2,T)
n2=S.Matrix([S.Rational(1,2),rt/2])
n3=S.Matrix([-S.Rational(1,2),rt/2])
n5=-n2
assert (p2.subs(e,0)-2*n2).applyfunc(S.simplify)==S.zeros(2,1)
assert (p3.subs(e,0)-2*n3).applyfunc(S.simplify)==S.zeros(2,1)
assert (p5.subs(e,0)-2*n5).applyfunc(S.simplify)==S.zeros(2,1)
assert at0(S.diff(x,e))==1/(2*rt)
assert at0(S.diff(y,e))==1/rt
assert at0(S.diff(T,e))==2/rt
assert ((p2+p5).diff(e).subs(e,0)).applyfunc(S.simplify)==S.Matrix([2,0])
assert n3-n2==S.Matrix([-1,0])

# The exact containment sum: enumerate literal squared radial identities.
u,v=S.symbols("u v",real=True)
C=S.Matrix([u,v])
# large: |p2-C|^2 <= 4 -> 2p2.C >= b^2-4+|C|^2
# small: |p5-C|^2 <= b^2 -> 2p5.C >= 4-b^2+|C|^2
t=S.symbols('t',real=True)
assert S.trigsimp(vec(b,t).dot(vec(b,t))-b*b)==0
assert S.trigsimp(vec(2,t).dot(vec(2,t))-4)==0
assert S.expand((b*b-4+C.dot(C))+(4-b*b+C.dot(C)))==2*u*u+2*v*v
# Limit n2.v=1, n3.v>=1 gives u<=0; norm squared <= 2u <=0.
assert S.simplify(n3.dot(C)-n2.dot(C)+u)==0
assert n2.dot(S.zeros(2,1))==0

# Alternative cyclic order L,S,L,S,S,S. The ring is built with exact
# support-circle radii 2,b for L,S; neighboring increments x or z.
z=S.pi-2*x
assert S.simplify(4*x+2*z-2*S.pi)==0
assert S.simplify(4+b*b-4*b*S.cos(x)-b*b)==0
assert S.simplify(S.trigsimp(2*b*b*(1-S.cos(z))-4))==0
labels=[1,0,1,0,0,0]
mixed=sum(labels[i]!=labels[(i+1)%6] for i in range(6))
ss=sum(labels[i]==labels[(i+1)%6]==0 for i in range(6))
assert mixed==4 and ss==2
# Exact regular hexagon radius2 coordinates (x,y)=(X,sqrt(3)Y).
P=[(2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1)]
nonadj=0
for i,j in combinations(range(6),2):
    q=(P[i][0]-P[j][0])**2+3*(P[i][1]-P[j][1])**2
    if j-i in (1,5):
        assert q==4
    else:
        assert q in (12,16) and q>4
        nonadj+=1
assert nonadj==9
print("p2+p5 derivative",((p2+p5).diff(e).subs(e,0)).applyfunc(S.simplify))
print("alternative ring mixed/small-small edges",mixed,ss,"nonadjacent strict slacks",nonadj)
print("PASS exact algebraic derivative, limiting contradiction, six-ring closure")
