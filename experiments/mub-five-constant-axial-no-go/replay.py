#!/usr/bin/env python3
# Exact same-sign row formulas, low-side condition and five-edge obstruction.
import sympy as s
from fractions import Fraction as Q
from itertools import product
# Hamilton product through complex-pair real coordinates.
def qmul(a,b):
    x,y,z,w=a; u,v,p,q=b
    return (x*u-y*v-z*p-w*q,x*v+y*u+z*q-w*p,x*p-y*q+z*u+w*v,x*q+y*p-z*v+w*u)
def conj(a):return(a[0],-a[1],-a[2],-a[3])
c1,s1,c2,s2,u,v=s.symbols('c1 s1 c2 s2 u v')
A=c1*c2+s1*s2;B=c1*c2-s1*s2;C=s1*c2+c1*s2;D=s1*c2-c1*s2
actual=qmul(qmul((c1,0,0,s1),(u,v,0,0)),conj((c2,0,0,s2)))
assert all(s.expand(x-y)==0 for x,y in zip(actual,(A*u,B*v,C*v,D*u)))
# Cyclic imaginary area: direction is consistent under coordinate swap.
x0,x1,x2,y0,y1,y2=s.symbols('x0 x1 x2 y0 y1 y2')
xx=[x0,x1,x2]; yy=[y0,y1,y2]
area=sum(yy[i]*xx[(i+1)%3]-xx[i]*yy[(i+1)%3] for i in range(3))
ab=sum((B*yy[i])*(A*xx[(i+1)%3])-(A*xx[i])*(B*yy[(i+1)%3]) for i in range(3))
cd=sum((D*xx[i])*(C*yy[(i+1)%3])-(C*yy[i])*(D*xx[(i+1)%3]) for i in range(3))
assert s.expand(ab-A*B*area)==0 and s.expand(cd+C*D*area)==0
assert s.expand(area+((x1-x0)*(y2-y0)-(x2-x0)*(y1-y0)))==0
# Low-side exact polynomial and separation.
q,z,eps,x,y=s.symbols('q z eps x y')
F=9*z*z*(q-2)+3*q-2+eps*9*z*(1-q+z*z)
for e in [-1,1]:
    ff=F.subs(eps,e)
    assert s.expand(s.diff(ff,q)-3*(3*z*z-e*3*z+1))==0
    assert s.expand(ff.subs(q,s.Rational(1,3)+3*z*z)-(3*z-e)**2*(3*z*z-1))==0
assert s.expand((F.subs({eps:1,q:x+y,z:z})-F.subs({eps:-1,q:x+y,z:z}))-18*z*(1-x-y+z*z))==0
assert s.cancel((1-x)/(1+3*x)-s.Rational(1,3)+2*(3*x-1)/(3*(3*x+1)))==0
# Rational tests of the low-side upper bound on squares x=t^2,y=u^2.
panels=0
for i,j in product(range(1,29),repeat=2):
    t=Q(i,50);u=Q(j,50);x=t*t;y=u*u;z=t*u;q=x+y
    assert x<Q(1,3) and y<Q(1,3)
    assert q<=Q(1,3)+3*z*z
    for e in [-1,1]:
        f=9*z*z*(q-2)+3*q-2+e*9*z*(1-q+z*z)
        bound=(3*z-e)**2*(3*z*z-1)
        assert f<=bound<0
        panels+=1
# Exhaust distinct signed column comparisons and common-gauge chirp flips.
signs=list(product([-1,1],repeat=3))
def majority(a,b):
    return 1 if sum(x*y for x,y in zip(a,b))>0 else -1
gauge_panels=0
for a,b,c in product(signs,repeat=3):
    if a!=b or c==a or c==tuple(-x for x in a):continue
    for sig1,sig2,sig3 in product([-1,1],repeat=3):
        if sig1==sig2:continue
        eps1=majority(a,c)*sig1*sig3
        eps2=majority(b,c)*sig2*sig3
        assert eps1==-eps2
        gauge_panels+=1
# On the unit circle, determinant-zero with three distinct points is impossible.
points=[]
for i in range(-7,8):
    q=Q(i,3);points.append(((1-q*q)/(1+q*q),2*q/(1+q*q)))
area_panels=0
for a,b,c in product(points,repeat=3):
    assert all(x*x+y*y==1 for x,y in [a,b,c])
    det=(b[0]-a[0])*(c[1]-a[1])-(c[0]-a[0])*(b[1]-a[1])
    cyc=sum([a[1]*b[0]-a[0]*b[1],b[1]*c[0]-b[0]*c[1],c[1]*a[0]-c[0]*a[1]])
    assert cyc==-det
    if det==0:assert len(set([a,b,c]))<3
    area_panels+=1
# Complete K4 minus CD orientation panels. A and B are full-star vertices.
edges=[(0,1),(0,2),(0,3),(1,2),(1,3)]
cyclic_panels=0
for b in product([0,1],repeat=5):
    arcs=[e if k==0 else e[::-1] for e,k in zip(edges,b)]
    def cyc(v):
        return all(sum(i==a and c in v for a,c in arcs)==1 for i in v)
    if cyc([0,1,2]) and cyc([0,1,3]):
        cyclic_panels+=1
        assert max(sum(i==a for a,c in arcs) for i in [0,1])>=2
assert cyclic_panels==2
print(f"exact raw quaternion/area/F factor identities PASS; {panels} strict low-pair controls; {gauge_panels} same-column chirp controls; {area_panels} exact unit-circle area panels; 32 graph orientations, {cyclic_panels} both cyclic, all forbidden at full star")
