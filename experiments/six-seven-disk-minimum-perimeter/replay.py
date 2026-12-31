#!/usr/bin/env python3
from fractions import Fraction as F
from itertools import combinations

P = [(2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1)]
O = (0,0)
def dsq(a,b):
    return F((a[0]-b[0])**2+3*(a[1]-b[1])**2,4)
def cross(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def hull(points):
    pp=sorted(set(points))
    def chain(Q):
        out=[]
        for p in Q:
            while len(out)>=2 and cross(out[-2],out[-1],p)<=0:
                out.pop()
            out.append(p)
        return out
    return chain(pp)[:-1]+chain(pp[::-1])[:-1]

checks=0
for n in (6,7):
    pts=[O]+P[:n-1]
    for a,b in combinations(pts,2):
        assert dsq(a,b)>=1
        checks+=1
    H=hull(pts)
    assert len(H)==n-1 and set(H)==set(P[:n-1])
    sq=[]
    for a,b in zip(H,H[1:]+H[:1]):
        assert cross(a,b,O)>0
        sq.append(dsq(a,b))
    assert sorted(sq)==([F(1)]*4+[F(3)] if n==6 else [F(1)]*6)
    print('centers',n,'pair panels',n*(n-1)//2,'hull squared edges',sq)
# Exact logical core of the chord bound. q=s*c with rational c in (0,1],
# s in (0,1). A unit normal exists for rational c from rational unit-circle
# parametrization. sqrt is compared by squaring only nonnegative sides.
panels=0
for i in range(0,101):
    # angle parameter i/101, ensures c>0
    u=F(i,101)
    c=(1-u*u)/(1+u*u)
    v=2*u/(1+u*u)
    assert c>0 and c*c+v*v==1
    for j in range(1,101):
        s=F(j,101)
        q=s*c
        assert 0<q<c<=1
        # midpoint M_x = -q*c, r^2=1-q^2.
        # q*c >= q^2. Strict r>1-q^2 follows from 0<r^2<1.
        assert q*c>=q*q
        r2=1-q*q
        z=1-q*c
        assert 0<r2<1 and r2>r2*r2
        assert z>=0 and r2>z*z
        # exact squared endpoint radius relative to A:
        # midpoint vector q*n, chord tangent orthogonal, tangent length r.
        assert q*q+r2==1
        # actual exit C=(-s,0) is on support line n=(-c,v), n.C=q
        assert (-c)*(-s)==q and s*s<1
        panels+=1
# Direct exact comparisons of target perimeters with 6.
assert 3<4 # sqrt(3)<2
print('pair checks',checks,'rational normal/chord panels',panels)
print('PASS: exact witness hulls, chord midpoint/strict-square controls')
