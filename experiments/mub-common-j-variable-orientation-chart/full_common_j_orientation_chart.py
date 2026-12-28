#!/usr/bin/env python3
"""Exact Q(sqrt3) controls for the full common-J orientation reduction."""
from fractions import Fraction as F
import random,itertools
O=(F(0),F(0)); ONE=(F(1),F(0)); R=(F(0),F(1))
def v(n):return F(n),F(0)
def a(x,y):return x[0]+y[0],x[1]+y[1]
def n(x):return -x[0],-x[1]
def m(x,y):return x[0]*y[0]+3*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def sm(xs):
    z=O
    for x in xs:z=a(z,x)
    return z
def sc(x,k):return m(x,v(k))
def ca(x,y):return a(x[0],y[0]),a(x[1],y[1])
def cn(x):return n(x[0]),n(x[1])
def cc(x):return x[0],n(x[1])
def cm(x,y):return a(m(x[0],y[0]),n(m(x[1],y[1]))),a(m(x[0],y[1]),m(x[1],y[0]))
def ns(x):return a(m(x[0],x[0]),m(x[1],x[1]))
def cs(xs):
    z=(O,O)
    for x in xs:z=ca(z,x)
    return z
W=[(ONE,O),(v(F(-1,2)),sc(R,F(1,2))),(v(F(-1,2)),sc(R,F(-1,2)))]
def qm(q,r):
    x,y=q;u,w=r
    return ca(cm(x,u),cn(cm(y,cc(w)))),ca(cm(x,w),cm(y,cc(u)))
def qc(q):return cc(q[0]),cn(q[1])
def qsum(qs):
    z=((O,O),(O,O))
    for q in qs:z=ca(z[0],q[0]),ca(z[1],q[1])
    return z
def qnorm(q):return a(ns(q[0]),ns(q[1]))
def cembed(z):return z,(O,O)
def dot(x,y):return sm(m(a,b) for a,b in zip(x,y))
def cross(x,y):
    return tuple(a(m(x[(i+1)%3],y[(i+2)%3]),n(m(x[(i+2)%3],y[(i+1)%3]))) for i in range(3))
def det(x,y,z):return dot(x,cross(y,z))
def rot(x,k):
    z=cm((x[1],x[2]),W[k%3])
    return x[0],z[0],z[1]
rng=random.Random(29)
def ran():return v(rng.randint(-8,8))
count=0
for _ in range(1024):
    vs=[tuple(ran() for _ in range(3)) for _ in range(3)]
    xx=[(u[1],u[2]) for u in vs]
    S=cs((m(vs[i][0],term[0]),m(vs[i][0],term[1])) for i in range(3)
         for term in (cm(cc(xx[(i+1)%3]),xx[(i+2)%3]),))
    for j in range(3):
        us=[rot(vs[i],i*j) for i in range(3)]
        assert det(*us)==cm(S,W[j])[1]
        if det(*us)==O:
            for x,y in itertools.combinations(us,2):
                c=cross(x,y)
                assert all(dot(c,u)==O for u in us)
        count+=1
print("determinant harmonic controls",count)
# Rank-one degeneracy: arrange u_i at j0 all equal up to arbitrary nonzero real sign.
nd=0
for j0 in range(3):
    for t,X,Y in itertools.product(range(-2,3),repeat=3):
        if not any((t,X,Y)):continue
        base=(v(t),v(X),v(Y))
        vs=[rot(tuple(sc(x,k+1) for x in base),-i*j0) for i,k in enumerate((0,1,2))]
        all_det=[det(*(rot(vs[i],i*j) for i in range(3))) for j in range(3)]
        assert (all(x==O for x in all_det)) == (t==0 or (X==0 and Y==0))
        if all(x==O for x in all_det):
            ranks=[1 if all(cross(x,y)==(O,O,O) for x,y in itertools.combinations([rot(vs[i],i*j) for i in range(3)],2)) else 2 for j in range(3)]
            assert ranks==([1,1,1] if X==Y==0 else [1 if j==j0 else 2 for j in range(3)])
        nd+=1
print("rank-one degeneracy controls",nd)
# Fourier quaternion split and independent two-frequency coverage.
nf=0
for _ in range(384):
    q=[((ran(),ran()),(ran(),ran())) for _ in range(3)]
    for p,s in itertools.product(range(3),repeat=2):
        h=qsum(qm(qm(cembed(W[-i*p%3]),q[i]),cembed(W[i*s%3])) for i in range(3))
        a0=cs(cm(q[i][0],W[i*(s-p)%3]) for i in range(3))
        b0=cs(cm(q[i][1],W[-i*(p+s)%3]) for i in range(3))
        assert h==(a0,b0) and qnorm(h)==a(ns(a0),ns(b0))
        nf+=1
print("relative quaternion Fourier split",nf)
# Bloch gate: |alpha|²−|beta|² = dot(I, Ad_h I), no normalization needed.
I=((O,ONE),(O,O))
ng=0
for _ in range(384):
    h=((ran(),ran()),(ran(),ran()))
    y=qm(qm(h,I),qc(h))
    assert y[0][1]==a(ns(h[0]),n(ns(h[1])))
    ng+=1
print("physical Bloch balance controls",ng)
