#!/usr/bin/env python3
"""Exact conductance primal/dual and actual CFMP nine-cell private-flow obstruction."""
from fractions import Fraction as F
from collections import defaultdict
from random import Random
EP=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
FE=[[3,4,5],[3,2,1],[4,2,0],[5,1,0]]
RECS=[(2,1,0,2,(3,2,0,1)),(1,1,2,0,(1,0,2,3)),
      (0,0,2,2,(2,3,1,0)),(1,0,2,3,(3,2,0,1)),
      (0,3,1,3,(0,2,1,3)),(1,2,0,1,(0,2,1,3))]
SH=[-1,2,2,2,0,1]
m={}
for k in range(3):
    for (t,f,u,g,P),h in zip(RECS,SH):
        a=3*k+t;b=3*((k+h)%3)+u
        assert (a,f) not in m and (b,g) not in m and P[f]==g
        assert sum(P[i]>P[j] for i in range(4) for j in range(i+1,4))%2==1
        inv=tuple(P.index(i) for i in range(4))
        m[a,f]=(b,g,P);m[b,g]=(a,f,inv)
assert len(m)==36
for (t,f),(u,g,P) in m.items():
    t2,f2,Q=m[u,g];assert (t,f)==(t2,f2) and all(Q[P[i]]==i for i in range(4))
def bfs(root,adj):
    q=[root];seen={root}
    for a in q:
        for b in adj(a):
            if b not in seen:seen.add(b);q.append(b)
    return seen
assert len(bfs(0,lambda t:[m[t,f][0] for f in range(4)]))==9
def eind(a,b):return EP.index(tuple(sorted((a,b))))
def code(t,f,j):return 12*t+3*f+FE[f].index(j)
def mate(t,f,j):
    u,g,P=m[t,f];a,b=EP[j];return u,g,eind(P[a],P[b])
def key(t,f,j):return min(code(t,f,j),code(*mate(t,f,j)))
keys=sorted({key(t,f,j) for t in range(9) for f in range(4) for j in FE[f]})
assert len(keys)==54
def sid(t,f,j):return keys.index(key(t,f,j))
def decode(s):
    a=keys[s];t=a//12;f=(a//3)%4;j=FE[f][a%3];return t,f,j
def others(s):
    t,f,j=decode(s);u,g,P=m[t,f]
    out=[sid(t,f,h) for h in FE[f] if h!=j]
    assert set(out)=={sid(u,g,eind(P[a],P[b])) for h,(a,b) in enumerate(EP) if h in FE[f] and h!=j}
    return out
pairs=[others(s) for s in range(54)]
rings=[];ringof={};sector={};rows=[[-1]*6 for _ in range(9)]
for t in range(9):
    for j in range(6):
        if (t,j) in sector:continue
        f,g=[r for r in range(4) if j in FE[r]]
        f0=f;g0=g;T=t;J=j;raw=EP[j];end=list(raw);ring=[];e=len(rings)
        while True:
            assert (T,J) not in sector
            s=sid(T,f,J);assert s not in ringof
            ringof[s]=(e,len(ring));sector[T,J]=(e,len(ring));rows[T][J]=e;ring.append(s)
            u,h,P=m[T,f];end=[P[v] for v in end]
            J=eind(P[EP[J][0]],P[EP[J][1]])
            T,f,g=u,P[g],h
            if (T,J)==(t,j):break
        assert (f,g)==(f0,g0) and tuple(end)==raw
        rings.append(ring)
assert len(ringof)==len(sector)==54
d=list(map(len,rings));assert d==[24,6,6,6,6,6]
assert rows==[[0,1,2,0,3,4],[1,0,4,0,0,4],[0,5,3,0,5,0],[0,1,4,0,3,5],[1,0,5,0,0,5],[0,2,3,0,2,0],[0,1,5,0,3,2],[1,0,2,0,0,2],[0,4,3,0,4,0]]
# Actual corner graph and vertex link: each unreversed edge circuit has two ends.
def corneradj(tv):
    t,v=tv
    return [(m[t,f][0],m[t,f][2][v]) for f in range(4) if f!=v]
assert len(bfs((0,0),corneradj))==36
assert 2*len(d)-54+36==-6
options=[]
for s in range(54):
    e,i=ringof[s];r=rings[e];D=len(r)
    bad={(i+h)%D for h in range(-2,3)}
    options.append([pairs[z] for j,z in enumerate(r) if j not in bad])
assert all(len(options[s])==d[ringof[s][0]]-5 for s in range(54))
# Four disjoint actual forced cycles, one exact homogeneous dual certificate.
cycles=[[1,26,28,7,46,34],[2,33,45,6,27,25],[4,52,19,10,40,37],[5,36,41,9,20,51]]
expected=[[[24,26],[28,29],[7,8],[46,47],[34,35],[0,1]],
          [[33,35],[45,47],[6,8],[27,29],[24,25],[0,2]],
          [[52,53],[18,19],[10,11],[39,40],[37,38],[3,4]],
          [[36,38],[39,41],[9,11],[18,20],[51,53],[3,5]]]
removed={s for cyc in cycles for s in cyc};assert len(removed)==24
Y=[F(int(s in removed),24) for s in range(54)]
received=[F(0)]*54
for cyc,opts in zip(cycles,expected):
    assert [options[s] for s in cyc]==[[z] for z in opts]
    for i,s in enumerate(cyc):
        nexts=cyc[(i+1)%len(cyc)]
        a,b=options[s][0];assert nexts in (a,b)
        alpha=F(int(a==nexts));received[a]+=Y[s]*alpha**2;received[b]+=Y[s]*(1-alpha)**2
assert received==Y and sum(Y)==1
# Certified exact finite support and lifted SOCP feasibility.
U=[F(x,100) for x in [34,0,0,34,0,0,0,0,34,0,0,34,30,30,165,30,165,30,34,0,0,30,165,30,34,0,0,0,0,34,30,165,30,0,0,34,0,0,34,34,0,0,30,165,30,0,0,34,30,165,30,0,0,34]]
assert {i for i,u in enumerate(U) if u==0}==removed
X=[1/u if u else F(0) for u in U]
minmargin=F(1)
def phi(x,y):return x*y/(x*y+x+y) if x and y else F(0)
def phi0(x,y):return x*y/(x+y) if x+y else F(0)
for s in range(54):
    tot=F(0)
    for u,v in options[s]:
        t=phi(X[u],X[v]);tot+=t
        a=t*t/X[u] if X[u] else F(0)
        b=t*t/X[v] if X[v] else F(0)
        c=t*t
        assert t*t<=a*X[u] and t*t<=b*X[v] and t*t<=c and a+b+c<=t
        if t:assert a+b+c==t
    assert X[s]<=tot
    if U[s]:minmargin=min(minmargin,U[s]*tot-1)
assert minmargin>=F(1,60)
eligible=[sum(all(t not in removed for t in pairs[s]) for s in ring) for ring in rings]
assert eligible==[12,0,2,0,2,2]
print('actual #1494 nine cells, one genus4 link, degrees',d,'54 paired states and',sum(map(len,options)),'choices')
print('four disjoint actual forced dual cycles',cycles,'exact 24 infinite, 30 finite')
print('strict rational conductance margin >=1/60; exact SOC lift and eligible radial slots',eligible)
# Exact algebra controls for concavity/minimum identities and SOC lifts.
rng=Random(2900)
for _ in range(5000):
    x,y=F(rng.randrange(0,100),37),F(rng.randrange(0,100),31)
    t=phi(x,y);s=phi0(x,y)
    if x and y:
        aa,bb,cc=t/x,t/y,t
        assert aa+bb+cc==1 and x*aa*aa+y*bb*bb+cc*cc==t
        alpha=y/(x+y)
        assert x*alpha**2+y*(1-alpha)**2==s
    else:
        assert t==s==0
    u,v=F(rng.randrange(0,100),29),F(rng.randrange(0,100),41)
    lam=F(rng.randrange(0,101),100)
    assert phi(lam*x+(1-lam)*u,lam*y+(1-lam)*v)>=lam*t+(1-lam)*phi(u,v)
    assert phi0(lam*x+(1-lam)*u,lam*y+(1-lam)*v)>=lam*s+(1-lam)*phi0(u,v)
    # arbitrary candidate p vs exact harmonic quadratic minimizer
    A=[F(rng.randrange(1,100),17) for j in range(5)]
    E=1/sum(1/a for a in A);pstar=[E/a for a in A]
    raw=[rng.randrange(1,100) for j in A];pp=[F(a,sum(raw)) for a in raw]
    assert sum(a*p*p for a,p in zip(A,pp))-E==sum(a*(p-q)**2 for a,p,q in zip(A,pp,pstar))
# Homogeneous k options, two children of same state per choice. Convexity gives
# uniform optimal split, exact r-moments and finite telescoping remainder.
for k in range(3,18):
    for r in (2,4,6):
        z=F(1,k**(r-1)-2);m=F(2,k**(r-1));c=F(1,k**(r-1))
        assert (1-m)*z==c
        for n in range(1,20):
            assert sum(m**j*c for j in range(n))+m**n*z==z
    # exact polynomial cost a w² + d w⁴, uniform due convexity on [0,1/4]
    for p in range(1,10):
        w=F(p,40);e=F(1,k-2);z=F(1,k**3-2)
        for b in (F(4,3),-F(4,3)):
            D=2*e*w*w+b*z*w**4
            subw=w/k;sub=2*e*subw**2+b*z*subw**4
            assert D==k*(2*subw**2+b*subw**4+2*sub)
print('5000 exact scalar conductance/concavity/regret controls, 855 power telescopes and 270 polynomial moment identities')
