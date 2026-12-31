#!/usr/bin/env python3
"""Exact cube-carrier and radius-inequality controls, Ge et al. IIP branch.
The all-distance CAT(0) median argument and analytic arctan bounds are
in the companion proof; this finite Tits-representation BFS only checks
the concrete local carrier and example.
"""
from collections import deque,Counter
from fractions import Fraction as Q
N=5
def commute(a,b):return (a-b)%N in (1,N-1)
I=tuple(int(i==j) for i in range(N) for j in range(N))
def mul(g,s):
    c=tuple(g[i*N+s] for i in range(N)); out=list(g)
    for i in range(N):
        for j in range(N):
            if j==s:out[i*N+j]=-c[i]
            elif not commute(s,j):out[i*N+j]=g[i*N+j]+2*c[i]
    return tuple(out)
def word(w):
    g=I
    for s in w:g=mul(g,s)
    return g
root=[word(w) for w in ((),(0,),(1,),(0,1))]
assert len(set(root))==4
D={g:0 for g in root}; W={g:w for g,w in zip(root,((),(0,),(1,),(0,1)))}
q=deque(root)
maxd=8
while q:
    g=q.popleft()
    if D[g]==maxd:continue
    for s in range(N):
        h=mul(g,s)
        assert mul(h,s)==g
        if h not in D:
            D[h]=D[g]+1; W[h]=W[g]+(s,); q.append(h)
counts=Counter()
def directions(g):
    d=D[g]; neighbors=[mul(g,s) for s in range(N)]
    assert len(set(neighbors))==N and all(h in D for h in neighbors)
    return [[s for s,h in enumerate(neighbors) if D[h]-d==delta] for delta in (-1,0,1)]
for g,d in D.items():
    if d==0 or d==maxd:continue
    ins,eqs,outs=directions(g)
    assert 1<=len(ins)<=2 and len(ins)+len(eqs)<=2
    assert all(commute(a,b) for i,a in enumerate(ins+eqs) for b in (ins+eqs)[i+1:])
    if d==1:assert len(ins)==1
    counts[len(ins),len(eqs),len(outs)]+=1
# Pick exact word for a remote square of desired shape.
H=None
for g,d in D.items():
    if d!=4:continue
    ins,eqs,outs=directions(g)
    if len(ins)!=1 or eqs:continue
    e=ins[0]
    fs=[s for s in outs if not commute(s,e)]
    assert len(fs)==2 and commute(*fs)
    h1,h3=(mul(g,s) for s in fs)
    h2=mul(h1,fs[1])
    assert h2==mul(h3,fs[0])
    H=[g,h1,h2,h3]
    assert [D[h] for h in H]==[4,5,6,5]
    assert [tuple(map(len,directions(h)[:2])) for h in H]==[(1,0),(1,0),(2,0),(1,0)]
    assert len(set(H))==4 and not (set(H)&set(root))
    print('exact base word',W[g],'incoming generator',e,'square outgoing generators',fs)
    break
assert H is not None
# Exact rational radius ratios; check the universal arctan lower bound coefficients.
# a_d = a_{d-1}^2/100 -> 3*a_d < a_{d-1}/2 and 3*a_d < a_{d-1}*a_{d-2}/2.
a=[None,Q(1,100)]
for d in range(2,12):a.append(a[-1]*a[-1]/100)
for d in range(2,12):
    assert 3*a[d]<a[d-1]/2
    if d>=3:assert 3*a[d]<a[d-1]*a[d-2]/2
# pi>3, so all estimates pi/4 + 4/100 < pi/2, etc.
assert Q(4,100)<Q(3,4)
assert Q(5,100)<Q(3,2)
assert Q(4,100)<Q(3,4)
assert Q(4,100)<Q(3,2)
print('BFS vertices',len(D),'interior profiles',dict(counts),'ratio tests',10+9)
print('All exact dual carrier and rational inequality checks PASS')
