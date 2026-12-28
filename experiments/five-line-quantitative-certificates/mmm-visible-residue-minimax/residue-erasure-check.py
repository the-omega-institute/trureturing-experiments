"""Exact finite controls for stochastic visible residue decoding.

The proof for all K≥60 is analytical; the finite table only handles 1≤K≤60.
"""
from fractions import Fraction as F
from collections import deque
from math import lcm
from itertools import product
mods=(3,4,5)
offsets=(0,3,7)
masks=[sum(1<<(o+x%m) for o,m in zip(offsets,mods)) for x in range(60)]

def bucket_min(K):
    best=F(1)
    witness=tuple(range(K))
    for B in range(1,1<<12):
        A=tuple(x for x in range(K) if masks[x]&B==masks[x])
        if A:
            val=F(B.bit_count(),3*len(A))
            if val<best:
                best,witness=val,A
    return best,witness

def flow(K,val):
    # Row probabilities in units of 1/D. Source→output buckets each D;
    # each message demands 3*val*D across the three visible channels.
    q=3*val;D=q.denominator;need=q.numerator
    src=0;bucket=lambda i,y:1+offsets[i]+y;msg=lambda x:13+x
    sink=13+K;N=sink+1
    c=[[0]*N for _ in range(N)];adj=[[] for _ in range(N)]
    def add(u,v,z):
        c[u][v]=z;adj[u].append(v);adj[v].append(u)
    for i,m in enumerate(mods):
        for y in range(m):
            add(src,bucket(i,y),D)
    for x in range(K):
        for i,m in enumerate(mods):
            add(bucket(i,x%m),msg(x),D*K+1)
        add(msg(x),sink,need)
    total=0
    while True:
        p=[-1]*N;p[src]=src;queue=deque([src])
        while queue and p[sink]<0:
            u=queue.popleft()
            for v in adj[u]:
                if p[v]<0 and c[u][v]>0:
                    p[v]=u;queue.append(v)
        if p[sink]<0:break
        v=sink;z=10**9
        while v!=src:z=min(z,c[p[v]][v]);v=p[v]
        v=sink
        while v!=src:
            u=p[v];c[u][v]-=z;c[v][u]+=z;v=u
        total+=z
    assert total==K*need
    rows=[[c[msg(x)][bucket(i,x%m)] for x in range(K)]
          for i,m in enumerate(mods)]
    for i,m in enumerate(mods):
        for y in range(m):
            A=[x for x in range(K) if x%m==y]
            if A:
                slack=D-sum(rows[i][x] for x in A)
                assert slack>=0
                rows[i][A[0]]+=slack
                assert sum(rows[i][x] for x in A)==D
    assert all(sum(rows[i][x] for i in range(3))>=need for x in range(K))
    return D,rows

exceptions={};scans=flows=0
for K in range(1,61):
    v,A=bucket_min(K)
    scans+=4095
    D,rows=flow(K,v);flows+=1
    full=F(sum(min(K,m) for m in mods),3*K)
    if v!=full:
        assert v<full
        exceptions[K]=(str(v),str(full),A,D,rows)
assert list(exceptions)==[4,5,7]
assert [exceptions[K][0] for K in exceptions]==['5/6','3/4','5/9']
# Independent exact full-period slack and maximum remainder deficit checks.
slack_checks=remainder_checks=0
for B in range(1,1<<12):
    bs=[sum(bool(B&(1<<(o+y))) for y in range(m)) for m,o in zip(mods,offsets)]
    b=sum(bs);P=bs[0]*bs[1]*bs[2]
    if P==0: continue
    assert sum((x&B)==x for x in masks)==P
    if b<12:
        assert 60*b-12*P>=12
        slack_checks+=1
    for r in range(60):
        C=sum((x&B)==x for x in masks[:r])
        assert 12*C-r*b<=12
        for m,bm in zip(mods,bs):
            s=r%m
            assert m*C<=r*bm+m*min(bm,s)-s*bm
        remainder_checks+=1
print({"bucket_cases":scans,"flow_certificates":flows,"period_slack":slack_checks,"remainder_cases":remainder_checks,"exceptions":exceptions})
