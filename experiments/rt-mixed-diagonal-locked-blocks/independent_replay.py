#!/usr/bin/env python3
"""Independent rational weighted-lumping identities and saturation attachment tests."""
from fractions import Fraction as F
from itertools import product
from random import Random
rng=Random(20261229)
weighted=quadratic=split=interval=0
for _ in range(300):
    sizes=[rng.randrange(1,5) for _ in range(3)]+[1,1]
    weights=[]
    for m in sizes:
        nums=[rng.randrange(1,10) for _ in range(m)]
        weights.append([F(x,sum(nums)) for x in nums])
    t=F(9,10)
    # Arbitrary weighted centered perturbation on each block rectangle.
    # These are algebraic controls, not assertions of globally feasible rows.
    red=[[F(1) if i==j else 1/t if i<j else t for j in range(5)] for i in range(5)]
    M={}
    for a,b in product(range(5),repeat=2):
        wa,wb=weights[a],weights[b]
        u=[F(rng.randint(-3,3),100) for _ in wa];v=[F(rng.randint(-3,3),100) for _ in wb]
        u=[x-sum(w*y for w,y in zip(wa,u)) for x in u]
        v=[x-sum(w*y for w,y in zip(wb,v)) for x in v]
        for i,j in product(range(len(wa)),range(len(wb))):M[a,i,b,j]=red[a][b]+u[i]*v[j]
        for i in range(len(wa)):
            assert sum(wb[j]*M[a,i,b,j] for j in range(len(wb)))==red[a][b];weighted+=1
        for j in range(len(wb)):
            assert sum(wa[i]*M[a,i,b,j] for i in range(len(wa)))==red[a][b];weighted+=1
    x=[F(rng.randrange(0,11),7) for _ in range(5)]
    y=[F(rng.randrange(0,11),11) for _ in range(5)]
    # Work with squared amplitudes; sqrt alpha_i lifts cancel in each product.
    S=sum(x[a]*y[a] for a in range(5))
    R=sum(red[a][b]*y[a]**2*x[b]**2 for a,b in product(range(5),repeat=2))-S*S
    L=sum(M[a,i,b,j]*weights[a][i]*weights[b][j]*y[a]**2*x[b]**2 for a,i,b,j in M)-S*S
    assert R==L;quadratic+=1
    for a,b in product(range(5),repeat=2):
        N=y[a]**2*x[b]**2
        assert sum(weights[a][i]*weights[b][j]*N for i,j in product(range(sizes[a]),range(sizes[b])))==N;split+=1
# Exact interval criterion: test arbitrary external h values and price order.
t=F(3,4)
for m in range(1,5):
    for hs in product([F(1),t*t,F(2),F(2)/(t*t)],repeat=m):
        for ps in product(range(4),repeat=m):
            for p in range(-1,5):
                if p in ps:continue
                candidates=[hs[j]/(t if ps[j]>p else 1/t) for j in range(m)]
                direct=len(set(candidates))==1
                levels=sorted(set(hs))
                criterion=False
                if len(levels)==1:criterion=p<min(ps) or p>max(ps)
                elif len(levels)==2 and levels[1]/levels[0]==1/t**2:
                    criterion=max(ps[j] for j in range(m) if hs[j]==levels[1])<p<min(ps[j] for j in range(m) if hs[j]==levels[0])
                assert direct==criterion;interval+=1
print(dict(weighted=weighted,quadratic=quadratic,split=split,interval=interval))
