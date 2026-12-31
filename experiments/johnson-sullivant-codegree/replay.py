#!/usr/bin/env python3
"""Exact Johnson–Sullivant Conj 3.7 counterexample and covering-array bridge."""
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement
from collections import Counter
from math import comb

def bits(n): return list(product((0,1),repeat=n))
def proj(x,S): return tuple(x[i] for i in S)
def covers(rows,n,t):
    return all(len({proj(x,S) for x in rows})==2**t for S in combinations(range(n),t))

def realize(n,t,ca,expand=False):
    assert 1<=t<n and covers(ca,n,t)
    subsets=list(combinations(range(n),t))
    q=2**(n-t)+1
    central_records=bits(n)+list(ca)
    k=len(central_records)
    Y=Counter(central_records)
    assert len(Y)==2**n and min(Y.values())>=1
    # Actual literal facets: central binary n-set and private t+1-faces.
    facets=[tuple(range(n))]+[S+(n+j,) for j,S in enumerate(subsets)]
    assert len(set(facets))==len(facets)
    assert all(not set(a)<=set(b) for a,b in combinations(facets,2))
    assert all(not set(b)<=set(a) for a,b in combinations(facets,2))
    states=[2]*n+[q]*len(subsets)
    weights=[__import__('math').prod(states[i] for i in S) for S in facets]
    assert weights==[2**n]+[2**n+2**t]*len(subsets)
    # Assign private states to each actual central record, for each pair/subset.
    columns=[]
    for S in subsets:
        grp={a:[] for a in bits(t)}
        for i,x in enumerate(central_records):
            grp[proj(x,S)].append(i)
        col=[None]*k
        for a,inds in grp.items():
            assert len(inds)>=q
            for j,i in enumerate(inds): col[i]=j if j<q else 0
        assert all(v is not None for v in col)
        columns.append(col)
    full_records=[central_records[i]+tuple(col[i] for col in columns) for i in range(k)]
    T=[Counter(proj(row,S) for row in full_records) for S in facets]
    assert T[0]==Y and sum(T[0].values())==k
    assert all(len(tab)==weight and min(tab.values())>=1 and sum(tab.values())==k for tab,weight in zip(T,weights))
    # The exact positive conditional product has these same integer marginals.
    factors=[]
    for j,S in enumerate(subsets):
        target=T[j+1]
        pair=Counter()
        for x,count in Y.items():pair[proj(x,S)]+=count
        for a in bits(t):
            assert sum(target[a+(v,)] for v in range(q))==pair[a]
            assert sum(F(target[a+(v,)],pair[a]) for v in range(q))==1
            assert all(F(target[a+(v,)],pair[a])>0 for v in range(q))
        factors.append((pair,target))
    if expand:
        # Full explicit rational positive joint: accumulate numerators with per-central-state
        # common denominator, then exact Fraction for every required facet cell.
        reconstructed=[Counter() for _ in facets]
        fullcount=0
        for x,central_mass in Y.items():
            patterns=[proj(x,S) for S in subsets]
            den=__import__('math').prod(pair[a] for a,(pair,_) in zip(patterns,factors))
            central_num=0
            private_num=[[0]*q for _ in subsets]
            for private in product(range(q),repeat=len(subsets)):
                num=central_mass
                for a,(_,target),v in zip(patterns,factors,private):
                    num*=target[a+(v,)]
                assert num>0 and den>0
                central_num+=num
                for j,v in enumerate(private):private_num[j][v]+=num
                fullcount+=1
            reconstructed[0][x]+=F(central_num,den)
            for j,a in enumerate(patterns):
                for v in range(q):
                    reconstructed[j+1][a+(v,)]+=F(private_num[j][v],den)
        assert reconstructed==T
        assert fullcount==__import__('math').prod(states)
    else: fullcount=0
    return full_records,T,weights,fullcount

# Literal n=4,t=2: all 4-row binary multisets fail (stronger exact exhaustive control).
checked=0
for rows in combinations_with_replacement(bits(4),4):
    assert not covers(rows,4,2)
    checked+=1
assert checked==comb(19,4)==3876
ca=[(1,1,1,1)]+[tuple(int(i==j) for i in range(4)) for j in range(4)]
assert covers(ca,4,2)
records,T,weights,positive=realize(4,2,ca,True)
assert len(records)==21 and weights==[16]+[20]*6
assert positive==250000
for t in T[1:]:
    assert t[(0,0,0)]==2
    assert all(v==1 for p,v in t.items() if p!=(0,0,0))
print("PASS literal counterexample, 3876 impossible 4-row multisets, 21 integer records, 250000 positive exact joint cells, all 7 marginal tables identical.")
# General constructive controls using optimal strength-two classical array pattern.
def strength2(n):
    N=4
    while comb(N-1,N//2-1)<n:N+=1
    # Fix row0 as 1, choose distinct subsets containing 0 of cardinality floor(N/2).
    cols=[{0}|set(S) for S in combinations(range(1,N),N//2-1)][:n]
    rows=[tuple(int(i in S) for S in cols) for i in range(N)]
    assert covers(rows,n,2)
    return rows

controls=[]
for n in range(3,11):
    ca=strength2(n)
    records,tab,wt,_=realize(n,2,ca)
    assert len(records)==2**n+len(ca)
    controls.append((n,2,len(ca),len(records),max(wt)))
# A strength-three example: parity-code rows on four columns have every triple once.
ca3=[x for x in bits(4) if sum(x)%2==0]
assert len(ca3)==8 and covers(ca3,4,3)
rec,tab,wt,_=realize(4,3,ca3)
controls.append((4,3,len(ca3),len(rec),max(wt)))
# Strength-three nontrivial mixed numerous private variables, full residues suffice as a check.
for n in (5,6):
    ca=[x for x in bits(n) if sum(x)%2==0]
    rec,tab,wt,_=realize(n,3,ca)
    controls.append((n,3,len(ca),len(rec),max(wt)))
print("General covering-array constructions (n,t,residual rows,total,maximum weight):",controls)
print("All exact integer/private marginal tables and positive ratio normalization checks PASS")
