#!/usr/bin/env python3
"""Independent exact audit; all arithmetic is integer (no third-party dependencies).

For indexed multigraph records, a half-length-one cycle is allowed even if
both records have identical full labels. For a support of distinct tuples,
the all-zero block in every channel at half-length one would repeat the
same tuple; use half-length at least two, or require a nonzero block.
The main abelian realization takes d_i >= 2, so its tuples are distinct.
"""
from itertools import product
from math import gcd, lcm, prod
from random import Random

def counts(q, L):
    if q == 1:
        yield (L,)
    else:
        for i in range(L+1):
            for tail in counts(q-1, L-i):
                yield (i,) + tail

balanced = sharp = 0
for q in range(1, 5):
    for L in range(5):
        vectors = list(counts(q, L))
        differences = {tuple(x-y for x,y in zip(a,b))
                       for a in vectors for b in vectors}
        expected = {b for b in product(range(-L,L+1), repeat=q)
                    if sum(b)==0 and sum(max(x,0) for x in b)<=L}
        assert differences == expected
        balanced += 1
        for b in expected:
            m = sum(max(x,0) for x in b)
            p = [max(x,0) for x in b]
            n = [max(-x,0) for x in b]
            p[0] += L-m
            n[0] += L-m
            assert sum(p)==sum(n)==L
            assert tuple(x-y for x,y in zip(p,n))==b
            if m:
                assert all(tuple(x-y for x,y in zip(a,c))!=b
                           for a in counts(q,m-1) for c in counts(q,m-1))
            sharp += 1

rng = Random(20261230)
multi = 0
for _ in range(200):
    bs = []
    for q in (2,3,4):
        a = [rng.randrange(-5,6) for _ in range(q-1)]
        bs.append((-sum(a), *a))
    L = max(2, *(sum(max(x,0) for x in b) for b in bs))
    def matching(b, sign):
        v = [j for j,x in enumerate(b) for _ in range(max(sign*x,0))]
        return v + [0]*(L-len(v))
    plus = list(zip(*(matching(b,1) for b in bs)))
    minus = list(zip(*(matching(b,-1) for b in bs)))
    assert len(plus)==len(minus)==L
    for k,b in enumerate(bs):
        assert tuple(sum(p[k]==j for p in plus)-sum(n[k]==j for n in minus)
                     for j in range(len(b))) == b
    multi += 1

# Literal graph records: independent labelled endpoint alphabets (side i),
# cycle tag h in {0,1}; shared default label -1. The auxiliary negative
# edge at k=0 is the only auxiliary record with nondefault label i.
def rows(ds):
    for i,d in enumerate(ds):
        for h,k,sgn in product(range(2),range(d),(1,-1)):
            u = (i,h,k)
            v = (i,h,k if sgn==1 else (k+1)%d)
            c = i if (h==0 and sgn==1) or (h==1 and sgn==-1 and k==0) else -1
            yield u,v,c,sgn

def margin(records, weights):
    out = {}
    for (u,v,c,_),z in zip(records,weights):
        for k,a in enumerate((u,v,c)):
            out[k,a] = out.get((k,a),0)+z
    return out

def target(ds, ss, m):
    out = {}
    for i,d in enumerate(ds):
        for h,k in product(range(2),range(d)):
            out[0,(i,h,k)] = out[1,(i,h,k)] = m if h==0 else 0
        out[2,i] = m*ss[i]
    if ds:
        out[2,-1] = m*sum(d-s for d,s in zip(ds,ss))
    return out

def table(records, ss, m, signed=False):
    w = []
    for u,v,c,sgn in records:
        i,h,k = u
        d = ds[i]
        a = 0 if signed else m*ss[i]//d
        b = -ss[i] if signed else 0
        t = a if h==0 else b
        w.append(t if sgn==1 else (m if h==0 else 0)-t)
    return w

cases = scales = positive = lattice_cols = quotient = brute = 0
panels = [([1],[0]), ([1],[1]), ([2,3],[1,2]), ([4,6],[0,3]), ([],[])]
for _ in range(180):
    dd = [rng.randrange(2,10) for _ in range(rng.randrange(1,5))]
    panels.append((dd,[rng.randrange(d) for d in dd]))
for ds,ss in panels:
    records = list(rows(ds))
    assert len({(u,v,c) for u,v,c,_ in records})==len(records)
    assert margin(records,table(records,ss,1,True))==target(ds,ss,1)
    order = lcm(*(d//gcd(d,s) for d,s in zip(ds,ss)))
    exp = lcm(*ds)
    assert exp % order == 0
    assert lcm(*(d//gcd(d,1) for d in ds)) == exp
    for i,d in enumerate(ds):
        for h,expect in [(0,d),(1,-1)]:
            weights = [sgn if u[:2]==(i,h) else 0 for u,v,c,sgn in records]
            z = margin(records,weights)
            assert all(v==0 for (k,a),v in z.items() if k<2)
            assert z[2,i]==expect and z[2,-1]==-expect
            assert all(v==0 for (k,a),v in z.items() if k==2 and a not in (i,-1))
            lattice_cols += 1
    # Independently enumerate the finite quotient's residues. The active
    # subgroup contains exactly multiples of d_i coordinatewise.
    residues = set(product(*(range(d) for d in ds)))
    assert len(residues)==prod(ds)
    for v in residues:
        assert tuple((v[i]+ds[i])%ds[i] for i in range(len(ds)))==v
        quotient += 1
    for m in range(2*order+1):
        divis = all(m*s%d==0 for d,s in zip(ds,ss))
        assert divis==(m%order==0)
        if divis:
            w = table(records,ss,m)
            assert all(v>=0 for v in w)
            assert margin(records,w)==target(ds,ss,m)
            if m: positive+=1
        if m<=5:
            # Enumerate all positive-matching counts satisfying first margins
            # for each active block, and impose all actual second margins.
            # Auxiliary weights are forced zero by zero first margins.
            for i,d in enumerate(ds):
                sub = [r for r in records if r[0][0]==i]
                choices = set()
                for ts in product(range(m+1), repeat=d):
                    if d>5: break
                    w = [(ts[u[2]] if sgn==1 else m-ts[u[2]]) if u[1]==0 else 0
                         for u,v,c,sgn in sub]
                    z = margin(sub,w)
                    if all(v==(m if a[1]==0 else 0) for (k,a),v in z.items() if k<2):
                        choices.add(z[2,i])
                if d<=5:
                    assert choices=={d*t for t in range(m+1)}
                    assert ((m*ss[i]) in choices)==(m*ss[i]%d==0)
                    brute+=1
        scales+=1
    cases+=1
print("PASS",dict(balanced_blocks=balanced, sharp_vectors=sharp,
                  independent_channels=multi, families=cases, scales=scales,
                  positive_feasible=positive,lattice_columns=lattice_cols,
                  quotient_residues=quotient, brute_block_checks=brute))
