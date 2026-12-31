#!/usr/bin/env python3
"""Exact integer controls for Bowers--Bowers--Lutz local/global shallowness.
No floating point, no external polyhedral or circle library.
The analytic cone/causal arguments in the accompanying proof are not
being replaced by finite examples here.
"""
from itertools import combinations, permutations, product
from math import gcd
from functools import reduce

def det(M):
    n=len(M)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
               * prod(M[i][p[i]] for i in range(n)) for p in permutations(range(n)))

def prod(values):
    return reduce(lambda a,b:a*b,values,1)

def lor(v,w):
    return sum(v[i]*w[i] for i in range(3))-v[3]*w[3]

def normal(M):
    # Ordinary 3x4 cofactor null vector, then change the time sign.
    n=[(-1)**i*det([[row[j] for j in range(4) if j!=i] for row in M])
       for i in range(4)]
    n[3]=-n[3]
    g=reduce(gcd,n)
    assert g
    return tuple(x//g for x in n)

def test(P, label, generic):
    assert len(P)==6 and len(set(P))==6 and len({v[3] for v in P})==1
    assert P[0][3]<0
    ns=[lor(v,v) for v in P]
    assert min(ns)>0
    # Pointed full-dimensional cone follows from the common past slice.
    d4=[det([P[i] for i in I]) for I in combinations(range(6),4)]
    assert max(map(abs,d4))>0
    if generic: assert all(d4)
    paired={(0,1),(2,3),(4,5)}
    edges=set(combinations(range(6),2))-paired
    expected=set(product((0,1),(2,3),(4,5)))
    facets=set(); support_norms=[]
    for I in combinations(range(6),3):
        n=normal([P[i] for i in I])
        v=[lor(n,w) for w in P]
        assert all(v[i]==0 for i in I)
        outside=[v[i] for i in range(6) if i not in I]
        if min(outside)>=0 or max(outside)<=0:
            assert min(outside)>0 or max(outside)<0
            assert lor(n,n)>0
            facets.add(I);support_norms.append(lor(n,n))
    assert facets==expected
    actual_edges=set(e for f in facets for e in combinations(f,2))
    assert actual_edges==edges
    for i,j in combinations(range(6),2):
        q=lor(P[i],P[j])
        assert q<0
        delta=ns[i]*ns[j]-q*q
        if (i,j) in edges:
            assert delta>0 # exact 0 < Inv < 1
        else:
            assert delta<0 # exact Inv > 1
            # A future unit null vector witnesses overlap (open disks).
            k=((i//2)+1)%3
            x=tuple(int(a==k) for a in range(3))+(1,)
            assert lor(x,x)==0 and x[3]==1
            assert lor(P[i],x)>0 and lor(P[j],x)>0
    print(label, 'facets',len(facets),'edges',len(edges),
          'strict bad nonedges',len(paired),'nonzero four-ray minors',
          sum(d!=0 for d in d4),'min support squared norm',min(support_norms))
    if not generic:
        assert ns==[5]*6
        assert {lor(P[i],P[j]) for i,j in edges}=={-4}
        assert {lor(P[i],P[j]) for i,j in paired}=={-13}
        print('exact regular inversive distances: edges 4/5, nonedges 13/5')

P=[(3,0,0,-2),(-3,0,0,-2),(0,3,0,-2),(0,-3,0,-2),(0,0,3,-2),(0,0,-3,-2)]
Q=[(301,1,2,-200),(-299,2,4,-200),(1,302,-1,-200),(2,-298,3,-200),
   (3,1,299,-200),(-1,3,-302,-200)]
test(P,'regular octahedron',False)
test(Q,'generic perturbed octahedron',True)
# Sharp causal orientation classification algebra: for distinct unordered
# index pairs, the four terms are off-diagonal if disjoint; if they share
# one index, the diagonal term is 1 and two terms are <= -1.
for I,J in combinations(list(combinations(range(6),2)),2):
    if set(I).isdisjoint(J):
        assert len({(a,b) for a in I for b in J if a!=b})==4
    else:
        k=next(iter(set(I)&set(J)))
        assert sum(a==b for a in I for b in J)==1
        assert sum(set((a,b)) in (set(I),set(J)) for a in I for b in J)==2
print('all 105 distinct unordered pair-of-pairs incidence controls passed')
