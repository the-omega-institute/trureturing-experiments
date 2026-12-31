"""Exact independent verifier of a strict planar horoball-packing counterexample.
Input: JSON file with literal rational edge weights and literal triangulation.
No floating-point operations, optimization, or geometric solver is used.
"""
import json, sys
from collections import defaultdict, Counter
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("jan01-hoffman-purcell-improved-certificate.json")
D=json.loads(p.read_text())
V=D["vertices"]; F=[tuple(f) for f in D["faces"]]; den=D["scale"]
assert V==1212 and len(F)==2420 and den==100000000
assert len(set(F))==len(F)
assert all(len(f)==3 and tuple(sorted(set(f)))==f and 0<=f[0]<f[2]<V for f in F)
edges=defaultdict(list); link=[defaultdict(set) for _ in range(V)]
adj=[set() for _ in range(V)]
for i,(a,b,c) in enumerate(F):
    for u,v in ((a,b),(b,c),(c,a)):
        e=tuple(sorted((u,v)))
        edges[e].append((i,1 if u<v else -1))
        adj[u].add(v);adj[v].add(u)
    for u,v,w in ((a,b,c),(b,c,a),(c,a,b)):
        link[u][v].add(w);link[u][w].add(v)
assert len(edges)==3630 and all(len(x)==2 for x in edges.values())
assert V-len(edges)+len(F)==2
def connected(A):
    if not A:return False
    seen=set(); stack=[next(iter(A))]
    while stack:
        v=stack.pop()
        if v not in seen:seen.add(v);stack.extend(A[v]-seen)
    return seen==set(A)
assert connected(dict(enumerate(adj)))
for u,L in enumerate(link):
    assert set(L)==adj[u] and len(L)>=3 and all(len(neighbors)==2 for neighbors in L.values())
    assert connected(L)
# Orientability as a second independent topology check.
dual=[[] for _ in F]
for (i,s),(j,t) in edges.values():
    dual[i].append((j,-s*t));dual[j].append((i,-s*t))
sign={0:1}; stack=[0]
while stack:
    i=stack.pop()
    for j,e in dual[i]:
        o=sign[i]*e
        if j in sign:assert sign[j]==o
        else:sign[j]=o;stack.append(j)
assert len(sign)==len(F)
weights={(a,b):Q(n,den) for a,b,n in D["lambda"]}
assert len(weights)==len(D["lambda"])==len(edges)
assert set(weights)==set(edges) and all(x>=1 for x in weights.values())
shrink=Q(99999,100000)
tot=[Q(0)]*V;raw=[Q(0)]*V
corner_max=Q(0);products={}
for f in F:
    h={}
    for i,a in enumerate(f):
        b,c=f[(i+1)%3],f[(i+2)%3]
        L=lambda a,b:weights[tuple(sorted((a,b)))]
        x=L(b,c)/(L(a,b)*L(a,c))
        assert 0<x<2
        corner_max=max(corner_max,x)
        raw[a]+=x;h[a]=shrink*x;tot[a]+=h[a]
    for a,b in combinations(f,2):
        e=(a,b)
        m=h[a]*h[b]
        assert 0<m<1 and m==shrink**2/weights[e]**2
        if e in products:assert m==products[e]
        else:products[e]=m
T=Q(58024,10000)
assert T>0 and 3*T*T>100
assert min(tot)>T and all(3*x*x>100 for x in tot)
# Conservative rational printed ranges; the proof uses exact comparisons.
assert Q(580253,100000)<min(raw)<Q(580255,100000)
assert Q(580247,100000)<min(tot)<Q(580249,100000)
assert Q(19980,10000)<corner_max<Q(19981,10000)
assert sum(tot)<6*(V-2)
print("PASS triangulated sphere",V,len(edges),len(F),"Euler",V-len(edges)+len(F))
print("vertex degrees",sorted(Counter(len(n) for n in adj).items()))
print("corner sectors",3*len(F),"edge appearances",3*len(F),"strictly disjoint products",len(products))
print("unshrunk minimum cusp > 580253/100000; strict shrink 99999/100000")
print("minimum shrunk cusp > 580247/100000 > 58024/10000 > 10/sqrt(3)")
print("exact min vertex",tot.index(min(tot)),"exact value",min(tot))
print("PASS all 1212 cusp lengths above Hoffman–Purcell threshold")
