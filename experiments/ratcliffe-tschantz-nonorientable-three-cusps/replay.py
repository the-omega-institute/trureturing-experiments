#!/usr/bin/env python3
"""Exact literal six-octahedron face and link replay. Zero floating point."""
from itertools import product, permutations, combinations
G=list(permutations(range(3)))
F=list(product(range(2),repeat=3))
gi={g:i for i,g in enumerate(G)}
ti={t:i for i,t in enumerate(F)}
def comp(g,h):return tuple(g[h[i]] for i in range(3))
def inv(g):return tuple(g.index(i)for i in range(3))
def act(g,t):return tuple(t[g.index(i)]for i in range(3))
def back(g,f):return tuple(f[g[i]]for i in range(3))
# literal t -> (u,h), h=(given index of permutation)
raw={0:(3,2),3:(0,2),1:(4,3),4:(1,4),
     2:(7,3),7:(2,4),5:(6,5),6:(5,5)}
def mate(g,f):
    t=ti[back(G[g],f)]
    u,h=raw[t]
    g2=gi[comp(G[g],G[h])]
    return g2,act(G[g2],F[u])
faceD=[(g,f)for g in range(6)for f in F]
assert len(faceD)==48
assert all(mate(*mate(g,f))==(g,f)and mate(g,f)!=(g,f)for g,f in faceD)
assert all(sum(f)%2==sum(mate(g,f)[1])%2 for g,f in faceD)
assert len({frozenset(((g,f),mate(g,f)))for g,f in faceD})==24
# Face gluing never permutes physical axis labels.
def edge_next(state,a,b):
    g,x,y,z=state;c=3-a-b
    f=[None]*3;f[a],f[b],f[c]=x,y,z
    g2,f2=mate(g,tuple(f))
    return g2,f2[a],f2[b],1-f2[c]
def orbit(nextfn,s):
    c=[s];x=nextfn(s)
    while x!=s:
        assert x not in c
        c.append(x);x=nextfn(x)
    return c
for a,b in combinations(range(3),2):
    states=[(g,x,y,z)for g in range(6)for x,y,z in F]
    cycles=[]
    for state in states:
        o=orbit(lambda q:edge_next(q,a,b),state)
        assert len(o)==4 and len({q[:3]for q in o})==4
        cycles.append(frozenset(q[:3]for q in o))
    edges=sorted({tuple(sorted(c))for c in cycles})
    assert len(edges)==6 and len(set().union(*map(set,edges)))==24
    print('axis pair',a,b,'edge occurrence classes',edges)
def components(adj):
    seen=set();out=[]
    for a in adj:
        if a in seen:continue
        c={a};todo=[a]
        for b in todo:
            for e in adj[b]:
                if e not in c:c.add(e);todo.append(e)
        seen|=c;out.append(c)
    return out
def orientation_consistent(edges,nodes):
    adj={v:[]for v in nodes}
    for a,b,s in edges:
        adj[a].append((b,s));adj[b].append((a,s))
    colors={}
    for a in nodes:
        if a in colors:continue
        colors[a]=0;todo=[a]
        for b in todo:
            for c,s in adj[b]:
                if c in colors:
                    if colors[c]!=(colors[b]^s):return False
                else:colors[c]=colors[b]^s;todo.append(c)
    return True
# Each link square face at one local ideal vertex; its four corner labels
# alternate the two remaining physical axes b+,c+,b-,c- in that cyclic order.
# Link side boundary orientation b->c precisely when signs have same parity.
for a in range(3):
    b,c=(i for i in range(3)if i!=a)
    squares=[(g,x)for g in range(6)for x in range(2)]
    adj={v:[]for v in squares};oriedges=[]
    for g,f in faceD:
        g2,f2=mate(g,f);v=(g,f[a]);w=(g2,f2[a])
        adj[v].append(w)
        oriedges.append((v,w,1^f[b]^f[c]^f2[b]^f2[c]))
    assert len(components(adj))==1 and all(len(x)==4 for x in adj.values())
    # Verify actual corner identification and 4-square orbit at this vertex,
    # independent of the earlier edge traversal check.
    corners=[(g,x,i,y)for g,x in squares for i in (b,c)for y in range(2)]
    cadj={k:[]for k in corners}
    for g,f in faceD:
        g2,f2=mate(g,f)
        for i in (b,c):cadj[g,f[a],i,f[i]].append((g2,f2[a],i,f2[i]))
    assert all(len(n)==2 for n in cadj.values())
    cc=components(cadj);assert len(cc)==12 and all(len(cc0)==4 for cc0 in cc)
    assert len(squares)-len(faceD)//2+len(cc)==0
    print('cusp',a,'square faces',len(squares),'paired edges',len(faceD)//2,
          'link vertices',len(cc),'Euler',0,'orientable',orientation_consistent(oriedges,squares))
# Dual graph connected (right steps h=(01),(012) generate S3)
dual={g:[]for g in range(6)}
for g,f in faceD:dual[g].append(mate(g,f)[0])
assert len(components(dual))==1
assert not orientation_consistent([(g,mate(g,f)[0],1)for g,f in faceD],list(range(6)))
# Explicit odd dual triangle: each leave orbit t=001, h=(012).
s=0;tri=[]
for _ in range(3):
    tri.append(s);s=mate(s,act(G[s],F[1]))[0]
assert s==0 and len(set(tri))==3
# Left action by any π permutes actual axes and preserves all face maps.
n=0
for p in G:
    for g,f in faceD:
        g2,f2=mate(g,f)
        assert mate(gi[comp(p,G[g])],act(p,f))==(gi[comp(p,G[g2])],act(p,f2))
        n+=1
assert n==288
print('dual odd triangle',tri,'all 288 equivariance identities pass')

a=0;b=1;c=2
seen=set();cycles=[]
for state in [(g,x,y,z)for g in range(6)for x,y,z in F]:
    o=orbit(lambda q:edge_next(q,a,b),state)
    key=frozenset(q[:3]for q in o)
    if key not in seen:
        seen.add(key);cycles.append(o)
print('pair01 directed circuits',cycles)
adj={v:[]for v in [(g,x)for g in range(6)for x in range(2)]}
for g,f in faceD:
    g2,f2=mate(g,f);v=(g,f[a]);w=(g2,f2[a])
    adj[v].append((w,1^f[b]^f[c]^f2[b]^f2[c],f))
colors={(0,0):0};todo=[(0,0)];tree=[]
for v in todo:
    for w,s,f in adj[v]:
        if w not in colors:colors[w]=colors[v]^s;todo.append(w);tree.append((v,w,f))
        else:assert colors[w]==colors[v]^s
assert len(colors)==12
print('cusp0 spanning tree',tree,'orientation signs',sorted(colors.items()))
