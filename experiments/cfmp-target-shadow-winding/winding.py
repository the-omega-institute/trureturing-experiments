from collections import Counter, defaultdict
from itertools import combinations
def fs(T,k):
    return Counter(tuple(sorted(e)) for t in T for e in combinations(t,k))
def chk(tets):
    faces=fs(tets,3); edges=fs(tets,2)
    assert set(faces.values())<={1,2}
    F=[f for f,m in faces.items() if m==1]
    BE=Counter(tuple(sorted(e)) for f in F for e in combinations(f,2))
    V=set(v for f in F for v in f); assert V==set(v for t in tets for v in t)
    assert set(BE.values())=={2}
    assert len(V)-len(BE)+len(F)==2
    assert all(edges[e]<=3 for e in BE)
    assert all(edges[e]>=6 for e in edges if e not in BE)
    for v in V:
        E=[tuple(x for x in f if x!=v) for f in F if v in f]
        G=defaultdict(set)
        for a,b in E: G[a].add(b);G[b].add(a)
        assert all(len(n)==2 for n in G.values())
        vis=set(); todo=[next(iter(G))]
        while todo:
            a=todo.pop()
            if a in vis: continue
            vis.add(a);todo.extend(G[a]-vis)
        assert len(vis)==len(G)
    return F,edges
def grow(T,nextv,mode):
    F,E=chk(T); apex={}; new=set(T); around=defaultdict(list); newold={}; flips=0
    for f in sorted(F):
        z=nextv;nextv+=1;apex[f]=z
        new.add(tuple(sorted(f+(z,))))
        for uv in combinations(f,2): around[tuple(sorted(uv))].append(z)
    for i,(uv,ends) in enumerate(sorted(around.items())):
        D=6 if mode==0 else 7 if mode==1 else 6+(i%2)
        r=D-E[uv]-2;assert r>=1
        path=[ends[0]]+list(range(nextv,nextv+r-1))+[ends[1]];nextv+=r-1
        if r==1: flips+=1
        for a,b in zip(path,path[1:]):
            tet=tuple(sorted(uv+(a,b)));assert tet not in new;new.add(tet)
        newold[uv]=D
    F2,E2=chk(new)
    for uv,d in newold.items(): assert E2[uv]==d
    return new,nextv,flips,len(F2)
panels=[]
for d in (6,7):
    for mode in (0,1,2):
        T={tuple(sorted((0,1,i+2,(i+1)%d+2))) for i in range(d)}
        v=d+2
        for j in (1,2,3):
            T,v,flips,F=grow(T,v,mode)
            panels.append((d,mode,j,len(T),flips,F))
assert any(p[4]>0 for p in panels)
print('PASS',len(panels),'expansion panels; total tet counts',sum(p[3] for p in panels),'r=1 flips',sum(p[4] for p in panels))
