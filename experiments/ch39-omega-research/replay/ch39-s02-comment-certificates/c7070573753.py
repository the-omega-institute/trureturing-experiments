"""Integral first homology modulo coordinate permutations on the Behrend shell."""
from itertools import combinations,permutations,product
import sympy as S
from sympy.matrices.normalforms import smith_normal_form
P=[x for x in product(range(5),repeat=3) if sum(i*i for i in x)==17]
G=[tuple(P.index(tuple(x[i] for i in perm)) for x in P) for perm in permutations(range(3))]
def dist(i,j):return sum((x-y)**2 for x,y in zip(P[i],P[j]))
for R in sorted({dist(i,j) for i,j in combinations(range(len(P)),2)}):
    E=[(i,j) for i,j in combinations(range(len(P)),2) if dist(i,j)<=R]
    tree=[set() for _ in P];chords=[]
    def route(a,b):
        queue=[(a,[a])];seen={a}
        for x,path in queue:
            if x==b:return path
            for y in tree[x]-seen:
                seen.add(y);queue.append((y,path+[y]))
    for i,j in E:
        if route(i,j):chords.append((i,j))
        else:tree[i].add(j);tree[j].add(i)
    loops=[[a]+route(b,a) for a,b in chords]
    eye=S.eye(len(loops))
    blocks=[]
    for g in G:
        action=S.zeros(len(loops))
        for k,loop in enumerate(loops):
            for a,b in zip(loop,loop[1:]):
                u,v=g[a],g[b];edge=tuple(sorted((u,v)))
                if edge in chords:action[chords.index(edge),k]+=1 if u<v else -1
        assert abs(action.det())==1
        blocks.append(action-eye)
    diag=smith_normal_form(S.Matrix.hstack(*blocks),domain=S.ZZ).diagonal()
    free=sum(int(z==0) for z in diag);torsion=[abs(int(z)) for z in diag if abs(z)>1]
    print('squared distance, edges, loops, free rank, torsion',R,len(E),len(loops),free,torsion)
    if R in (2,6,12):assert (free,torsion)=={2:(0,[2]),6:(0,[2,2]),12:(1,[2,2])}[R]
a,b,c=[P.index(x) for x in [(0,1,4),(2,2,3),(2,3,2)]]
assert [dist(a,b),dist(b,c),dist(c,a)]==[6,2,12]
def transport(i,j):
    if dist(i,j)!=12:return 1
    return S.I if sum(P[i])<sum(P[j]) else -S.I
assert all(transport(g[c],g[a])*transport(g[a],g[b])*transport(g[b],g[c])==-S.I for g in G)
