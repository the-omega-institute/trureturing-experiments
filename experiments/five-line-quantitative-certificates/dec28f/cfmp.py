from fractions import Fraction as F
from itertools import combinations, product
from random import Random
from collections import Counter

def raw_negative_lt_one(z):
    r,a,b,o,c,d=z
    N=a*b+c*d+r*a*c+r*b*d-(r*r-1)*o
    D1=r*r+a*a+d*d+2*r*a*d-1
    D2=r*r+b*b+c*c+2*r*b*c-1
    assert D1>0 and D2>0
    return N<0 and N*N>D1*D2

rng=Random(784273)
panels=0; feasible=0; genuine_flat=0; strict_gap=0
for _ in range(50000):
    ex=[rng.randrange(-7,8) for k in range(6)]
    r,a,b,o,c,d=ex
    D=max(ex)-min(ex)
    n=[v-min(ex)+2*D+1 for v in ex]
    vals=[10**v for v in n]
    r1,a1,b1,o1,c1,d1=vals
    assert all(2*D+1<=v<=3*D+1 for v in n)
    h=(r+o>a+c and r+o>b+d)
    flat=raw_negative_lt_one(vals)
    if h:
        feasible+=1
        assert flat
        assert 10*a1*b1<=r1*r1*o1 and 10*c1*d1<=r1*r1*o1
        assert 10*o1<=r1*r1*o1
        assert 10*a1*c1<=r1*o1 and 10*b1*d1<=r1*o1
    if flat:
        genuine_flat+=1
        assert h and r1*o1>a1*c1+b1*d1
        assert (r1*o1)**2>4*a1*b1*c1*d1
        strict_gap+=1
    panels+=1

# Random shared owner configurations incl repetition, every individually
# strictly feasible nominated packet must be genuinely flat simultaneously.
multi=0; multi_cells=0
for _ in range(8000):
    E=rng.randrange(2,11); X=[rng.randrange(-6,7) for _ in range(E)]
    D=max(X)-min(X); y=[10**(v-min(X)+2*D+1) for v in X]
    rows=[]
    for t in range(8):
        q=tuple(rng.randrange(E) for _ in range(6))
        r,a,b,o,c,d=[X[i] for i in q]
        if r+o>a+c and r+o>b+d:
            assert raw_negative_lt_one([y[i] for i in q]); rows.append(q)
    if rows:multi+=1;multi_cells+=len(rows)

ps=[[0,1,2,3,4,5],[2,5,4,1,0,3],[4,3,5,2,1,0],[1,4,0,5,3,2]]
edges=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
tri=[(0,1,2),(0,4,5),(1,3,5),(2,3,4)]
owners=[[-1]*6 for _ in range(12)]; deg=[]
for k,(a,b) in enumerate(edges):
    f,g=[i for i in range(4) if i not in (a,b)]
    inv={v:u for u,v in enumerate(ps[g])}; unseen=set(range(6))
    while unseen:
        v=min(unseen); C=[]
        while v in unseen:
            unseen.remove(v);C.append(v);v=inv[ps[f][v]]
        i=len(deg);deg.append(2*len(C))
        for u in C:owners[u][k]=owners[6+ps[f][u]][k]=i
assert deg==[6,6,12,12,6,6,12,12]
def connected(faces):
    graph=[set() for _ in range(12)]
    for f in faces:
        for u,v in enumerate(ps[f]):
            graph[u].add(6+v);graph[6+v].add(u)
    seen={0};todo=[0]
    while todo:
        for v in graph[todo.pop()]-seen:seen.add(v);todo.append(v)
    return len(seen)==12
assert connected(range(4))
for v in range(4):
    assert connected([f for f in range(4) if f!=v])
    vs=set(owners[t][k] for t in range(12) for k,e in enumerate(edges) if v in e)
    assert len(vs)==4 and 12-18+len(vs)==-2
full=[F(2,d) for d in deg]
assert all(sum(full[c[k]] for k in tr)==F(2,3) for c in owners for tr in tri)
active={0:(1,4),1:(2,5)}
act=Counter(owners[t][k] for t,ks in active.items() for k in ks)
df=Counter(e for t in active for e in owners[t])
share=[F(2-act[e],deg[e]-df[e]) for e in range(len(deg))]
assert share==[F(1,2),F(1,3),F(1,10),F(1,10),F(2,5),F(2,5),F(1,10),F(1,10)]
assert max(sum(share[c[k]] for k in tr) for t,c in enumerate(owners) if t not in active for tr in tri)==F(7,10)
assert all(act[e]+share[e]*(deg[e]-df[e])==2 for e in range(len(deg)))
def row(p,q):
    return tuple(p.count(i)-q.count(i) for i in range(8))
A=[owners[0][j] for j in (1,4)];B=[owners[0][j] for j in (2,5)]
C=[owners[1][j] for j in (2,5)];D=[owners[1][j] for j in (1,4)]
assert tuple(x+y for x,y in zip(row(A,B),row(C,D)))==(0,)*8
assert raw_negative_lt_one([10,2,2,10,2,2])
print('PASS',panels,'integer panels',feasible,'feasible and',genuine_flat,'strict raw flats',strict_gap,'log gap checks;',multi,'nonempty owner-shared panels',multi_cells,'simultaneous packet checks; actual 12-tet degrees/link/full-turn/certificate PASS')
