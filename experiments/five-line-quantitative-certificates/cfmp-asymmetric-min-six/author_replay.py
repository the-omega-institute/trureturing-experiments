#!/usr/bin/env python3
"""Exact asymmetric min-six ordinary metric certificate; standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from random import Random
B = F(19, 11)
RNG = Random(290123)
def nd(r, a, b, o, c, d):
    return (a*b+c*d+r*(a*c+b*d)-(r*r-1)*o,
            r*r+a*a+d*d+2*r*a*d-1,
            r*r+b*b+c*c+2*r*b*c-1)
cases = [
    (F(3), (B,B,B,B), F(14400,58081), F(120,241)),
    (B, (B,B,B,B), F(100489,164025), F(317,405)),
    (B, (F(3),B,B,B), F(1875,2651), F(841,1000)),
    (B, (F(3),B,F(3),B), F(25921,28561), F(161,169)),
]
corner_count = random_count = 0
for r,caps,q,m in cases:
    squares = []
    for a,b,c,d in product(*[(F(1),v) for v in caps]):
        n,x,y = nd(r,a,b,F(1),c,d)
        assert x>0 and y>0
        if n>=0:
            squares.append(n*n/(x*y))
        assert n<0 or n*n<=m*m*x*y
        corner_count+=1
    assert max(squares)==q
    argmax = (F(3),F(1),F(3),F(1)) if caps==(F(3),B,F(3),B) else caps
    n,x,y=nd(r,argmax[0],argmax[1],F(1),argmax[2],argmax[3])
    assert n>0 and n*n==q*x*y
    for _ in range(5000):
        a,b,c,d=[1+(v-1)*F(RNG.randrange(65),64) for v in caps]
        o=1+F(RNG.randrange(129),64)
        n,x,y=nd(r,a,b,o,c,d)
        assert n<0 or n*n<=q*x*y
        random_count+=1
assert F(841,1000)**2-F(1875,2651)==F(1931,2651000000)
margins=[
    6*(F(1,2)-F(120,241)),
    10*(1-F(22,35)**2/2-F(317,405)),
    11*(1-F(44,77)**2/2+F(44,77)**4/24-F(44,77)**6/720-F(841,1000)),
    21*(1-F(44,147)**2/2-F(161,169))]
assert margins==[F(3,241),F(3916,19845),F(1501709,1058841000),F(9280,173901)]
assert min(margins)>F(1,1000)
# Literal actual face pairing, opposite orientations and identity vertex labels.
n=18
p=[list(range(n)),[(i+6)%n for i in range(n)],
   [9,17,11,15,6,12,13,4,10,5,7,0,2,8,3,16,1,14],
   [13,10,4,5,15,17,1,12,16,2,3,14,11,9,8,0,7,6]]
ip=[[q.index(i) for i in range(n)] for q in p]
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
assert all(sorted(q)==list(range(n)) for q in p)
rows=[[None]*6 for _ in range(2*n)]
degree=[]; cycle_sizes=[]
for slot,(a,b) in enumerate(E):
    seen=set(); lengths=[]
    for i in range(n):
        if i in seen: continue
        cyc=[]; j=i
        while j not in seen:
            seen.add(j);cyc.append(j);j=ip[b][p[a][j]]
        assert j==i
        u=len(degree);degree.append(2*len(cyc));lengths.append(len(cyc))
        for j in cyc:
            rows[j][slot]=u;rows[n+p[a][j]][slot]=u
    cycle_sizes.append(sorted(lengths))
assert cycle_sizes==[[3]*6,[6]*3,[6]*3,[6,12],[6]*3,[6]*3]
assert Counter(degree)=={6:6,12:13,24:1}
assert Counter(tuple(degree[u] for u in row) for row in rows)=={
    (6,12,12,12,12,12):12,(6,12,12,24,12,12):24}
# Independent DSU quotient, actual edge incidences checked across every face.
par=list(range(2*n*6))
def find(i):
    while i!=par[i]:
        par[i]=par[par[i]];i=par[i]
    return i
def union(a,b):
    par[find(a)]=find(b)
face_checks=0
for i in range(n):
    for f in range(4):
        j=n+p[f][i]
        for k,(a,b) in enumerate(E):
            if f in (a,b):
                union(6*i+k,6*j+k)
                assert rows[i][k]==rows[j][k]
                face_checks+=1
classes=defaultdict(set)
for i,row in enumerate(rows):
    for k,u in enumerate(row):
        classes[find(6*i+k)].add(u)
assert len(classes)==20 and all(len(v)==1 for v in classes.values())
assert len({next(iter(v)) for v in classes.values()})==20
assert Counter(sum(rows,[]))==dict(enumerate(degree))
# Dual graph and all four link component invariants.
def components(excluded=None):
    unseen=set(range(2*n)); out=[]
    while unseen:
        a=unseen.pop();todo=[a];comp={a}
        while todo:
            i=todo.pop()
            for f in range(4):
                if f==excluded:continue
                j=n+p[f][i] if i<n else ip[f][i-n]
                if j in unseen:
                    unseen.remove(j);todo.append(j);comp.add(j)
        out.append(comp)
    return out
assert len(components())==1
links=[]
for f in range(4):
    cc=components(f)
    assert len(cc)==1
    comp=cc[0]
    vertices={rows[i][k] for i in comp for k,(a,b) in enumerate(E) if f not in (a,b)}
    chi=len(vertices)-len(comp)//2
    links.append((len(comp),len(vertices),chi,1-chi//2))
assert links==[(36,8,-10,6),(36,8,-10,6),(36,12,-6,4),(36,12,-6,4)]
# Actual owner compatibility of Uemura shared star witness: every target low
# star has distinct adjacent vs opposite owner sets, all adjacent degree 12.
for u,d in enumerate(degree):
    if d!=6:continue
    ownrows=[row for row in rows if row[0]==u]
    assert len(ownrows)==6
    adj={row[k] for row in ownrows for k in (1,2,4,5)}
    opp={row[3] for row in ownrows}
    assert adj.isdisjoint(opp) and u not in adj|opp
    assert set(degree[x] for x in adj)=={12}
    assert set(degree[x] for x in opp)<={12,24}
# Rational square comparisons supporting q>=1+C^2/7 and delta<=9/8,
# and discriminant of strictly positive quadratic.
assert F(97,56)**2>3>F(29,17)**2
assert F(169,16)-12<0
ue_checks=0
for k in range(1500,2415):
    C=F(k,1000)
    q=1+C*C/7
    delta=F(9,8)
    assert (C-1)*(2*delta+1)<2+4*C*C/7<=2*q*q
    assert (2*q*q-(C-1)*delta)/(2*q*q+C-1)>F(1,2)
    ue_checks+=1
print('PASS',corner_count,'exact corners;',random_count,'rational box checks;',
      face_checks,'actual face-owner equalities;',len(classes),'actual owners;',
      len(rows),'tetrahedra;',ue_checks,'rational all-C lower-bound checks')
print('degree counts:',dict(Counter(degree)),'link genera:',[x[3] for x in links])
print('exact target margins:',[str(x) for x in margins])
