"""Exact fixed-action half-duplex row certificates; Python standard library."""
from itertools import product, combinations
from collections import Counter

F = ((0,4),(2,5),(4,2),(5,0),(7,7))
T = ((0,5),(2,4),(4,0),(5,2),(7,7))

def event(x):
    if x < 4:
        return (x//2, x%2)
    if x < 6:
        return (x-4, x-2)
    return (x-4, x-6)

def directed(u, v):
    silent = mismatch = False
    for x,y in zip(u,v):
        a,b = event(x)[0],event(y)[1]
        if a>=2 and b>=2: silent = True
        elif a>=2: mismatch |= a-2 != b
        elif b>=2: mismatch |= a != b-2
    return silent, mismatch

def compatible(u,v):
    s,m=directed(u,v)
    t,n=directed(v,u)
    return (not s or m) and (not t or n) and (m or n)

def good(rows):
    return len(set(rows)) == len(rows) and all(compatible(a,b) for a,b in combinations(rows,2))

def projections(rows):
    return [len({(r[i],r[j]) for r in rows}) for i,j in ((0,1),(2,3),(0,2),(1,3),(0,3),(1,2))]

def family(copies):
    return [u+v for u,C in zip(F,copies) for v in C]

assert good(F) and good(T)
cross = 0
for U,V in ((F,T),(T,F)):
    for u,v in product(U,V):
        s,m=directed(u,v)
        assert not s or m
        cross += 1
assert cross==50

patterns = [set(range(4))] + [{2*a+b,4+a,6+b} for a,b in product(range(2),repeat=2)]
assert all(sum(x in P for P in patterns)==2 for x in range(8))
for P in patterns:
    assert all(not directed((x,),(y,))[1] for x,y in product(P,P))

copies_count = 0
for bits in product((0,1),repeat=5):
    R=family([T if b else F for b in bits])
    assert len(R)==25 and good(R)
    assert projections(R)==([5,9,25,25,25,25] if len(set(bits))==2 else [5,5,25,25,25,25])
    assert all(sum(r[i] in P for r in R)==10 for i,P in product(range(4),patterns))
    copies_count += 1

def flip(f,x):
    return x^(f if x<4 else f//2 if x<6 else f%2)
def exchange(x):
    return (0,2,1,3,6,7,4,5)[x]
def orbitcopy(a,b,e,p):
    R=[]
    for x,y in F:
        u,v=flip(a,x),flip(b,y)
        if e: u,v=exchange(u),exchange(v)
        if p: u,v=v,u
        R.append((u,v))
    return tuple(sorted(R))
orbit=sorted({orbitcopy(*d) for d in product(range(4),range(4),range(2),range(2))})
assert len(orbit)==16 and all(good(C) for C in orbit)
C={}
for i,j in combinations(range(5),2):
    table=[[all(compatible(F[i]+u,F[j]+v) for u,v in product(A,B)) for B in orbit] for A in orbit]
    C[i,j]=table
    assert sum(map(sum,table))==(256 if (i,j) in ((0,1),(2,3)) else 32)
common=C[0,2]
for ij,t in C.items():
    if ij not in ((0,1),(2,3)): assert t==common
partner=[]
for i,row in enumerate(common):
    assert row[i] and sum(row)==2
    partner.append(next(j for j,x in enumerate(row) if x and i!=j))
assert all(partner[partner[i]]==i and partner[i]!=i for i in range(16))
for i,j in enumerate(partner):
    A,B=orbit[i],orbit[j]
    assert len(set(A)|set(B))==9
    assert all({u[k] for u in A}=={u[k] for u in B} and len({u[k] for u in A})==5 for k in range(2))

assignments=[]
def enumerate_valid(a):
    i=len(a)
    if i==5:
        assignments.append(tuple(a)); return
    for k in range(16):
        if all(C[j,i][v][k] for j,v in enumerate(a)):
            enumerate_valid(a+[k])
enumerate_valid([])
assert len(assignments)==256
dist=Counter()
for a in assignments:
    R=family([orbit[i] for i in a])
    assert good(R)
    n=len(set(a))
    assert n in (1,2)
    dist[n]+=1
    assert projections(R)==([5,5,25,25,25,25] if n==1 else [5,9,25,25,25,25])
assert dist=={1:16,2:240}
# Higher even lengths: explicit parity-controlled samples, proof is in the text.
for m in (2,3,4):
    labels=product(range(5),repeat=m-1)
    R=[sum((F[i] for i in a),())+v for a in labels for v in (T if sum(a)%2 else F)]
    assert len(R)==5**m and good(R)
    assert all(len({r[k] for r in R})==5 for k in range(2*m))
    assert all(len({(r[2*k],r[2*k+1]) for r in R})==(5 if k<m-1 else 9) for k in range(m))
print(f"directed F/T crosses={cross}; F/T families={copies_count}; orbit copies={len(orbit)}; compatible assignments={len(assignments)}; constant={dist[1]}; nonproduct={dist[2]}; higher parity samples PASS")
