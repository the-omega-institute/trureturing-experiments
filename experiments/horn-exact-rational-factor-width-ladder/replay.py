#!/usr/bin/env python3
"""Independent exact replay for Eriksson's credited CP5 Horn witness."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from collections import Counter

N = 5
V = range(N)
e = [tuple(int(i == j) for i in V) for j in V]
edges = [(i, (i+1) % N) for i in V]
edge_sets = [frozenset(z) for z in edges]
P = [[int(i in edge_sets[j]) for j in V] for i in V]
T = [[3 if i == j else int(frozenset((i,j)) in edge_sets) for j in V] for i in V]
A = [[8 if i == j else (5 if frozenset((i,j)) in edge_sets else 1) for j in V] for i in V]
H = [[1 if i == j or frozenset((i,j)) not in edge_sets else -1 for j in V] for i in V]

def trans(M):
    return list(map(list,zip(*M)))

def mm(M,L):
    Lt = trans(L)
    return [[sum(a*b for a,b in zip(row,c)) for c in Lt] for row in M]

def gram(cols,weights=None):
    if weights is None:
        weights=[1]*len(cols)
    return [[sum(w*c[i]*c[j] for w,c in zip(weights,cols)) for j in V] for i in V]

def det(M):
    M=[list(map(F,row)) for row in M]
    d=F(1)
    for i in range(len(M)):
        k=next((k for k in range(i,len(M)) if M[k][i]),None)
        if k is None:return F(0)
        if k!=i:M[k],M[i]=M[i],M[k];d=-d
        t=M[i][i];d*=t
        for k in range(i+1,len(M)):
            q=M[k][i]/t
            M[k]=[a-q*b for a,b in zip(M[k],M[i])]
    return d

assert det(P)==2
assert det(T)>0
assert mm(mm(P,T),trans(P))==A
assert sum(A[i][j]*H[i][j] for i,j in product(V,repeat=2))==0
# Scalar real width-five certificate, algebraic relation x^2+z^2=3,xz=1.
# Since T is strictly diagonally dominant, rank(T)=5; P invertible gives rank(A)=5.
assert all(T[i][i] > sum(abs(T[i][j]) for j in V if j!=i) for i in V)

# Weighted rational width six, actual transformed rays and their lift.
t=[F(1), F(2), F(5,2), F(13,5), F(34,13)]
ray=[tuple(F(int(j==i)) + F(int(j==(i+1)%N))/t[i] for j in V) for i in V]
ray.append(tuple(map(F,e[0])))
weights=t+[F(55,34)]
assert all(w>0 for w in weights)
assert gram(ray,weights)==T
lift=[tuple(sum(P[i][j]*v[j] for j in V) for i in V) for v in ray]
assert gram(lift,weights)==A

# Literal ordinary rational width-nine certificate.
C=[(6,3,0,0,0),(6,3,0,0,0),(0,9,1,0,0),(0,3,9,0,0),
   (0,0,5,6,0),(0,0,1,6,0),(0,0,0,6,6),(0,0,0,0,6),(6,0,0,0,6)]
assert all(x>=0 for v in C for x in v)
assert all(frozenset(i for i,x in enumerate(v) if x) in edge_sets or sum(bool(x) for x in v)==1 for v in C)
assert gram(C)==[[36*x for x in row] for row in T]
PC=[tuple(sum(P[i][j]*v[j] for j in V) for i in V) for v in C]
assert gram(PC)==[[36*x for x in row] for row in A]

# Exhaust all width-eight support multisets once one mandatory edge per edge is selected.
pattern_counts=Counter()
for s in range(2):
    for extras in combinations_with_replacement(range(N),3-s):
        for singletons in combinations_with_replacement(V,s):
            supports=edge_sets+[edge_sets[i] for i in extras]+[frozenset({i}) for i in singletons]
            assert len(supports)==8
            deg=[sum(i in S for S in supports) for i in V]
            if min(deg)<3:continue
            pattern_counts[s]+=1
            if s:
                assert len(set(extras))==2
                assert not (edge_sets[extras[0]] & edge_sets[extras[1]])
                assert set(singletons)==set(V)-set().union(*(edge_sets[i] for i in extras))
                assert deg==[3]*N
            else:
                assert len(set(extras))==3
                assert sorted(deg)==[3,3,3,3,4]
            good=[(i,j) for i,j in edges if deg[i]==deg[j]==3 and sum(i in S and j in S for S in supports)==2]
            assert good
assert pattern_counts=={0:5,1:5}

# Exact modular controls for primitive denominators.
n3=0
for a,b,d in product(range(3),repeat=3):
    if (a*a+b*b-3*d*d)%3==0:
        assert a==b==0
        n3+=1
assert n3==3
n4=0
for a,b,c,d in product(range(4),repeat=4):
    if (a*a+b*b+c*c-3*d*d)%4==0:
        if d%2==0:assert a%2==b%2==c%2==0
        else:assert a%2==b%2==c%2==1
        n4+=1
assert n4==32
for a,b,c,d in product((1,3),repeat=4):
    # Two odd coordinates in an integral localisation: cross-numerators even.
    assert (a*b+c*d)%2==0
print("PASS Horn P/T/A map; weighted 6 Gram; ordinary 9 Gram; width-8 patterns",dict(sorted(pattern_counts.items())),"mod-3",n3,"mod-4",n4)
