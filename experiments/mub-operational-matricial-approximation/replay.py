"""Exact local controls for density-cutoff coarea and frame polynomial identities.
Proof is analytic; finite checks do not claim any global existence/no-go.
"""
from fractions import Fraction as F
from random import Random
from itertools import product

def eye(n):return [[F(i==j) for j in range(n)] for i in range(n)]
def tr(A):return list(map(list,zip(*A)))
def add(A,B):return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def scale(A,c):return [[x*c for x in a] for a in A]
def mul(A,B):return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]
def diag(a):return [[x if i==j else F(0) for j in range(len(a))] for i,x in enumerate(a)]
def comm(A,B):return add(mul(A,B),scale(mul(B,A),-1))
def hs2(A):return sum(x*x for a in A for x in a)
def outer(v):return [[x*y for y in v] for x in v]
def house(v):return add(eye(len(v)),scale(outer(v),-2/sum(x*x for x in v)))
def poly3(A,t):
    return add(add(mul(mul(A,A),A),scale(mul(A,A),-3)),add(scale(A,3-3*t),scale(eye(len(A)),-(1-3*t+2*t*t))))
rng=Random(20270102); cuts=0; frames=0
for d in range(2,13):
 for _ in range(40):
    sq=[F(rng.randrange(0,8),rng.randrange(1,9)) for _ in range(d)]
    ds=[x*x for x in sq]
    if not any(ds):continue
    D=diag(ds)
    v=[F(rng.randrange(1,9),rng.randrange(1,9)) for _ in range(d)]
    P=scale(outer(v),1/sum(x*x for x in v)); assert mul(P,P)==P
    E=[[F(rng.randrange(-4,5),rng.randrange(1,6)) for _ in range(d)] for _ in range(d)]
    thresholds=sorted({F(0),*ds}); c=r=e=F(0)
    for u,w in zip(thresholds,thresholds[1:]):
        t=(u+w)/2;J=diag([F(x>t) for x in ds])
        c+=(w-u)*hs2(comm(J,P));r+=(w-u)*sum(x>t for x in ds)
        e+=(w-u)*hs2(mul(E,J))
    rhs=sum(abs(ds[i]-ds[j])*P[i][j]**2 for i in range(d) for j in range(d))
    assert c==rhs and r==sum(ds)
    assert e==sum(ds[j]*E[i][j]**2 for i in range(d) for j in range(d))
    u=hs2(comm(diag(sq),P));w=sum((sq[i]+sq[j])**2*P[i][j]**2 for i in range(d) for j in range(d))
    assert c*c<=u*w and w<=4*r
    cuts+=1
for d in range(2,8):
 for _ in range(12):
    bases=[house([F(rng.randrange(1,8)) for _ in range(d)]) for _ in range(3)]
    ids=[rng.randrange(d) for _ in range(3)]
    T=[[basis[i][j] for basis,j in zip(bases,ids)] for i in range(d)]
    S=mul(T,tr(T)); G=mul(tr(T),T); t=F(1,d)
    assert mul(S,poly3(S,t))==mul(mul(T,poly3(G,t)),tr(T))
    frames+=1
print('PASS: exact cutoff layer cake/Cauchy controls',cuts,'literal frame-polynomial controls',frames)
