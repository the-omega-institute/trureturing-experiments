"""Exact finite checks of strict row feasibility <=> a positive definite Z-matrix.
This program uses rational elimination, not an external solver or executable.
"""
from pathlib import Path
from fractions import Fraction as F
import json,hashlib,random
B=Path(__file__).parent
count=0
def check(x):
    global count
    assert x;count+=1

def mv(A,x):return [sum(a*b for a,b in zip(row,x)) for row in A]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def solve(A,b):
    n=len(A);T=[[F(v) for v in A[i]]+[F(b[i])] for i in range(n)]
    for k in range(n):
        assert T[k][k]!=0
        pivot=T[k][k];T[k]=[x/pivot for x in T[k]]
        for i in range(n):
            if i==k:continue
            z=T[i][k];T[i]=[x-z*y for x,y in zip(T[i],T[k])]
    return [row[-1] for row in T]

def pivots(A):
    n=len(A);T=[[F(x) for x in row] for row in A];out=[]
    for k in range(n):
        out.append(T[k][k]);assert T[k][k]>0
        for i in range(k+1,n):
            for j in range(k+1,n):T[i][j]-=T[i][k]*T[k][j]/T[k][k]
    return out

rng=random.Random(2782026)
for _ in range(300):
    n=rng.randrange(1,6);M=[[0]*n for i in range(n)]
    for i in range(n):
        for j in range(i,n):M[i][j]=M[j][i]=rng.randrange(1,6)
    rows=mv(M,[1]*n);theta=[F(a)+F(rng.randrange(1,8),7) for a in rows]
    L=[[(theta[i] if i==j else F(0))-M[i][j] for j in range(n)] for i in range(n)]
    check(all(x>0 for x in pivots(L)))
    w=solve(L,[1]*n)
    check(mv(L,w)==[1]*n and all(x>0 for x in w))
    check(all(a<theta[i]*w[i] for i,a in enumerate(mv(M,w))))
    # Rational scaling makes an integer witness without changing admission.
    import math,functools
    q=functools.reduce(math.lcm,(x.denominator for x in w),1)
    wi=[int(q*x) for x in w]
    check(all(x>0 for x in wi) and all(a<theta[i]*wi[i] for i,a in enumerate(mv(M,wi))))
    z=[F(rng.randrange(-5,6),3) for i in range(n)]
    neg=[max(-x,F(0)) for x in z];pos=[max(x,F(0)) for x in z]
    check(dot(neg,mv(L,pos))<=0)
    check(dot(neg,mv(L,z))<=-dot(neg,mv(L,neg)))
    if any(x>0 for x in neg):check(dot(neg,mv(L,neg))>0)
    # Exact Laplacian boundary: positive semidefinite is insufficient for STRICT rows.
    L0=[[(rows[i] if i==j else 0)-M[i][j] for j in range(n)] for i in range(n)]
    check(mv(L0,[1]*n)==[0]*n)
    check(dot(z,mv(L0,z))==sum(F(M[i][j],2)*(z[i]-z[j])**2 for i in range(n) for j in range(n)))
    check(mv(M,[1]*n)==rows) # y=1 gives the exact weak dual obstruction.

report=dict(status='pass',exact_assertions=count,strict_feasibility_reduction_checked_on_finite_examples=True,
            external_executables_called=False,native_matrix_replay=False,Lean_verified=False,
            source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(B/'comparison-matrix-diagnostics.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
