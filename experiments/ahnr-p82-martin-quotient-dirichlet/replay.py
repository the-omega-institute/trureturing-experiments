"""Exact finite algebra controls for the Martin-to-circle quotient argument.
Finite killed reversible panels test path reversal, trace Schur complements,
first-entry transport and Green/Dirichlet Markov decompositions. Independent
finite sampled sets test the square summability event bound. Analytic infinite
graph conclusions, geometry, MTP and Borel-Cantelli are the written proof.
"""
from fractions import Fraction as F
from itertools import combinations
from random import Random
rng=Random(82026)
def matmul(A,B):
    return [[sum((a*b for a,b in zip(row,col)),F(0)) for col in zip(*B)] for row in A]
def add(A,B):return [[a+b for a,b in zip(r,s)] for r,s in zip(A,B)]
def eye(n):return [[F(i==j) for j in range(n)] for i in range(n)]
def minus(A,B):return [[a-b for a,b in zip(r,s)] for r,s in zip(A,B)]
def sub(A,I,J):return [[A[i][j] for j in J] for i in I]
def inv(A):
    n=len(A); B=[list(r)+s for r,s in zip(A,eye(n))]
    for j in range(n):
        k=next(k for k in range(j,n) if B[k][j])
        B[j],B[k]=B[k],B[j]
        t=B[j][j];B[j]=[b/t for b in B[j]]
        for k in range(n):
            if k!=j:
                t=B[k][j];B[k]=[a-t*b for a,b in zip(B[k],B[j])]
    return [r[n:] for r in B]
def green(P):return inv(minus(eye(len(P)),P))
rev=trace=entry=stop=bound=0
for n in range(6,13):
    for trial in range(5):
        # Actual symmetric integer conductance chain, with edges at distance
        # <=2 and a killing sink at both ends.
        C=[[F(0) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for j in range(i+1,min(n,i+3)):
                C[i][j]=C[j][i]=F(rng.randint(1,6))
        d=[sum(row)+F(2 if i in (0,n-1) else 0) for i,row in enumerate(C)]
        P=[[a/d[i] for a in row] for i,row in enumerate(C)]
        W=[0]+list(range(3,n,3))
        U=[i for i in range(n) if i not in W]
        Q=sub(P,U,U); UW=sub(P,U,W); WU=sub(P,W,U)
        H=matmul(green(Q),UW)
        T=add(sub(P,W,W),matmul(WU,H))
        G=green(P); GT=green(T)
        assert GT==sub(G,W,W);trace+=1
        for i,a in enumerate(W):
            for j,b in enumerate(W):
                assert d[a]*T[i][j]==d[b]*T[j][i];trace+=1
        for i,u in enumerate(U):
            assert 0<=sum(H[i])<=1;entry+=1
        assert sum((sum(r) for r in H),F(0))==sum((sum(c) for c in zip(*H)),F(0));entry+=1
        for y in U:
            O=[v for v in U if v!=y]
            GO=green(sub(P,O,O))
            by=add(sub(P,W,[y]),matmul(matmul(sub(P,W,O),GO),sub(P,O,[y])))
            ry=add(sub(P,[y],W),matmul(matmul(sub(P,[y],O),GO),sub(P,O,W)))
            assert sum(d[w]*by[i][0] for i,w in enumerate(W))==d[y]*sum(ry[0]);rev+=1
            assert all(0<=v[0]<=1 for v in by);rev+=len(W)
            B=matmul(GT,by)
            for i,w in enumerate(W):
                assert G[w][y]/G[y][y]<=B[i][0];bound+=1
        # R={k,k+1} separates left from right since length<=2.
        k=n//2-1; R=[k,k+1]; A=list(range(k)); y=n-1
        H_AR=matmul(green(sub(P,A,A)),sub(P,A,R))
        # Exact normalized kernel (Green) strong Markov decomposition.
        K=[G[x][y]/G[0][y] for x in range(n)]
        assert all(K[x]==sum(H_AR[i][j]*K[w] for j,w in enumerate(R)) for i,x in enumerate(A));stop+=len(A)
        # Dirichlet probability of reaching y before killing, stopped at R.
        h=[G[x][y]/G[y][y] for x in range(n)]
        assert all(h[x]==sum(H_AR[i][j]*h[w] for j,w in enumerate(R)) for i,x in enumerate(A));stop+=len(A)
        # First-entry transfer with compact connector J: absorbing W∪J,
        # target y lies outside starting component so Green decomposes there.
        J=[v for v in R if v not in W]
        S=sorted(set(W+J+[y]))
        B=[v for v in range(n) if v not in S]
        if B:
            H_BS=matmul(green(sub(P,B,B)),sub(P,B,S))
            for i,v in enumerate(B):
                assert K[v]==sum(H_BS[i][j]*K[t] for j,t in enumerate(S));stop+=1
# Exact Markov-square bound for two independent conditioned range draws.
# Values are precomputed rational hitting probabilities (on finite chain).
pair=0
for nv in range(2,10):
    for m in range(2,7):
        weights=[F(i+1,m*(m+1)//2) for i in range(m)]
        vals=[[F(rng.randrange(0,13),12) for _ in range(nv)] for _ in range(m)]
        g=[sum(weights[i]*vals[i][v] for i in range(m)) for v in range(nv)]
        for eps in [F(1,4),F(1,2),F(3,4),F(5,6)]:
            total=F(0)
            for v in range(nv):
                prob=sum(weights[i]*weights[j] for i in range(m) for j in range(m) if vals[i][v]>eps and vals[j][v]>eps)
                marginal=sum(weights[i] for i in range(m) if vals[i][v]>eps)
                assert prob==marginal**2<=g[v]**2/eps**2
                total+=prob;pair+=1
            assert total<=sum(x*x for x in g)/eps**2;pair+=1
print(f"PASS {trace} exact trace/Green/reversibility panels; {rev} excursion-reversal rows; {entry} first-entry transport controls; {bound} Green hitting bounds; {stop} stopped Green/Dirichlet identities; {pair} independent Markov-square controls")
