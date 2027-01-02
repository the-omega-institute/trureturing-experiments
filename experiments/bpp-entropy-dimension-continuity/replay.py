"""Exact finite controls for conditioned Markov entropy and edge KL reversal.
The conditional ray count, stationarity on the actual PPP and infinite
boundary arguments are analytic in the written proof, not simulated here.
"""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import product
from random import Random
rng=Random(2617)

from functools import lru_cache
@lru_cache(None)
def logvec(x):
    out=defaultdict(int)
    for n,sgn in [(x.numerator,1),(x.denominator,-1)]:
        p=2
        while p*p<=n:
            while n%p==0:out[p]+=sgn;n//=p
            p+=1
        if n>1:out[n]+=sgn
    return out
def addlog(out,x,w):
    if w:
        assert x>0
        for p,a in logvec(x).items():out[p]+=w*a
def clean(A):return {p:v for p,v in A.items() if v}
def H(row):
    out=defaultdict(Q)
    for p in row:
        if p:addlog(out,p,-p)
    return out
def adds(A,B,c=Q(1)):
    for p,v in B.items():A[p]+=c*v
def mul(A,B):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def powers(P,n):
    k=len(P); out=[[[Q(i==j) for j in range(k)] for i in range(k)]]
    for _ in range(n):out.append(mul(out[-1],P))
    return out
# Actual gambler's-ruin chain with finite absorbing boundary, harmonic
# endpoint laws, conditioned Markov law and exact path factorization.
D=0;pathchecks=0;mix=0
for m in range(3,10):
    P=[[Q(0) for _ in range(m+1)] for _ in range(m+1)]
    P[0][0]=P[m][m]=Q(1)
    for i in range(1,m):P[i][i-1]=P[i][i+1]=Q(1,2)
    for label in (0,1):
        h=[Q(i if label==1 else m-i,m) for i in range(m+1)]
        assert all(h[i]==sum(P[i][j]*h[j] for j in range(m+1)) for i in range(m+1));D+=m+1
        V=[i for i in range(m+1) if h[i]]
        T=[[P[i][j]*h[j]/h[i] for j in V] for i in V]
        assert all(sum(row)==1 for row in T);D+=len(V)
        for start in range(1,m):
            states={(start,):Q(1)}
            for n in range(1,6):
                new={}
                for path,w in states.items():
                    for j,p in enumerate(P[path[-1]]):
                        if p:new[path+(j,)]=w*p
                states=new
                total=Q(0)
                for path,w in states.items():
                    wcond=w*h[path[-1]]/h[start]
                    if wcond:
                        prod=Q(1)
                        for i,j in zip(path,path[1:]):prod*=P[i][j]*h[j]/h[i]
                        assert prod==wcond;pathchecks+=1
                    total+=wcond
                assert total==1
        # exact entropy binary partition bound's algebraic identity
        A=powers(T,5)
        for n in range(1,6):
            for row in A[n]:
                j=len(row)//2
                p=sum(row[:j]);q=sum(row[j:])
                rhs=H([p,q])
                if p:adds(rhs,H([x/p for x in row[:j]]),p)
                if q:adds(rhs,H([x/q for x in row[j:]]),q)
                assert clean(rhs)==clean(H(row));mix+=1
# Reversible finite stationary kernels: formal log coefficients of
# I(prefix_k;X_n) equal endpoint entropy difference after stationarity.
# Prefix can be replaced by X_k by exact Markov property. We test the
# stationary identity, not claim finite chain has nontrivial boundary.
MI=0;REV=0
for n in range(3,9):
    conduct=[[Q(0) for _ in range(n)] for _ in range(n)]
    for i in range(n-1):conduct[i][i+1]=conduct[i+1][i]=Q(rng.randint(1,5))
    for i in range(n-2):
        if rng.randrange(2):conduct[i][i+2]=conduct[i+2][i]=Q(rng.randint(1,5))
    # add laziness at all vertices for regular finite support probabilities
    for i in range(n):conduct[i][i]=Q(rng.randint(1,5))
    d=[sum(row) for row in conduct];pi=[v/sum(d) for v in d]
    P=[[v/d[i] for v in row] for i,row in enumerate(conduct)]
    assert all(sum(pi[i]*P[i][j] for i in range(n))==pi[j] for j in range(n))
    A=powers(P,6)
    HH=[]
    for M in A:
        out=defaultdict(Q)
        for i,row in enumerate(M):
            for p in row:
                if p:out[p]-=pi[i]*p
        HH.append(out)
    for m in range(1,7):
        for k in range(1,m+1):
            out=defaultdict(Q)
            for o,x,y in product(range(n),repeat=3):
                w=pi[o]*A[k][o][x]*A[m-k][x][y]
                if w:
                    out[A[m-k][x][y]]+=w
                    out[A[m][o][y]]-=w
            rhs=defaultdict(Q);adds(rhs,HH[m]);adds(rhs,HH[m-k],Q(-1))
            assert clean(out)==clean(rhs);MI+=1
    # KL disintegration and edge reversal with arbitrary rational marked
    # laws mu_i (stationarity only of oriented environment edge).
    mu=[[Q(rng.randint(1,7)) for _ in range(4)] for _ in range(n)]
    mu=[[x/sum(row) for x in row] for row in mu]
    M0={};M1={}
    for i,j in product(range(n),repeat=2):
        for xi in range(4):
            M0[i,j,xi]=pi[i]*P[i][j]*mu[i][xi]
            M1[i,j,xi]=pi[i]*P[i][j]*mu[j][xi]
            assert M1[i,j,xi]==pi[j]*P[j][i]*mu[j][xi]
            REV+=1
    lhs=defaultdict(Q);rhs=defaultdict(Q)
    for i,j,xi in M0:
        if M1[i,j,xi]:
            addlog(lhs,M1[i,j,xi]/M0[i,j,xi],M1[i,j,xi])
            addlog(rhs,mu[j][xi]/mu[i][xi],pi[i]*P[i][j]*mu[j][xi])
    assert clean(lhs)==clean(rhs);REV+=1
print(f"PASS {D} exact harmonic/Doob stochastic rows; {pathchecks} genuine conditioned path factorization controls; {mix} exact binary entropy partition identities; {MI} stationary prefix-entropy difference identities; {REV} exact oriented-edge KL disintegration/reversal controls")
