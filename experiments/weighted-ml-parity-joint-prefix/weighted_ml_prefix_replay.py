#!/usr/bin/env python3
"""Independent exact replay for weighted acyclic ML parity Pfaffians.

Python 3 standard library only. Sparse bivariate polynomials use ordinary t,z
coefficients (not EGF derivative coefficients). Literal state reference uses
actual bits, including bit zero, and explicit idle attempts; no pair paths.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial
import random

ZERO={}
ONE={(0,0):F(1)}
def add(a,b):
    c=dict(a)
    for k,v in b.items():
        c[k]=c.get(k,F(0))+v
        if not c[k]: del c[k]
    return c
def scale(a,v):
    return {k:t*v for k,t in a.items() if t*v}
def shift(a,dt=0,dz=0):
    return {(m+dt,k+dz):v for (m,k),v in a.items()}
def mul(a,b,H):
    c={}
    for (m,k),u in a.items():
        for (mm,kk),v in b.items():
            if m+mm>H: continue
            h=(m+mm,k+kk)
            c[h]=c.get(h,F(0))+u*v
    return {k:v for k,v in c.items() if v}
def pf(A,H,L):
    @lru_cache(None)
    def rec(L):
        if not L: return ONE
        s={}
        for k in range(1,len(L)):
            term=mul(A[L[0]][L[k]],rec(L[1:k]+L[k+1:]),H)
            s=add(s,scale(term,(-1)**(k+1)))
        return s
    return rec(tuple(L))
def matrix(K,theta,y):
    N=len(theta)
    d=N+1+(N+1)%2
    u=[F(1)]+[1-t for t in theta]+[F(1)]*(d-N-1)
    v=[F(y)]+list(theta)+[F(0)]*(d-N-1)
    return [[add(scale(ONE,u[a]*u[b]),scale(K[a][b] if b<=N else ZERO,
                       (-1)**(b-a-1)*v[a]*v[b])) if a<b else ZERO
             for b in range(d)] for a in range(d)]
def actual_kernel(p):
    N=len(p)-1
    K=[[{} for _ in p] for _ in p]
    for b in range(1,N+1):
        K[0][b]={(0,b):F(1)}
    for rank in range(3,2*N):
        for a in range(1,N):
            b=rank-a
            if not a<b<=N: continue
            c=K[a][b-1] if b>a+1 else ONE
            K[a][b]=scale(shift(add(scale(K[a-1][b],p[a]),scale(c,p[b])),dz=1),1/(p[a]+p[b]))
    return K
def attempt_kernel(p,H):
    N=len(p)-1
    G=[[{} for _ in p] for _ in p]
    for m in range(H):
        for a in range(N):
            for b in range(a+1,N+1):
                # Coefficient extraction from the pair differential equation.
                prev=lambda Q:{(0,k):v for (t,k),v in Q.items() if t==m}
                c=prev(G[a][b-1]) if b>a+1 else (ONE if m==0 else ZERO)
                x=add(scale(prev(G[a][b]),-p[a]-p[b]),shift(scale(c,p[b]),dz=1))
                if a: x=add(x,shift(scale(prev(G[a-1][b]),p[a]),dz=1))
                G[a][b]=add(G[a][b],scale(shift(x,dt=m+1),F(1,m+1)))
    return G
def literal_change_laws(p):
    N=len(p)-1
    # All N+1 actual bits; choose i on each active update. Model zero as a real bit.
    E={}
    for x in range(1<<(N+1)):
        if x>>1==0: E[x]=ONE;continue
        active=[i for i in range(1,N+1) if x>>i&1]
        den=sum(p[i] for i in active)
        val={}
        for i in active:
            # Update actual adjacent block, not parity marker.
            nxt=(x&~(1<<i)) ^ (1<<(i-1))
            assert nxt<x
            val=add(val,scale(shift(E[nxt],dz=1),p[i]/den))
        E[x]=val
    return E
def literal_attempt_laws(p,H):
    N=len(p)-1
    idle=1-sum(p)
    assert idle>=0
    states=1<<(N+1)
    E=[ONE if x>>1==0 else ZERO for x in range(states)]
    hist=[E]
    for m in range(1,H+1):
        nxt=[]
        for x in range(states):
            if x>>1==0: nxt.append(ONE);continue
            val=scale(E[x],idle)
            for i in range(1,N+1):
                if x>>i&1:
                    z=(x&~(1<<i)) ^ (1<<(i-1))
                    val=add(val,scale(shift(E[z],dz=1),p[i]))
                else:
                    val=add(val,scale(E[x],p[i]))
            nxt.append(val)
        E=nxt;hist.append(E)
    return hist
def literal_mix(E,theta,y):
    ans={}
    for x in range(1<<len(theta)):
        wt=F(1)
        for i,t in enumerate(theta):
            wt*=t if x>>i&1 else 1-t
        if x.bit_count()%2: wt*=y
        # initial bit zero fixed to one here (independence is checked below).
        ans=add(ans,scale(E[2*x+1],wt))
    return ans
def indices(x,N):
    S=[i for i in range(1,N+1) if x>>i&1]
    return ([0]+S) if len(S)%2 else S
def egf_to_prefix(P,H):
    # ordinary power coefficients e^t * P times m!
    exp={(m,0):F(1,factorial(m)) for m in range(H+1)}
    v=mul(P,exp,H)
    return [{(0,k):c*factorial(m) for (mm,k),c in v.items() if mm==m}
            for m in range(H+1)]

def run():
    rng=random.Random(290235)
    change=conditional=joint=jointConditional=0
    # Full coefficient vectors; include nonuniform rational and idle probability.
    for N in range(1,6):
        trials=36 if N<5 else 20
        for trial in range(trials):
            r=[F(rng.randint(1,13),rng.randint(1,9)) for _ in range(N)]
            extra=F(rng.randint(0,7),rng.randint(1,9))
            p=[F(0)]+[v/(sum(r)+extra) for v in r]
            theta=[rng.choice([F(0),F(1),F(1,2),F(1,3),F(2,5)]) for _ in range(N)]
            H=rng.randint(0,7)
            K=actual_kernel(p)
            E=literal_change_laws(p)
            for x in range(1<<(N+1)):
                assert E[x]==pf(K,0,indices(x,N)),(N,trial,x,"change")
                conditional+=1
            for y in range(2):
                A=matrix(K,theta,y)
                assert pf(A,0,range(len(A)))==literal_mix(E,theta,y)
                change+=1
            G=attempt_kernel(p,H)
            hist=literal_attempt_laws(p,H)
            for x in range(1<<(N+1)):
                if trial%5==0:
                    v=egf_to_prefix(pf(G,H,indices(x,N)),H)
                    for m in range(H+1):
                        assert hist[m][x]==v[m],(N,trial,x,m,"joint conditional")
                        jointConditional+=1
            for y in range(2):
                A=matrix(G,theta,y)
                v=egf_to_prefix(pf(A,H,range(len(A))),H)
                for m in range(H+1):
                    assert literal_mix(hist[m],theta,y)==v[m],(N,trial,y,m,"joint mixture")
                    joint+=1
    print(dict(change_vectors=change,conditional_change_vectors=conditional,
               joint_prefix_vectors=joint,joint_conditional_prefix_vectors=jointConditional))

if __name__=="__main__":
    run()
