#!/usr/bin/env python3
"""Exact full signed cross-polytope flag/quantum rank replay.
Finite panels supplement the all-d analytic signed-prefix proof.
No external dependencies, no floats.
"""
from itertools import permutations, product
from math import factorial
from collections import defaultdict
from fractions import Fraction as F
from random import Random

def orient(w):
    a=tuple(map(abs,w))
    return (sum(x>y for i,x in enumerate(a) for y in a[i+1:])+sum(x<0 for x in w))%2

def step(w):return w[1:]+(-w[0],)
def orbit(w):
    O=[]
    for _ in range(2*len(w)):
        O.append(w);w=step(w)
    assert w==O[0] and len(set(O))==len(O)
    return O
def canonical(w):return next(v for v in orbit(w) if v[0]==1)
def corr(w):
    a=list(w);i=3 if any(abs(v)==1 for v in a[1:3]) else 1
    a[i],a[i+1]=a[i+1],a[i]
    return tuple(a)
def flag(w):
    a=0;out=[]
    for v in w:
        i=2*(abs(v)-1)+(v<0)
        a |= 1<<i
        out.append(a)
    return tuple(out)
def reflect(w):return tuple(-v if abs(v)==1 else v for v in w)
def row(x,j):return x[:j]+x[j+1:]
def signed_perms(d):
    return [tuple(a*b for a,b in zip(p,s)) for p in permutations(range(1,d+1)) for s in product((-1,1),repeat=d)]
def reps(d):
    return [(1,)+tuple(a*b for a,b in zip(p,s)) for p in permutations(range(2,d+1)) for s in product((-1,1),repeat=d-1)]
def independent(block,flags,d):
    assert len(set(block))==len(block)
    assert all(len({flags[w][j] for w in block})==len(block) for j in range(d))

D3=[
[(-1,-2,3),(1,-3,2),(-2,1,3),(2,-1,3),(-3,-1,2),(3,1,2)],
[(-1,2,-3),(1,-2,-3),(2,1,-3),(-2,3,-1),(-3,-2,-1),(3,2,-1)],
[(1,2,3),(-1,3,2),(-2,-1,-3),(2,-3,-1),(-3,1,-2),(3,-2,1)],
[(-1,-3,-2),(1,3,-2),(-2,-3,1),(2,3,1),(3,-1,-2),(-3,2,1)]]

def charts(d):
    W=signed_perms(d); flags={w:flag(w) for w in W}; ss={w:orient(w) for w in W}
    assert len(set(flags.values()))==2**d*factorial(d)
    C=2**(d-1)*factorial(d-1);c=C//2
    P={0:[],1:[]};palette={}; seen=set()
    full=modified=correction=incidence=0
    for o in reps(d):
        O=orbit(o)
        assert o[0]==1
        independent(O,flags,d)
        full+=len(O)*d
        assert not (seen&set(O));seen.update(O)
        assert all(ss[w]==(ss[o]+i*d)%2 for i,w in enumerate(O))
        if d%2==0:P[ss[o]].append(O)
        elif d>=5:
            for w in O:
                v=corr(w)
                assert corr(v)==w and orient(v)!=orient(w)
                assert canonical(v)!=canonical(w)
                assert orient(canonical(v))!=orient(canonical(w))
                correction+=1
            for eps in (0,1):
                B=[w if ss[w]==eps else corr(w) for w in O]
                assert all(ss[w]==eps for w in B)
                independent(B,flags,d)
                modified+=len(B)*d
                # In odd d, one opposite-parity row for each unsigned start;
                # both exceptional corrections at distinct unsigned starts.
                bad=[w for w in O if ss[w]!=eps]
                assert len({abs(w[0]) for w in bad})==d
                exceptions=[w for w in bad if any(abs(v)==1 for v in w[1:3])]
                assert len(exceptions)==2
                if ss[o]==0:P[eps].append(B)
    assert seen==set(W)
    if d==3:
        P[0]=D3
        P[1]=[[reflect(w) for w in B] for B in D3]
        for eps in (0,1):
            for B in P[eps]:
                independent(B,flags,d)
                modified+=len(B)*d
    for eps in (0,1):
        assert len(P[eps])==c
        for i,B in enumerate(P[eps]):
            for w in B:
                assert ss[w]==eps and w not in palette
                palette[w]=(eps,i)
        assert sum(1 for w in W if w[0]==1 and ss[w]==eps)==c
    assert len(palette)==len(W)
    # Actual incidence: all valid row labels by deletion have exactly two
    # signed completions, with top deletion flipping last sign.
    for j in range(d):
        rows=defaultdict(list)
        for w,x in flags.items():rows[row(x,j)].append(w)
        assert len(rows)==len(W)//2
        for rr,(w,v) in rows.items():
            assert ss[w]!=ss[v]
            u=list(w)
            if j<d-1:u[j],u[j+1]=u[j+1],u[j]
            else:u[-1]=-u[-1]
            assert tuple(u)==v and flags[w][j]!=flags[v][j]
            incidence+=2
    return flags,ss,P,palette,(full,modified,correction,incidence)

def matmul(A,B):return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]
def transpose(A):return [list(a) for a in zip(*A)]
def gram(L):return matmul(transpose(L),L) if L else [[F(0)]*3 for _ in range(3)]
def rank(A):
    A=[list(map(F,a)) for a in A];r=0
    if not A:return 0
    for j in range(len(A[0])):
        pivot=next((i for i in range(r,len(A)) if A[i][j]),None)
        if pivot is None:continue
        A[r],A[pivot]=A[pivot],A[r];z=A[r][j]
        A[r]=[v/z for v in A[r]]
        for i in range(r+1,len(A)):
            z=A[i][j];A[i]=[v-z*w for v,w in zip(A[i],A[r])]
        r+=1
    return r
def add(A,B):return [[a+b for a,b in zip(x,y)] for x,y in zip(A,B)]
def scale(t,A):return [[t*a for a in x]for x in A]
def tr(A):return sum(A[i][i]for i in range(len(A)))
def nz(A):return any(x for r in A for x in r)
Ls=[[],[[1,2,0]],[[1,0,1],[0,1,2]],[[1,0,0],[1,1,0],[0,1,1]]]
def quantum(d,R):
    flags,ss,P,palette,_=R
    c=2**(d-2)*factorial(d-1); valid=set(flags.values());Fcount=len(flags)
    controls=noncomm=singular=coherences=0
    for i,La in enumerate(Ls):
      for j,Lb in enumerate(Ls):
        if i+j==0:continue
        A,B=gram(La),gram(Lb);total=add(A,B);s=rank(total)
        assert rank(A)==i and rank(B)==j
        norm=F(2,Fcount*tr(total));A,B=scale(norm,A),scale(norm,B);T=add(A,B)
        assert F(Fcount,2)*tr(T)==1 and c*(i+j)>=c*s
        if matmul(A,B)!=matmul(B,A):noncomm+=1
        if min(i,j)<3:singular+=1
        G={}
        for eps,Q in enumerate((A,B)):
            if not nz(Q):continue
            for B0 in P[eps]:
                for w in B0:
                    for v in B0:
                        x,y=flags[w],flags[v]
                        assert x in valid and y in valid
                        if w!=v:
                            assert all(a!=b for a,b in zip(x,y))
                            coherences+=1
                        assert (x,y) not in G;G[x,y]=Q
        for j0 in range(d):
            reduced={}
            for (x,y),M in G.items():
                if x[j0]!=y[j0]:continue
                u,v=row(x,j0),row(y,j0)
                assert u==v
                reduced[u,v]=add(reduced.get((u,v),[[F(0)]*3 for _ in range(3)]),M)
            valid_rows={row(x,j0)for x in valid}
            assert len(reduced)==len(valid_rows)==Fcount//2
            assert all(M==T and u==v and u in valid_rows for (u,v),M in reduced.items())
            controls+=len(reduced)
        if i==0 or j==0:assert c*(i+j)==c*s
    assert noncomm and singular
    return (controls,noncomm,singular,coherences)

tot=[0]*4; qt=[0]*4
for d in (3,4,5,6):
    R=charts(d);tot=[a+b for a,b in zip(tot,R[-1])]
    print("d",d,"c",2**(d-2)*factorial(d-1),"full/modified prefixes, involutions, literal incidences",R[-1],flush=True)
    if d in (3,4):
        q=quantum(d,R);qt=[a+b for a,b in zip(qt,q)]
        print("actual full reduced Q blocks, noncomm, singular, full nonzero coherences",q,flush=True)
# Exact larger odd-dimensional wrap controls on sampled signed cyclic orders;
# not a substitute for the analytic all-d proof.
rng=Random(216668)
extra=0
for d in (7,9,11,13):
    for _ in range(100):
        a=list(range(2,d+1));rng.shuffle(a)
        o=(1,)+tuple(v*rng.choice((-1,1))for v in a)
        O=orbit(o)
        for eps in (0,1):
            B=[w if orient(w)==eps else corr(w)for w in O]
            flags={w:flag(w)for w in B}
            independent(B,flags,d)
            assert all(orient(w)==eps for w in B)
            extra+=len(B)*d
print("PASS totals",tot,qt,"larger odd exact prefix controls",extra)
