#!/usr/bin/env python3
"""Exact independent replay for positive intrinsic and transient saturation."""
from fractions import Fraction as F
from itertools import product
from math import gcd, lcm, prod, ceil
from random import Random
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
rng=Random(20261230)

def records(ds, aux=False, connect=True):
    R=[]
    blocks=2 if aux else 1
    for i,d in enumerate(ds):
        for h,k,s in product(range(blocks),range(d),(1,-1)):
            u=(i,h,k)
            v=(i,h,k if s==1 else (k+1)%d)
            color=i if (h==0 and s==1) or (h==1 and s==-1 and k==0) else -1
            R.append((u,v,color,i,h,k,s))
    if connect:
        B=[(i,h) for i,d in enumerate(ds) for h in range(blocks)]
        for (i,h),(j,g) in zip(B,B[1:]):
            R.append(((i,h,0),(j,g,0),-1,-1,-1,0,0))
    return R

def mat(R):
    rows=[(k,v) for k in range(3) for v in sorted(set(r[k] for r in R))]
    return Matrix([[int(r[k]==v) for r in R] for k,v in rows]),rows

def margin(R,w):
    out={}
    for r,z in zip(R,w):
        for k in range(3):
            key=(k,r[k]);out[key]=out.get(key,0)+z
    return out

def target(R,ds,ss,m,aux=False):
    out={}
    for r in R:
        for k in range(2):
            u=r[k];out[k,u]=m*(2 if u[1]==0 else 1)
    for r in R:
        if r[3]==-1:
            out[0,r[0]]+=m;out[1,r[1]]+=m
    for i,d in enumerate(ds):out[2,i]=m*(d+ss[i])
    out[2,-1]=m*(sum((2 if aux else 1)*d-s for d,s in zip(ds,ss))+sum(r[3]==-1 for r in R))
    return out

def table(R,t,u,m):
    return [m if i==-1 else ((t[i] if s==1 else 2*m-t[i]) if h==0
                             else (m-u[i] if s==1 else u[i]))
            for a,b,c,i,h,k,s in R]

def nonunit_smith(A):
    D=smith_normal_form(A,domain=ZZ)
    return [abs(int(D[i,i])) for i in range(min(D.rows,D.cols)) if abs(D[i,i])>1]

groups=classes=scales=transient=positive=odd=0
sizes=[[2],[3],[4],[5],[2,4],[3,6],[4,6],[2,3,5],[2,2,4],[3,4,6]]
sizes += [[rng.randrange(2,10) for _ in range(rng.randrange(1,4))] for _ in range(55)]
for ds in sizes:
    expected=nonunit_smith(Matrix.diag(*ds))
    for connect in (False,True):
        R=records(ds,False,connect)
        A,rows=mat(R)
        assert len(set(r[:3] for r in R))==len(R)
        assert nonunit_smith(A)==expected
        Raux=records(ds,True,connect)
        Aa,_=mat(Raux)
        assert not nonunit_smith(Aa)
        groups+=2
        allss=list(product(*(range(d) for d in ds)))
        sslist=allss if len(allss)<=16 else rng.sample(allss,16)
        for ss in sslist:
            t=[1+F(s,d) for d,s in zip(ds,ss)]
            p=table(R,t,[0]*len(ds),1)
            b=target(R,ds,ss,1)
            assert margin(R,p)==b and min(p)>0 and min(b.values())>0
            # Clear all denominators and verify actual positive joint.
            order=lcm(*(d//gcd(d,s) for d,s in zip(ds,ss)))
            den=lcm(*(z.denominator for z in map(F,p)))
            assert den==order
            w=[int(z*den) for z in p]
            assert all(z>0 for z in w) and margin(R,w)==target(R,ds,ss,den)
            # Independently construct all modular residues and first return.
            assert min(m for m in range(1,order+1) if all(m*s%d==0 for d,s in zip(ds,ss)))==order
            for m in range(1,2*order+1):
                q=[m*z for z in p]
                integral=all(F(z).denominator==1 for z in q)
                assert integral==(m%order==0)
                if integral:assert margin(R,q)==target(R,ds,ss,m) and min(q)>0
                scales+=1
            # Positive auxiliary: all named/default targets positive and signed
            # unit lattice membership. Nonnegative feasible iff all residues <= m.
            ta=[F(d+s, d)-F(1,2*d) for d,s in zip(ds,ss)]
            pa=table(Raux,ta,[F(1,2)]*len(ds),1)
            ba=target(Raux,ds,ss,1,True)
            assert margin(Raux,pa)==ba and min(pa)>0 and min(ba.values())>0
            z=table(Raux,[1]*len(ds),ss,1)
            assert margin(Raux,z)==ba
            positive+=1
            for m in range(1,2*max(ds)+1):
                # Brute all active counts and allowed auxiliary negative counts.
                feasible=all(any(d*t+u==m*(d+s) for t in range(2*m+1)
                                 for u in range(m+1)) for d,s in zip(ds,ss))
                res=[m*s%d for d,s in zip(ds,ss)]
                assert feasible==all(r<=m for r in res)
                if feasible:
                    w=table(Raux,[(m*(d+s)-r)//d for d,s,r in zip(ds,ss,res)],res,m)
                    assert min(w)>=0 and margin(Raux,w)==target(Raux,ds,ss,m,True)
                if m>=max(ds)-1:assert feasible
                transient+=1
            classes+=1
for d in range(3,100,2):
    s=(d+1)//2
    assert (d-2)*s%d==d-1
    assert all(m*s%d<=m for m in range(d-1,2*d))
    odd+=1

# General positive rational + signed witness threshold by opposite-column
# synthetic integer matrices. Both signs are actual columns; w>0 and Aw=QAz.
threshold=0
for _ in range(200):
    n=rng.randrange(1,5);Q=rng.randrange(1,8)
    U=[[rng.randrange(-5,6) for i in range(n)] for j in range(3)]
    A=Matrix([row+[-v for v in row] for row in U])
    z0=[rng.randrange(-5,6) for i in range(n)]
    z=Matrix(z0+[0]*n);bb=A*z
    c=[rng.randrange(1,7) for i in range(n)]
    w=Matrix([Q*max(z0[i],0)+c[i] for i in range(n)]+[Q*max(-z0[i],0)+c[i] for i in range(n)])
    assert min(w)>0 and A*w==Q*bb
    Z=max(0,-min(z));W=min(w)
    K=(int((Q-1)*Z)+int(W)-1)//int(W)
    for k in range(K,K+4):
        for r in range(Q):
            x=k*w+r*z
            assert min(x)>=0 and A*x==(k*Q+r)*bb
            if k>K:assert min(x)>0
            threshold+=1
print("PASS",dict(smith_groups=groups,residue_classes=classes,scale_checks=scales,
                  positive_auxiliary=positive,transient_checks=transient,
                  odd_conductors=odd,explicit_threshold=threshold))
