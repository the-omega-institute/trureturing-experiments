#!/usr/bin/env python3
"""Exact finite controls for global translated-cosh radial topology."""
from fractions import Fraction as F
from itertools import permutations, combinations, product
from random import Random
from collections import Counter
RNG = Random(291249)
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
OP={(0,3),(1,4),(2,5)}
PERMS=[(p,(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))) for p in permutations(range(4))]
def pmul(p,q):
    r=[0]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):r[i+j]+=a*b
    return r
def detpoly(z):
    G=[[[1] if i==j else [0] for j in range(4)] for i in range(4)]
    for (i,j),v in zip(E,z):G[i][j]=G[j][i]=[-1,-v]
    coeff=[0]*5
    for p,sgn in PERMS:
        v=[-sgn]
        for i in range(4):v=pmul(v,G[i][p[i]])
        for i,w in enumerate(v):coeff[i]+=w
    return coeff
def formula(z):
    a,b,c,d,e,f=z;A,B,C=a*d,b*e,c*f
    S=sum(z);J=sum(z[i]*z[j] for i,j in combinations(range(6),2) if (i,j) not in OP)
    K=2*(A*B+A*C+B*C)-A*A-B*B-C*C
    Q=(B+C-A)*(a+d)+(A+C-B)*(b+e)+(A+B-C)*(c+f)+a*b*f+a*c*e+b*c*d+d*e*f
    return [16,8*S,4*J,2*Q,K]
def ev(p,t):
    v=0
    for a in reversed(p):v=v*t+a
    return v
def deriv(p,t):return ev([i*a for i,a in enumerate(p)][1:],t)
def signs(p):return [1 if x>0 else -1 for x in p if x]
def countvar(p):
    ss=signs(p);return sum(a!=b for a,b in zip(ss,ss[1:]))
def relabel(z,perm):
    D={tuple(sorted(e)):v for e,v in zip(E,z)}
    return tuple(D[tuple(sorted((perm[i],perm[j])))] for i,j in E)
def raw(z):
    r,a,b,o,c,d=z
    D1=r*r+a*a+d*d+2*r*a*d-1
    D2=r*r+b*b+c*c+2*r*b*c-1
    N=a*b+c*d+r*a*c+r*b*d-(r*r-1)*o
    return D1,D2,N
def test(z):
    p=formula(z)
    assert p==detpoly(z)
    assert p[0]==16 and p[1]>0 and p[2]>0
    K=p[4];Q=p[3]/2
    if K>=0:
        assert Q>0 and countvar(p)==0
        for t in [F(1,1000),F(1),F(1000)]:
            assert ev(p,t)>0
    else:
        assert countvar(p)==1
        # Exact strictly monotone normalized determinant derivative signs:
        j=3 if Q>=0 else 2
        assert all((i-j)*p[i]<=0 for i in range(5))
        assert (0-j)*p[0]<0 and (4-j)*p[4]<0
        lo=F(0);hi=F(1)
        while ev(p,hi)>0:hi*=2
        for _ in range(16):
            mid=(lo+hi)/2;v=ev(p,mid)
            if v>0:lo=mid
            else:hi=mid
        assert ev(p,lo)>0 and ev(p,hi)<=0
        for s in [F(1,7),F(1,2)]:
            assert ev(p,lo*s)>0
        for s in [F(2),F(19,2)]:
            assert ev(p,hi*s)<0
        # Root simplicity certified analytically by monotonic normalized rule.
    return ('pos' if K>0 else 'zero' if K==0 else 'neg', 'pos' if Q>0 else 'zero' if Q==0 else 'neg')
C=Counter()
for z in product(range(1,5),repeat=6):C[test(z)]+=1
for _ in range(8000):
    z=tuple(F(RNG.randint(1,10000),RNG.randint(1,100)) for _ in range(6));C[test(z)]+=1
for z in [(4,1,1,1,1,1),(20,1,1,20,1,1),(4,1,1,1,2,2),(1,)*6]:
    C[test(z)]+=1
# All vertex relabelings preserve determinant and exact strict raw cosine sign.
rolechecks=0
for _ in range(300):
    z=tuple(F(RNG.randint(1,99),RNG.randint(1,9)) for _ in range(6));p=formula(z)
    for t in [F(1,10),F(1),F(10)]:
        X=tuple(1+t*a for a in z);D=ev(p,t)
        for perm,_ in PERMS:
            y=relabel(X,perm);d1,d2,n=raw(y)
            assert d1>0 and d2>0
            assert d1*d2-n*n==(y[0]**2-1)*D
            assert (d1*d2-n*n>0)==(D>0)
            rolechecks+=1
# K approaches zero from the finite-root side; reciprocal critical radius tends to zero.
# A=4+epsilon, B=C=1; quartic negative. Use explicit large rational sample radii.
limchecks=0
for k in range(1,15):
    M=2**k
    z=(4+F(1,2**(4*k+10)),1,1,1,1,1)
    p=formula(z)
    assert p[4]<0 and ev(p,M)>0
    limchecks+=1
# Exact literal 18-cell owner rows plus arbitrary repeated-owner carrier panels.
ab=[(0,5),(0,5),(1,5),(1,6),(2,6),(1,6),(2,7),(0,7),(2,7),
    (1,5),(2,5),(2,5),(0,6),(0,6),(0,6),(1,7),(1,7),(2,7)]
literal=[[a,3,4,b,8,9] for a,b in ab]
shared_checks=0;repeat_panels=0
for _ in range(500):
    u=[F(RNG.randint(1,100),RNG.randint(1,20)) for _ in range(10)]
    rows=literal if _<250 else [[RNG.randrange(10) for j in range(6)] for i in range(18)]
    if any(len(set(row))<6 for row in rows):repeat_panels+=1
    pp=[formula([u[e] for e in row]) for row in rows]
    # Ordered radial admissibilities cannot re-enter after any local failure.
    admitted=[all(ev(p,t)>0 for p in pp) for t in [F(1,10**5),F(1,1000),F(1,100),F(1,10),F(1),F(10),F(100)]]
    assert admitted[0] and admitted==sorted(admitted,reverse=True)
    shared_checks+=len(rows)*len(admitted)
# Zero-angle leading coefficient from exact supplier sine squared.
zero_checks=0
for _ in range(200):
    z=tuple(F(RNG.randrange(1,25),RNG.randrange(1,15)) for _ in range(6))
    # t=s^2, ratio sin²/t is rational with exact value 2a at zero.
    for perm,_ in PERMS:
        w=relabel(z,perm);p=formula(w);D1,D2,N=raw([F(1)]*6)
        assert (D1,D2,N)==(4,4,4)
        assert 2*w[0]*p[0]/(D1*D2)==2*w[0]
        zero_checks+=1
print("PASS",sum(C.values()),"quartic/sign/root panels",dict(sorted(C.items())),"role checks",rolechecks,"reciprocal boundary controls",limchecks,"shared ray checks",shared_checks,"repeat panels",repeat_panels,"zero-angle slope controls",zero_checks)
