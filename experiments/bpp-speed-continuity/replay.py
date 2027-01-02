"""Exact finite checks supplementing BPP speed continuity proof.
Actual Lorentz midpoint gauges and visual contraction, cosine identity,
finite graph geodesic products and stationary two-sided distance defects.
The infinite PPP, weak convergence and uniform visibility proof is prose.
"""
from fractions import Fraction as Q
from random import Random
from itertools import combinations, product
from collections import deque
rng=Random(171014094312)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def scale(c,a):return tuple(c*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def L(a,b):return dot(a[:-1],b[:-1])-a[-1]*b[-1]
def hdisk(p):
    pp=dot(p,p)
    assert pp<1
    return tuple(2*x/(1-pp) for x in p)+((1+pp)/(1-pp),)
def g(v,w):
    o=(Q(0),)*(len(v)-1)+(Q(1),);s=add(o,v)
    return add(neg(w),scale(2*L(w,s)/L(s,s),s))
def unit(t):return ((1-t*t)/(1+t*t),2*t/(1+t*t))
dirs=[unit(Q(i,4)) for i in range(-7,8)]
o=(Q(0),Q(0),Q(1))
G=0; V=0; C=0
for u in dirs:
    for a in [Q(1,3),Q(2,3),Q(5,6),Q(15,16)]:
        p=hdisk(scale(a,u));assert L(p,p)==-1
        assert g(p,o)==p and g(p,p)==o
        for z in dirs:
            for b in [Q(1,4),Q(3,8),Q(7,8)]:
                w=hdisk(scale(b,z));w1=g(p,w)
                assert g(p,w1)==w
                assert L(g(p,o),w1)==L(o,w) and L(w1,w1)==-1
                G+=1
                # cosh L(p,w)-cosh(R-S)=sinhR*sinhS*(1-cos theta)
                Rp=2*a/(1-a*a);Rw=2*b/(1-b*b)
                assert -L(p,w)-(p[-1]*w[-1]-Rp*Rw)==Rp*Rw*(1-dot(u,z));C+=1
    for z in dirs:
        if z==u:continue
        null=z+(Q(1),);assert L(null,null)==0
        errs=[]
        for N in [4,8,16,32,64,128,256]:
            r=1-Q(1,N);p=hdisk(scale(r,u))
            zz=g(p,null);assert zz[-1]>0 and L(zz,zz)==0
            vis=tuple(x/zz[-1] for x in zz[:-1]);assert dot(vis,vis)==1
            err=1-dot(vis,u)
            c=dot(u,z)
            assert err==(1-r)**2*(1+c)/(1+r*r-2*r*c)
            assert err>=0
            errs.append(err);V+=1
        assert all(b<=a for a,b in zip(errs,errs[1:]))
# Finite random connected unit edge graphs, actual graph geodesic and
# Gromov product bound for every vertex of a geodesic.
B=0
for n in range(4,13):
    for trial in range(5):
        adj=[set() for _ in range(n)]
        for i in range(n-1):adj[i].add(i+1);adj[i+1].add(i)
        for i,j in combinations(range(n),2):
            if rng.randrange(4)==0:adj[i].add(j);adj[j].add(i)
        D=[]
        for a in range(n):
            dd=[None]*n;dd[a]=0;q=deque([a])
            while q:
                i=q.popleft()
                for j in adj[i]:
                    if dd[j] is None:dd[j]=dd[i]+1;q.append(j)
            D.append(dd)
        for x,y in product(range(n),repeat=2):
            gp=Q(D[0][x]+D[0][y]-D[x][y],2)
            assert 0<=gp<=min(D[0][x],D[0][y])
            for v in range(n):
                if D[x][v]+D[v][y]==D[x][y]:
                    assert gp<=D[0][v];B+=1
# Exact stationary defect identity: independent past/future from root on
# finite reversible chains, conditional endpoint distributions.
S=0
for n in range(3,9):
    # path and extra reversible weighted chords, all weights integers
    Cmat=[[Q(0) for _ in range(n)] for _ in range(n)]
    for i in range(n-1):Cmat[i][i+1]=Cmat[i+1][i]=Q(rng.randint(1,5))
    for i in range(n-2):
        if rng.randrange(2):Cmat[i][i+2]=Cmat[i+2][i]=Q(rng.randint(1,5))
    d=[sum(r) for r in Cmat];pi=[v/sum(d) for v in d]
    P=[[v/d[i] for v in row] for i,row in enumerate(Cmat)]
    D=[]
    for a in range(n):
        ds=[None]*n;ds[a]=0;q=deque([a])
        while q:
            i=q.popleft()
            for j in range(n):
                if Cmat[i][j] and ds[j] is None:ds[j]=ds[i]+1;q.append(j)
        D.append(ds)
    def mul(A,B):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
    powers=[[[Q(i==j) for j in range(n)] for i in range(n)]]
    for k in range(1,11):powers.append(mul(powers[-1],P))
    A=[sum(pi[i]*M[i][j]*D[i][j] for i,j in product(range(n),repeat=2)) for M in powers]
    for m,t in product(range(1,6),repeat=2):
        gprod=sum(pi[o]*powers[m][o][x]*powers[t][o][y]*Q(D[o][x]+D[o][y]-D[x][y],2) for o,x,y in product(range(n),repeat=3))
        assert A[m+t]-A[m]==A[t]-2*gprod;S+=1
print(f"PASS {G} exact midpoint Lorentz gauge/involution panels; {V} visual-contraction controls; {C} hyperbolic cosine identities; {B} actual graph geodesic Gromov-product bounds; {S} stationary two-sided distance-defect identities")
