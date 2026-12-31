#!/usr/bin/env python3
"""Exact graph/angle replay for high-girth subcubic full completion equivalence."""
from fractions import Fraction as F
from collections import deque
from itertools import combinations
import random

def c(h): return (1-h*h)/(1+h*h)
def s(h): return 2*h/(1+h*h)
def cosdiff(h,k): return c(h)*c(k)+s(h)*s(k)

def construct(n, obs, g, eps, bipartite=False):
    G=max(g,4)
    M=4
    while F(8,M*M)>=eps: M+=1
    h=F(1,M); a,b=h/5,2*h/5
    # roles: leaf parameters per plane; t copies are master leaves.
    leaves=[[] for _ in range(n+1)]
    for i in range(1,n+1):
        leaves[0].extend([(('T-',i),F(0)),(('T+',i),F(0)),(('B0',i),a)])
        leaves[i].append((('B',i),b))
    for i,j in sorted(obs):
        assert 1<=i<j<=n and -1<=obs[i,j]<=1
        leaves[i].append((('E',i,j,i),a))
        leaves[j].append((('E',i,j,j),b))
    def leafcolor(v):
        if v[0] in ('T-','T+','B0'): return 0
        if v[0]=='B': return 1
        assert v[0]=='E'
        return int(v[3]==v[2])
    slots=[];L=[]
    for ls in leaves:
        if bipartite:
            p=0; pairs=[]
            for v,t in ls:
                pair=[]
                for _ in range(2):
                    p+=G
                    p+=int(p%2!=1-leafcolor(v))
                    pair.append(p)
                pairs.append(tuple(pair))
            d=p+G
            while d%2!=1 or d%5==0:d+=1
            assert d<= (2*len(ls)+1)*(G+1)+2
        else:
            pairs=[(G*(2*l-1),G*(2*l)) for l in range(1,len(ls)+1)]
            d=G*(2*len(ls)+1)
            d+=int(d%5==0)
        slots.append(pairs);L.append(d)
    path=lambda i,j: ('T-',i) if i>0 and j==0 else ('P',i,j)
    coeff={}
    E={}
    path_edges=set()
    def node(v,i,t):
        val=(i,c(t),s(t))
        # master T- used as ordinary path start; both spellings have S=0.
        if v in coeff:
            assert coeff[v][1:]==val[1:]==(1,0)
        else:
            coeff[v]=val
    def edge(v,w,val,is_path=False):
        assert v!=w
        e=frozenset((v,w))
        assert e not in E
        E[e]=val
        if is_path: path_edges.add(e)
    # Literal vertex labeling, coefficients, and path observations.
    for i in range(n+1):
        for j in range(L[i]+1):
            t=h*j/L[i]
            node(path(i,j),i,t)
            if j>0:
                edge(path(i,j-1),path(i,j),cosdiff(h*(j-1)/L[i],t),True)
        tip=path(i,L[i])
        edge(path(0,0) if i==0 else ('T+',i),tip,c(h))
    for i in range(n+1):
        for l,(v,t) in enumerate(leaves[i],1):
            node(v,i,t)
            p1,p2=slots[i][l-1]
            a1=h*p1/L[i]
            a2=h*p2/L[i]
            assert 0<a1<a2<h and t!=a1 and t!=a2
            # Exact unique plane projection from 2x2 determinant, independently invert.
            det=c(a1)*s(a2)-s(a1)*c(a2)
            assert det>0
            d1,d2=cosdiff(t,a1),cosdiff(t,a2)
            xv=(d1*s(a2)-d2*s(a1))/det
            yv=(c(a1)*d2-c(a2)*d1)/det
            assert (xv,yv)==(c(t),s(t)) and xv*xv+yv*yv==1
            edge(v,path(i,p1),d1)
            edge(v,path(i,p2),d2)
    for i in range(1,n+1):
        edge(('B0',i),('B',i),c(a)*c(b))
    for (i,j),r in obs.items():
        edge(('E',i,j,i),('E',i,j,j),c(a)*c(b)+s(a)*s(b)*r)
    assert all(c1*c1+s1*s1==1 for _,c1,s1 in coeff.values())
    # Exact saturated-path angle-sum proxy: complex rational product of increments.
    for i in range(n+1):
        re,im=F(1),F(0)
        for j in range(1,L[i]+1):
            t1,t2=h*(j-1)/L[i],h*j/L[i]
            co=cosdiff(t1,t2)
            si=c(t1)*s(t2)-s(t1)*c(t2)
            assert si>0 and co>0 and co*co+si*si==1
            re,im=re*co-im*si,re*si+im*co
            assert (re,im)==(c(t2),s(t2))
        assert (re,im)==(c(h),s(h))
    # Degree + no external short cycles + gaps. Also independent exact BFS girth.
    adj={v:set() for v in coeff}
    forest={v:set() for v in coeff}
    for e,r in E.items():
        assert 1-eps<r<1
        v,w=e
        adj[v].add(w); adj[w].add(v)
        if e not in path_edges:
            forest[v].add(w); forest[w].add(v)
    assert max(map(len,adj.values()))<=3
    seen=set()
    for v in forest:
        if v in seen: continue
        st=[(v,None)]; seen.add(v)
        while st:
            u,p=st.pop()
            for w in forest[u]:
                if w==p: continue
                assert w not in seen
                seen.add(w);st.append((w,u))
    for i in range(n+1):
        marks=[0]+[p for pair in slots[i] for p in pair]+[L[i]]
        assert min(q-p for p,q in zip(marks,marks[1:]))>=G
        for j in range(1,L[i]):
            if j not in marks: assert len(adj[path(i,j)])==2
    girth=10**9
    for v in adj:
        dist={v:0}; par={v:None}; q=deque([v])
        while q:
            u=q.popleft()
            for w in adj[u]:
                if w not in dist:
                    dist[w]=dist[u]+1; par[w]=u; q.append(w)
                elif par[u]!=w and par[w]!=u:
                    girth=min(girth,dist[u]+dist[w]+1)
    assert girth>=G
    if bipartite:
        colors={}
        for i in range(n+1):
            for j in range(L[i]+1): colors[path(i,j)]=j%2
        for ls in leaves:
            for v,t in ls:
                col=leafcolor(v)
                if v in colors: assert colors[v]==col
                colors[v]=col
        assert len(colors)==len(adj)
        assert all(colors[u]!=colors[v] for u in adj for v in adj[u])
        assert len(adj)<=(G+1)*(9*n+4*len(obs)+1)+6*n+2*len(obs)+3
    else: assert len(adj)<=G*(9*n+4*len(obs)+1)+5*n+2*len(obs)+2
    # Exact inverse/forward Gram coordinate maps for all entries read by caller.
    def inner(v,w,X):
        i,cv,sv=coeff[v]
        j,cw,sw=coeff[w]
        K=1 if i==j==0 else 0 if i==0 or j==0 else X[i-1][j-1]
        return cv*cw+sv*sw*K
    def inverse(i,j,X):
        return (inner(path(i,L[i]),path(j,L[j]),X)-c(h)**2)/s(h)**2
    return coeff,E,inner,inverse,girth

def rank(A):
    a=[list(map(F,v)) for v in A]; r=0
    for j in range(len(a[0])):
        p=next((i for i in range(r,len(a)) if a[i][j]),None)
        if p is None: continue
        a[r],a[p]=a[p],a[r]
        t=a[r][j]
        a[r]=[v/t for v in a[r]]
        for i in range(r+1,len(a)):
            if a[i][j]:
                t=a[i][j]
                a[i]=[u-t*v for u,v in zip(a[i],a[r])]
        r+=1
        if r==len(a):break
    return r


# The preceding exact literal graph generator is retained unchanged from
# protected high-girth replay; the following are new CP/probability controls.
from math import isqrt
def cm(n):return isqrt(n-1)+1
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def unit(j,d):return tuple(F(int(j==k)) for k in range(d))
def hh(x,z):
    e=unit(0,len(x)); v=tuple(a-b for a,b in zip(e,z))
    if not dot(v,v):return x
    return tuple(a-2*dot(v,x)*b/dot(v,v) for a,b in zip(x,v))
def pos_axis(d):
    L=cm(d)+1; den=L*L+d-1
    z=(F(L*L-d+1,den),)+(F(2*L,den),)*(d-1)
    assert dot(z,z)==1 and all(a>F(1,L) for a in z)
    return z

# includes antipodes, duplicates, and rational Gram with non-square determinant.
cases=[[(F(1),)],[(F(1),),(-F(1),)],[(F(1),F(0)),(F(3,5),F(4,5)),(-F(1),F(0))],
       [(F(1),F(0),F(0),F(0)),(F(1,2),)*4],
       [(F(1),F(0),F(0)),(F(0),F(1),F(0)),(F(0),F(0),F(1)),(F(1),F(0),F(0))],
       [(F(1),F(0),F(0),F(0),F(0)),(F(1,4),F(3,4),F(1,2),F(1,4),F(1,4))]]
controls=[0,0,0,0]
for U in cases:
    n=len(U); X=[[dot(x,y) for y in U] for x in U]
    d=len(U[0])+2; m=cm(4*n+2); D=m*m
    for full in (False,True):
        obs={(i+1,j+1):X[i][j] for i,j in combinations(range(n),2) if full}
        coeff,E,inner,inverse,girth=construct(n,obs,7,F(1,8*(m+1)**2),True)
        Z=pos_axis(d); W=(F(1,m),)*D
        def original(v,d):
            i,a,b=coeff[v]; q=(F(1),)+(F(0),)*(d-1)
            u=unit(1,d) if i==0 else (F(0),F(0))+U[i-1]+(F(0),)*(d-2-len(U[0]))
            return tuple(a*x+b*y for x,y in zip(q,u))
        CP={v:hh(original(v,d),Z) for v in coeff}
        ST={v:tuple(x/(m*coeff[v][1]) for x in hh(original(v,D),W)) for v in coeff}
        assert all(all(x>0 for x in row) for row in CP.values())
        assert all(all(x>0 for x in row) and sum(row)==1 for row in ST.values())
        assert ST['P',0,0]==(F(1,D),)*D
        assert all(rank([list(x) for x in vals.values()])==rank(X)+2 for vals in (CP,ST))
        for e,r in E.items():
            u,v=e; assert dot(CP[u],CP[v])==r
            assert dot(ST[u],ST[v])==r/(D*coeff[u][1]*coeff[v][1])
            controls[2]+=1
        for v in coeff:
            assert dot(CP[v],CP[v])==1
            assert dot(ST[v],ST[v])==F(1,D*coeff[v][1]**2)
        terms=[max((v for v in coeff if v[0]=='P' and v[1]==i),key=lambda v:v[2]) for i in range(1,n+1)]
        for i in range(n):
            for j in range(n):
                a,b=terms[i],terms[j]
                ca,sa=coeff[a][1:];cb,sb=coeff[b][1:]
                assert (dot(CP[a],CP[b])-ca*cb)/(sa*sb)==X[i][j]
                assert (D*ca*cb*dot(ST[a],ST[b])-ca*cb)/(sa*sb)==X[i][j]
                controls[3]+=1
        controls[0]+=1; controls[1]+=len(coeff)

# Rational Gram gap: X=[1,1/2;1/2,1] cannot embed in dimension 3,
# because after rational orthogonal projection the two remaining coords
# have square sum 3/4. Clearing denominators yields x²+y²=3 z²,
# impossible by mod3 descent; check initial residue step, no search used.
assert all((x*x+y*y)%3 != 0 or x==y==0 for x in range(3) for y in range(3))
assert dot(cases[3][1],cases[3][1])==1 and dot(*cases[3])==F(1,2)
print("PASS positive CP and stochastic rational replay",controls)
print("Exact rational Gram/CP gap: input dimension 4, output 6 versus real rank 4; mod3 descent checked")

# Stronger rank2 input with rational Gram dimension 5: three-square mod8 descent.
from itertools import product
assert all((x*x+y*y+z*z)%8!=7 for x,y,z in product(range(8),repeat=3))
assert all((x*x+y*y+z*z)%4!=0 or x%2==y%2==z%2==0 for x,y,z in product(range(4),repeat=3))
assert dot(*cases[5])==F(1,4) and dot(cases[5][1],cases[5][1])==1
print("Sharp difference3 example: input rational dimension5; output rational cp7, real cp4; mod8/4 descent PASS")
