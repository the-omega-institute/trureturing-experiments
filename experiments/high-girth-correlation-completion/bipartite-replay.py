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

rng=random.Random(10231)
graphs=nodes=edges=rpairs=0; maxgirth=0
for n in range(1,6):
    # Exact rational unit directions; first and second antipodal, third duplicate.
    ts=[F(0),F(0),F(1,3),F(2,5),F(4,7)]
    vec=[(c(ts[i])*(-1 if i==1 else 1),s(ts[i])*(-1 if i==1 else 1)) for i in range(n)]
    X=[[sum(a*b for a,b in zip(u,v)) for v in vec] for u in vec]
    for g in (4,7,11):
        for full in (False,True):
            obs={(i+1,j+1):X[i][j] for i,j in combinations(range(n),2) if full or rng.randrange(2)}
            coeff,E,inner,inverse,girth=construct(n,obs,g,F(1,1000))
            for e,r in E.items():
                u,v=e
                assert inner(u,v,X)==r
            for i in range(1,n+1):
                for j in range(1,n+1):
                    assert inverse(i,j,X)==X[i-1][j-1]
            # Recover rank via full coordinate span of t,s0,all ordinary endpoints.
            # Independently calculate rank of actual Gram on this minimal spanning set.
            end=[]
            for i in range(n+1):
                end.append(max((k for k in coeff if k[0]=='P' and k[1]==i),key=lambda k:k[2]))
            V=[('P',0,0)]+end
            H=[[inner(v,w,X) for w in V] for v in V]
            assert rank(H)==rank(X)+2
            # Arbitrary PSD matrices in same mask need not keep rows distinct.
            # Check pairwise reconstructed Gram entries against explicit vector realization.
            emb={v:(a,b*int(i==0),b*vec[i-1][0] if i else 0,b*vec[i-1][1] if i else 0) for v,(i,a,b) in coeff.items()}
            vs=list(coeff)
            for _ in range(150):
                u=rng.choice(vs);v=rng.choice(vs)
                assert inner(u,v,X)==sum(a*b for a,b in zip(emb[u],emb[v]))
                rpairs+=1
            graphs+=1;nodes+=len(coeff);edges+=len(E);maxgirth=max(maxgirth,girth)
# Irrational completion but rational observed mask.  Exact Q(sqrt2) via SymPy:
# no input edge observed; all output observations rational regardless of X.
import sympy as sp
rho=sp.sqrt(2)/2
X=[[sp.Integer(1),rho],[rho,sp.Integer(1)]]
coeff,E,inner,inverse,girth=construct(2,{},9,F(1,100))
for e,r in E.items():
    u,v=e
    assert sp.simplify(inner(u,v,X)-r)==0
assert sp.simplify(inverse(1,2,X)-rho)==0
print("PASS graphs",graphs,"vertices",nodes,"edges",edges,"exact Gram pair controls",rpairs,"max verified girth",maxgirth)
print("Irrational Q(sqrt2) exact inverse; all observed rational; rank shifts and local strictness PASS")

# Bipartite strengthened version with odd paths and prescribed attachment parity.
bcounts=[0,0,0]
for n in range(1,5):
    X=[[1 if i==j else -1 if (i+j)%2 else 1 for j in range(n)] for i in range(n)]
    obs={(i+1,j+1):X[i][j] for i,j in combinations(range(n),2)}
    for g in (4,8,12):
        for om in (obs,{}):
            coeff,E,inner,inverse,girth=construct(n,om,g,F(1,1000),True)
            for e,r in E.items():
                u,v=e
                assert inner(u,v,X)==r
            assert all(inverse(i+1,j+1,X)==X[i][j] for i in range(n) for j in range(n))
            bcounts[0]+=1;bcounts[1]+=len(coeff);bcounts[2]+=len(E)
print("PASS bipartite strengthened",bcounts,"all actual edge parities, BFS girth through12, ±1 observations")
