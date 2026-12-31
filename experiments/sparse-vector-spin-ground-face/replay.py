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




# New exact weighted classical vector-spin exposed-face reduction.
# Prior constructor above is from actual protected #2020; no floating point.
def zeros(n):return [[F(0) for _ in range(n)] for _ in range(n)]

def path_rows(t,m,sign):
    d=1-t*t; qend=1/(1+sign*t)
    cs=[((1-d*q*q)/(1+d*q*q),2*q/(1+d*q*q))
        for j in range(m+1) for q in [F(j,m)*qend]]
    assert cs[0]==(1,0) and cs[-1]==(sign*t,1)
    coeff=[(c-sign*t*k,sign*k) for c,k in cs]
    coeff[-1]=(F(0),F(1))
    weights=[]; cosines=[]
    for (c,k),(e,l) in zip(cs,cs[1:]):
        u=c*e+d*k*l; v=c*l-k*e
        assert v>0 and u*u+d*v*v==1
        weights.append(1/v); cosines.append(u)
    return coeff,weights,cosines

def cycle_certificate(t,m):
    assert -1<t<1 and m>=2
    N=2*m; A=zeros(N)
    rows=[None]*N; rows[0]=(F(1),F(0));rows[1]=(F(0),F(1))
    edges=[]
    for sign,st in [(1,2),(-1,m+1)]:
        path=[0]+list(range(st,st+m-1))+[1]
        C,W,U=path_rows(t,m,sign)
        for v,c in zip(path,C):
            if rows[v] is not None: assert rows[v]==c
            rows[v]=c
        for j,(a,b) in enumerate(zip(path,path[1:])):
            w=W[j];sgn=sign if j==m-1 else 1
            A[a][a]+=w*U[j];A[b][b]+=w*U[j]
            A[a][b]-=sgn*w;A[b][a]-=sgn*w
            e=(a,b,sgn*w);edges.append(e)
    # Exact stress annihilation; all unit norms impose original overlap t
    for i in range(N):
        assert all(sum(A[i][j]*rows[j][k] for j in range(N))==0 for k in range(2))
        a,b=rows[i]
        assert a*a+b*b+2*a*b*t==1
    assert any(a*b!=0 for a,b in rows[2:])
    # Exact LDL elimination of internal vertices, both terminal Schur residuals zero.
    A1=[r[:] for r in A]
    piv=[]
    for i in range(2,N):
        p=A1[i][i];assert p>0;piv.append(p)
        remaining=[0,1]+list(range(i+1,N))
        for j in remaining:
            for k in remaining:
                A1[j][k]-=A1[j][i]*A1[i][k]/p
    assert all(A1[i][j]==0 for i in [0,1] for j in [0,1])
    E=sum(A[i][i] for i in range(N))/2
    assert sum(w*(rows[i][0]*rows[j][0]+rows[i][1]*rows[j][1] +
            t*(rows[i][0]*rows[j][1]+rows[i][1]*rows[j][0])) for i,j,w in edges)==E
    return rows,edges,E,piv

def lift(V,E,g):
    V=list(V); assert all(len(e)==2 for e in E)
    vi={v:i for i,v in enumerate(V)};n=len(V)
    adj0={v:[] for v in V}
    for e in E:
        a,b=sorted(e,key=vi.get);adj0[a].append(b);adj0[b].append(a)
    m=max(2,g+(g%2)); rows=[];edges=[];ports={};roots=[];colors=[]
    def node(row,col=0):
        i=len(rows);rows.append(row);colors.append(col);return i
    def edge(a,b,w):
        assert a!=b and w!=0
        edges.append((a,b,w))
    def clone(a,b,r,sign=1):
        # Two-edge signed copy, all terminals same color.
        q=node(r,1);edge(a,q,F(1));edge(q,b,F(sign))
    for v in V:
        i=vi[v];r={i:F(1)}
        backbone=[node(r) for _ in range(max(1,len(adj0[v])))]
        roots.append(backbone[0])
        for l,x in enumerate(backbone[1:],1):clone(backbone[l-1],x,r)
        for b,x in zip(adj0[v],backbone):
            p=node(r);ports[(v,b)]=p;clone(x,p,r)
    energy=F(len(edges));pivots=0
    for e,t in E.items():
        a,b=sorted(e,key=vi.get); i,j=vi[a],vi[b]
        p,q=ports[a,b],ports[b,a]
        if abs(t)==1:
            prev=p
            for l in range(1,m):
                x=node({i:F(1)},l%2);edge(prev,x,F(1));prev=x
            edge(prev,q,t);energy+=m;continue
        C,W,H,piv=cycle_certificate(t,m);pivots+=len(piv);energy+=H
        ids=[p,q]+[node({k:x for k,x in [(i,c),(j,d)] if x},
            ((l-2)%(m-1)+1)%2) for l,(c,d) in enumerate(C[2:],2)]
        for x,y,w in W:edge(ids[x],ids[y],w)
    # Exact simple graph, degree and bipartition, all cycles include a full new path.
    adj={i:set() for i in range(len(rows))}
    for a,b,w in edges:
        assert b not in adj[a] and colors[a]!=colors[b]
        adj[a].add(b);adj[b].add(a)
    assert max(map(len,adj.values()))<=3
    assert all(rows[roots[i]]=={i:F(1)} for i in range(n))
    return rows,edges,energy,pivots,adj,roots

def check(V,E,get,g,bfs=True):
    V=list(V); R,W,H,piv,A,roots=lift(V,E,g)
    def z(a,b):return get(V[a],V[b])
    def gr(a,b):
        return sum(u*v*z(i,j) for i,u in R[a].items() for j,v in R[b].items())
    assert all(gr(i,i)==1 for i in A)
    assert sum(w*gr(i,j) for i,j,w in W)==H
    for e,t in E.items():
        a,b=e
        assert gr(roots[V.index(a)],roots[V.index(b)])==t
    if bfs:
        girth=10**9
        for v in A:
            ds={v:0};pa={v:None};Q=deque([v])
            while Q:
                u=Q.popleft()
                for w in A[u]:
                    if w not in ds:ds[w]=ds[u]+1;pa[w]=u;Q.append(w)
                    elif pa[u]!=w and pa[w]!=u:girth=min(girth,ds[u]+ds[w]+1)
        assert girth>=g
    # Exact connectivity for connected input.
    seen={0};Q=deque([0])
    while Q:
        for u in A[Q.popleft()]:
            if u not in seen:seen.add(u);Q.append(u)
    assert len(seen)==len(A)
    return len(R),len(W),piv

cases=0;nr=ne=np=0
for den in range(2,8):
    for a in range(-den+1,den):
        t=F(a,den)
        for m in (2,4,8):
            _,_,_,piv=cycle_certificate(t,m);cases+=1;np+=len(piv)
for g in (4,8,12):
    X=[[F(1),F(0),F(3,5)],[F(0),F(1),F(4,5)],[F(3,5),F(4,5),F(1)]]
    V=list(range(3));E={frozenset((0,1)):F(0),frozenset((1,2)):F(4,5)}
    aa,bb,cc=check(V,E,lambda i,j:X[i][j],g);nr+=aa;ne+=bb;np+=cc
    X2=[[F(1),F(-1),F(1)],[F(-1),F(1),F(-1)],[F(1),F(-1),F(1)]]
    E2={frozenset((0,1)):F(-1),frozenset((1,2)):F(-1),frozenset((0,2)):F(1)}
    aa,bb,cc=check(V,E2,lambda i,j:X2[i][j],g);nr+=aa;ne+=bb;np+=cc
# Use exact actual protected #2020 connected near-one bipartite graph constructor.
# Further lift both ±1 inputs and an unconstrained original disconnected source.
for obs,X in [({(1,2):F(-1)},[[F(1),F(-1)],[F(-1),F(1)]]),
              ({},[[F(1),F(1,3)],[F(1,3),F(1)]])]:
    C,E,inner,inverse,girth=construct(2,obs,4,F(1,100),True)
    a,b,k=check(C,E,lambda v,w:inner(v,w,X),6,bfs=False);nr+=a;ne+=b;np+=k
print('PASS exact rational cycle certificates',cases,'global graph vertices',nr,'edges',ne,'positive exact LDL pivots',np)
