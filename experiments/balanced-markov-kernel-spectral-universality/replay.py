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


# New exact balanced spectral Markov lift, with old protected constructor above.
from itertools import product

def lift(n, obs):
    # Every vertex has 9n states: three path copies, one negative leaf,
    # then the same balancing positive tail on every vertex.
    k=9*n; D=n*k; m=3*n
    c=[1,2,3,0]+[1+(j%2) for j in range(k-4)]
    c[3]=-sum(c)
    assert len(c)==k and sum(c)==0 and D==m*m and D>=4*n+1
    q=sum(x*x for x in c); W=max(map(abs,c))
    lam=F(1,10*D*W)
    rows=list(product(range(n),range(k)))
    baseadj=[[] for _ in range(n)]
    for i,j in obs:
        assert i<j and -1<obs[i,j]<1
        baseadj[i].append(j);baseadj[j].append(i)
    assert max(map(len,baseadj),default=0)<=3
    obs2={}
    def add(v,w,r):
        e=frozenset((v,w));assert len(e)==2 and e not in obs2
        a,b=c[v[1]],c[w[1]]
        val=F(1,D)+lam*lam*a*b*r
        dv=F(1,D)+lam*lam*a*a;dw=F(1,D)+lam*lam*b*b
        assert val>0 and dv*dw-val*val>0
        obs2[e]=val
    for i in range(n):
        for a,b in [(0,1),(1,2),(1,3)]+[(j,j+1) for j in range(3,k-1)]:
            assert c[a]!=c[b]
            add((i,a),(i,b),F(1))
    for (i,j),r in obs.items():
        a=0 if sorted(baseadj[i]).index(j)<2 else 2
        b=0 if sorted(baseadj[j]).index(i)<2 else 2
        add((i,a),(j,b),r)
    adj={v:set() for v in rows}
    for e in obs2:
        a,b=e;adj[a].add(b);adj[b].add(a)
    assert max(map(len,adj.values()))<=3
    colors={};components=0
    for a in rows:
        if a in colors:continue
        components+=1; colors[a]=0; q0=deque([a])
        while q0:
            v=q0.popleft()
            for w in adj[v]:
                if w in colors:assert colors[w]!=colors[v]
                else:colors[w]=1-colors[v];q0.append(w)
    # Independent BFS girth on 2-core (pendant tails cannot lie on cycles).
    core={v:set(ne) for v,ne in adj.items()}
    leaves=deque(v for v in core if len(core[v])<=1)
    while leaves:
        v=leaves.popleft()
        if v not in core: continue
        for w in core[v]:
            core[w].remove(v)
            if len(core[w])<=1:leaves.append(w)
        del core[v]
    girth=10**9
    for v in core:
        dist={v:0};par={v:None};que=deque([v])
        while que:
            u=que.popleft()
            for w in core[u]:
                if w not in dist:dist[w]=dist[u]+1;par[w]=u;que.append(w)
                elif par[u]!=w and par[w]!=u:girth=min(girth,dist[u]+dist[w]+1)
    def K(v,w,X):
        return F(1,D)+lam*lam*c[v[1]]*c[w[1]]*X[v[0]][w[0]]
    def rec(i,j,X):return (K((i,0),(j,0),X)-F(1,D))/(lam*lam)
    return D,m,k,c,q,W,lam,rows,obs2,K,rec,girth,components

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def hh(x,z):
    v=(F(1)-z[0],)+tuple(-a for a in z[1:])
    vv=dot(v,v)
    if not vv:return x
    a=2*dot(v,x)/vv
    return tuple(t-a*w for t,w in zip(x,v))
def rank(A):
    a=[list(map(F,v)) for v in A];r=0
    for j in range(len(a[0])):
        p=next((i for i in range(r,len(a)) if a[i][j]),None)
        if p is None:continue
        a[r],a[p]=a[p],a[r];t=a[r][j];a[r]=[v/t for v in a[r]]
        for i in range(r+1,len(a)):
            if a[i][j]:
                t=a[i][j];a[i]=[u-t*v for u,v in zip(a[i],a[r])]
        r+=1
        if r==len(a):break
    return r
cases=[([(F(1),)],{}),
       ([(F(1),0,0,0,0),(F(1,4),F(3,4),F(1,2),F(1,4),F(1,4))],{(0,1):F(1,4)})]
# Four-cycle and degree-three bipartite K2,3; duplicate or antipodal hidden directions
for n,ed in [(4,[(0,1),(1,2),(2,3),(0,3)]),(5,[(i,j) for i in range(2) for j in range(2,5)])]:
    U=[(c(F(i,10)),s(F(i,10))) for i in range(n)]
    # base constructor above defines c,s as rational half-angle functions.
    X=[[dot(u,v) for v in U] for u in U]
    cases.append((U,{tuple(sorted(e)):X[e[0]][e[1]] for e in ed}))
counts=[0,0,0,0,0]
for U,obs in cases:
    n=len(U);X=[[dot(u,v) for v in U] for u in U]
    D,m,k,cs,q,W,lam,rows,obs2,K,rec,girth,comp=lift(n,obs)
    assert all(rec(i,j,X)==X[i][j] for i in range(n) for j in range(n))
    u0=(F(1,m),)*D
    Z=[hh((F(0),)+tuple(u)+(F(0),)*(D-1-len(u)),u0) for u in U]
    assert all(sum(z)==0 for z in Z)
    assert all(dot(Z[i],Z[j])==X[i][j] for i in range(n) for j in range(n))
    P={v:tuple(F(1,D)+lam*cs[v[1]]*z for z in Z[v[0]]) for v in rows}
    assert all(sum(row)==1 and all(F(9,10*D)<x<F(11,10*D) for x in row) for row in P.values())
    assert all(sum(P[v][j] for v in rows)==1 for j in range(D))
    for e,val in obs2.items():
        v,w=e;assert dot(P[v],P[w])==K(v,w,X)==val
    assert all(dot(P[v],P[v])==F(1,D)+lam*lam*cs[v[1]]**2 for v in rows)
    # Exact spectrum compression KT = λ²q TX and K1=1 via direct entry sums.
    for v in rows:
        assert sum(K(v,w,X) for w in rows)==1
        for j in range(n):
            assert sum(K(v,(j,r),X)*cs[r] for r in range(k))==lam*lam*q*cs[v[1]]*X[v[0]][j]
            counts[3]+=1
    # Every complete Gram entry for n≤2, actual matrix rank for n=1.
    if n<=2:
        for v in rows:
            for w in rows:
                assert dot(P[v],P[w])==K(v,w,X)
                counts[4]+=1
    if n==1:
        assert rank([[K(v,w,X) for w in rows] for v in rows])==rank(X)+1
        # Exact PSD symmetric root with rank-one transient: λ ccᵀ / sqrt(q).
        # q> max coefficient² ensures |λ c_i c_j / sqrt(q)|≤λW<1/D.
        import sympy as sp
        Q=sp.sqrt(q)
        R=sp.Matrix([[sp.Rational(1,D)+sp.Rational(lam.numerator,lam.denominator)*a*b/Q
                      for b in cs] for a in cs])
        RR=R*R
        assert all(sp.simplify(RR[i,j]-K((0,i),(0,j),X))==0 for i in range(D) for j in range(D))
        assert all(sp.simplify(sum(R[i,:])-1)==0 for i in range(D))
        assert all(x.is_positive for x in R)
    counts[0]+=1;counts[1]+=D;counts[2]+=len(obs2)
# Actual protected high-girth parent graph constructor, n0=1. The parent itself
# is connected, bipartite, subcubic, girth>=8; carry every actual observed edge.
coeff,E,inner,inverse,parentg=construct(1,{},8,F(1,1000),True)
vs=list(coeff); ix={v:i for i,v in enumerate(vs)}
obs={(min(ix[v],ix[w]),max(ix[v],ix[w])):r for e,r in E.items() for v,w in [tuple(e)]}
D,m,k,cs,q,W,lam,rows,obs2,K,rec,girth,comp=lift(len(vs),obs)
assert comp==1 and girth>=parentg>=8
# Verify exact all complete local PD and bipartition by lift() above; no dense
# giant matrix or approximate eigensolver is needed for this graph control.
print("PASS rational DS / spectral compression",counts)
print("PASS actual high-girth composition",len(vs),"input vertices",D,"output states",len(obs2),"observations",girth,"girth")
