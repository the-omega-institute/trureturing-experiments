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



# Exact prime Fourier derivative right inverse, over Z[omega] with Phi_p.
# G=2i H; entries are p-scaled Fourier coefficients, and G is anti-Hermitian.
from itertools import product
from math import isqrt
def prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
def cyc(p,a):
    assert len(a)==p
    z=a[-1];return tuple(x-z for x in a)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def const(p,a):return (a,)+(0,)*(p-1)
def shift(a,t):
    p=len(a);t%=p
    return cyc(p,tuple(a[(j-t)%p] for j in range(p)))
def conj(a):
    p=len(a);return cyc(p,tuple(a[-j%p] for j in range(p)))
def csumm(p,terms):
    out=const(p,0)
    for a in terms:out=add(out,a)
    return out
def derivative_check(p,Y):
    assert prime(p) and p%2
    assert all(sum(row)==0 for row in Y)
    assert all(sum(Y[j][k] for j in range(p))==0 for k in range(p))
    hats=[[csumm(p,(shift(const(p,Y[j][k]),-d*k) for k in range(p))) for d in range(p)] for j in range(p)]
    Z=const(p,0)
    G=[[Z for _ in range(p)] for _ in range(p)]
    for d in range(1,(p+1)//2):
        assert csumm(p,(hats[j][d] for j in range(p)))==Z
        h=[Z]*p
        for t in range(1,p):
            j=t*d%p
            h[j]=add(h[(j-d)%p],hats[j][d])
        for j in range(p):
            assert sub(h[j],h[(j-d)%p])==hats[j][d]
            G[j][(j+d)%p]=h[j]
            G[(j+d)%p][j]=neg(conj(h[j]))
    for j,d in product(range(p),repeat=2):
        assert G[j][d]==neg(conj(G[d][j]))
        assert sub(G[j][(j+d)%p],G[(j-d)%p][j])==hats[j][d]
    # Independently compute derivative from actual deltaU=G F:
    # p*deltaB_jk = (sum_d G_j,j+d omega^(dk)) + its conjugate.
    for j,k in product(range(p),repeat=2):
        z=csumm(p,(shift(G[j][(j+d)%p],d*k) for d in range(p)))
        assert add(z,conj(z))==const(p,p*Y[j][k])
    return p*p
basis=entries=0
for p in (3,5,7,11,13):
    for a,b in product(range(p-1),repeat=2):
        Y=[[int(i==a and j==b)-int(i==a and j==p-1)-int(i==p-1 and j==b)+int(i==p-1 and j==p-1)
            for j in range(p)] for i in range(p)]
        entries+=derivative_check(p,Y);basis+=1
print("PASS exact prime Fourier derivative:",basis,"basis targets",entries,"direct derivative coordinates")
# Exact contraction constants from C=p³, r=1/(64 C²), delta=r/2.
for p in (3,5,7,11,13,17,19,23,101):
    C=p**3; r=F(1,64*C*C); delta=r/2
    assert 16*C*C*r==F(1,4) and delta+r/4<r
    assert delta<F(1,p*p)

# Prime-size balanced gadget, attached uniform padding leaves, exact PSD
# observation checks. Same protected input graph and balanced coefficient model.
def prime_lift(n,obs):
    p=9*n+1
    while not prime(p):p+=1
    assert 9*n<p<18*n and p%2
    k,r=divmod(p,n)
    assert k>=9 and 0<=r<n
    cs=[1,2,3,0]+[1+(j%2) for j in range(k-4)]
    cs[3]=-sum(cs)
    assert sum(cs)==0
    q=sum(x*x for x in cs);W=max(map(abs,cs))
    delta=F(1,128*p**6); lam=delta/(2*W)
    rows=list(product(range(n),range(k)))+[(i,-1) for i in range(r)]
    assert len(rows)==p
    weight=lambda v:cs[v[1]] if v[1]>=0 else 0
    baseadj=[[] for _ in range(n)]
    for i,j in obs:
        assert i<j and -1<obs[i,j]<1
        baseadj[i].append(j);baseadj[j].append(i)
    assert max(map(len,baseadj),default=0)<=3
    edges={}
    def add_edge(v,w,rij):
        e=frozenset((v,w));assert len(e)==2 and e not in edges
        a,b=weight(v),weight(w)
        val=F(1,p)+lam*lam*a*b*rij
        dv=F(1,p)+lam*lam*a*a;dw=F(1,p)+lam*lam*b*b
        assert val>0 and dv*dw-val*val>0
        edges[e]=val
    for i in range(n):
        for a,b in [(0,1),(1,2),(1,3)]+[(j,j+1) for j in range(3,k-1)]:
            assert cs[a]!=cs[b]
            add_edge((i,a),(i,b),F(1))
        if i<r:add_edge((i,k-1),(i,-1),F(0))
    for (i,j),x in obs.items():
        a=0 if sorted(baseadj[i]).index(j)<2 else 2
        b=0 if sorted(baseadj[j]).index(i)<2 else 2
        add_edge((i,a),(j,b),x)
    adj={v:set() for v in rows}
    for e in edges:
        v,w=e;adj[v].add(w);adj[w].add(v)
    assert max(map(len,adj.values()))<=3
    colors={};components=0
    for v in rows:
        if v in colors:continue
        components+=1;colors[v]=0;Q=deque([v])
        while Q:
            u=Q.popleft()
            for w in adj[u]:
                if w in colors:assert colors[w]!=colors[u]
                else:colors[w]=1-colors[u];Q.append(w)
    girth=10**9
    for v in rows:
        dist={v:0};par={v:None};Q=deque([v])
        while Q:
            u=Q.popleft()
            for w in adj[u]:
                if w not in dist:dist[w]=dist[u]+1;par[w]=u;Q.append(w)
                elif par[u]!=w and par[w]!=u:girth=min(girth,dist[u]+dist[w]+1)
    assert all(sum(weight(v) for v in rows if v[0]==i)==0 for i in range(n))
    assert all(sum(weight(v)**2 for v in rows if v[0]==i)==q for i in range(n))
    assert lam*W<delta<F(1,p*p)
    assert p*lam*W<F(1,p)
    # Every DS one-step representative has row squared deviation <=lambda² W².
    # Real basis parity lower bound cannot be canceled at that radius.
    assert all(abs(p-2*j)>=1 for j in range(p+1))
    for v in rows:
        assert (lam*weight(v))**2<delta**2
    def K(v,w,X):return F(1,p)+lam*lam*weight(v)*weight(w)*X[v[0]][w[0]]
    return p,k,r,cs,q,W,lam,rows,edges,K,girth,components

cnt=[0,0,0,0,0]
for n,ed in [(1,[]),(2,[(0,1)]),(4,[(0,1),(1,2),(2,3),(0,3)]),
             (5,[(i,j) for i in range(2) for j in range(2,5)])]:
    v=[(c(F(i,10)),s(F(i,10))) for i in range(n)]
    X=[[sum(a*b for a,b in zip(u,w)) for w in v] for u in v]
    obs={tuple(sorted(e)):X[e[0]][e[1]] for e in ed}
    p,k,r,cs,q,W,lam,rows,edges,K,girth,comp=prime_lift(n,obs)
    wgt=lambda v:cs[v[1]] if v[1]>=0 else 0
    for e,val in edges.items():
        a,b=e;assert K(a,b,X)==val
    for i,j in product(range(n),repeat=2):
        assert (K((i,0),(j,0),X)-F(1,p))/(lam*lam)==X[i][j]
        cnt[4]+=1
    for a in rows:
        assert sum(K(a,b,X) for b in rows)==1
        for j in range(n):
            assert sum(K(a,b,X)*wgt(b) for b in rows if b[0]==j)==lam*lam*q*wgt(a)*X[a[0]][j]
            cnt[3]+=1
    if n==1:
        import sympy as sp
        # Exact reversible PSD root of this sample via rank-one residual.
        ss=[wgt(a) for a in rows]; l=sp.Rational(lam.numerator,lam.denominator)
        P=sp.Matrix([[sp.Rational(1,p)+l*a*b/sp.sqrt(q) for b in ss] for a in ss])
        PP=P*P
        assert all(sp.simplify(PP[i,j]-K(rows[i],rows[j],X))==0 for i,j in product(range(p),repeat=2))
        assert all(sp.simplify(sum(P[i,:])-1)==0 for i in range(p))
        assert all(x.is_positive for x in P)
    cnt[0]+=1;cnt[1]+=p;cnt[2]+=len(edges)
# Actual protected high-girth parent n0=1; new prime lift stays linear size.
base,E,inner,inverse,bg=construct(1,{},8,F(1,1000),True)
vs=list(base);ix={v:i for i,v in enumerate(vs)}
obs={(min(ix[v],ix[w]),max(ix[v],ix[w])):r for e,r in E.items() for v,w in [tuple(e)]}
p,k,r,cs,q,W,lam,rows,edges,K,girth,comp=prime_lift(len(vs),obs)
assert comp==1 and girth>=bg>=8
print("PASS exact prime Markov controls",cnt)
print("PASS actual high-girth quantum composition",len(vs),"base vertices",p,"prime states",len(edges),"observations","girth",girth,"padding",r)
print("PASS strict odd-row-sign real exclusion bounds on every state")
