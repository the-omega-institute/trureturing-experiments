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





# Exact common-largest-arc XOR gadget. Prior graph constructor above is protected #2020.
from itertools import product
from math import lcm
import sympy as sp

def arc(t,q):
    D=1-t*t
    return (1-D*q*q)/(1+D*q*q),2*q/(1+D*q*q)
def inc(t,x,y):
    c,k=arc(t,x);e,l=arc(t,y)
    return c*e+(1-t*t)*k*l,c*l-k*e
def paths(t,g):
    assert -1<t<1
    end={h:1/(1+h*t) for h in (1,-1)}
    q0=min(end.values())/2
    _,k0=arc(t,q0)
    out=[]
    for h in (1,-1):
        # Exact recursive rational subdivision of the remaining angle.
        cuts=[F(0),q0]; stack=[(q0,end[h])]
        while stack:
            x,y=stack.pop();C,K=inc(t,x,y)
            if C>0 and 0<K<k0:cuts.append(y)
            else:
                z=(x+y)/2;stack.extend([(z,y),(x,z)])
        while (len(cuts)-1)%2 or len(cuts)-1<g:
            cuts.insert(-1,(cuts[-2]+cuts[-1])/2)
        assert cuts[-1]==end[h]
        cs=[arc(t,q) for q in cuts]
        assert cs[0]==(1,0) and cs[-1]==(h*t,1)
        coeff=[(c-h*t*k,h*k) for c,k in cs];coeff[-1]=(F(0),F(1))
        pairs=[inc(t,x,y) for x,y in zip(cuts,cuts[1:])]
        assert all(c*c+(1-t*t)*k*k==1 and k>0 for c,k in pairs)
        assert pairs[0][1]==k0 and all(c>0 and k<k0 for c,k in pairs[1:])
        W=[1/k for c,k in pairs];C=[c for c,k in pairs]
        assert W[0]==min(W)==1/k0
        out.append((h,coeff,W,C))
    return out

def local(t,g):
    pp=paths(t,g);coords=[(F(1),F(0)),(F(0),F(1))]
    edges=[];diag=[F(0),F(0)];parts=[];qcap=F(0);ccap=F(0);piv=0
    for h,co,W,C in pp:
        m=len(W);i0=len(coords);p=[0]+list(range(i0,i0+m-1))+[1]
        coords+=co[1:-1];diag += [F(0)]*(m-1)
        for j,(a,b) in enumerate(zip(p,p[1:])):
            w=W[j];diag[a]+=w*C[j];diag[b]+=w*C[j]
            edges.append((a,b,w*(h if j==m-1 else 1)))
        parts.append((h,p,W,C))
        qcap+=sum(w*c for w,c in zip(W,C));ccap+=sum(W)
        # Exact positive tridiagonal LDL (fast, not dense)
        d=W[0]*C[0]+W[1]*C[1];assert d>0;piv+=1
        for j in range(1,m-1):
            d=W[j]*C[j]+W[j+1]*C[j+1]-W[j]**2/d
            assert d>0;piv+=1
    ccap-=2*pp[0][2][0]
    assert qcap>ccap
    # AU=0 with exact sparse recurrence; terminal identity rows imply zero Schur complement.
    ax=[[d*a,d*b] for d,(a,b) in zip(diag,coords)]
    for i,j,w in edges:
        for k in range(2):ax[i][k]-=w*coords[j][k];ax[j][k]-=w*coords[i][k]
    assert all(a==b==0 for a,b in ax)
    for a,b in coords:assert a*a+b*b+2*a*b*t==1
    def iner(x,y):
        a,b=coords[x];c,d=coords[y];return a*c+b*d+t*(a*d+b*c)
    assert sum(w*iner(i,j) for i,j,w in edges)==qcap==sum(diag)/2
    # Each choice of endpoint signs attains exact same classical cap.
    for a,b in product((-1,1),repeat=2):
        sg={0:a,1:b}
        for h,p,W,C in parts:
            sign=a if a*b==h else -a
            sg.update({x:sign for x in p[1:-1]})
        assert sum(w*sg[i]*sg[j] for i,j,w in edges)==ccap
    return coords,edges,diag,parts,qcap,ccap,piv

def xor_lift(V,E,g):
    V=list(V);vi={v:i for i,v in enumerate(V)};n=len(V);adj0={v:[] for v in V}
    for e in E:
        a,b=sorted(e,key=vi.get);adj0[a].append(b);adj0[b].append(a)
    rows=[];cols=[];edges=[];ports={};roots=[];mates=[];parts=[];sg_owner={}
    def node(row,c=0,owner=None):
        i=len(rows);rows.append(row);cols.append(c)
        if owner is not None:sg_owner[i]=owner
        return i
    def edge(a,b,w):assert a!=b and w!=0;edges.append((a,b,w))
    def clone(a,b,i):
        q=node({i:F(1)},1,i);edge(a,q,F(1));edge(q,b,F(1));return q
    for v in V:
        i=vi[v];r={i:F(1)}
        back=[node(r,owner=i) for _ in range(max(1,len(adj0[v])))]
        roots.append(back[0]);mate=None
        for l,x in enumerate(back[1:],1):
            q=clone(back[l-1],x,i)
            if l==1:mate=q
        for b,x in zip(adj0[v],back):
            p=node(r,owner=i);ports[v,b]=p;q=clone(x,p,i)
            if mate is None:mate=q
        if mate is None:
            mate=node(r,1,i);edge(back[0],mate,F(1))
        mates.append(mate)
    ccap=qcap=F(len(edges));piv=0
    for e,t in E.items():
        a,b=sorted(e,key=vi.get);i,j=vi[a],vi[b];p,q=ports[a,b],ports[b,a]
        co,W,d,ps,Q,C,k=local(t,g);qcap+=Q;ccap+=C;piv+=k
        ids={0:p,1:q}
        for h,path,ww,cs in ps:
            for l,v in enumerate(path[1:-1],1):
                x,y=co[v];ids[v]=node({k:z for k,z in [(i,x),(j,y)] if z},l%2)
            parts.append((h,[ids[x] for x in path],i,j))
        for x,y,w in W:edge(ids[x],ids[y],w)
    A={i:set() for i in range(len(rows))}
    for a,b,w in edges:
        assert cols[a]!=cols[b] and b not in A[a]
        A[a].add(b);A[b].add(a)
    assert max(map(len,A.values()))<=3
    assert all(rows[a]==rows[b]=={i:F(1)} and cols[a]==0 and cols[b]==1
               for i,(a,b) in enumerate(zip(roots,mates)))
    seen={0};Q=deque([0])
    while Q:
        for u in A[Q.popleft()]:
            if u not in seen:seen.add(u);Q.append(u)
    assert len(seen)==len(A)
    for sig in (list(product((-1,1),repeat=n)) if n<=7 else [tuple(1 for _ in V),tuple((-1)**j for j in range(n))]):
        sg={i:sig[j] for i,j in sg_owner.items()}
        for h,path,i,j in parts:
            sign=sig[i] if sig[i]*sig[j]==h else -sig[i]
            sg.update({x:sign for x in path[1:-1]})
        assert len(sg)==len(rows) and sum(w*sg[i]*sg[j] for i,j,w in edges)==ccap
    M=sum(abs(w) for a,b,w in edges)
    assert 0<ccap<=qcap<=M
    if E:assert ccap<qcap
    return rows,cols,edges,roots,mates,A,qcap,ccap,M,piv

def verify(V,E,get,g,bfs=True):
    V=list(V); R,C,W,L,B,A,Q,K,M,p=xor_lift(V,E,g)
    def gr(a,b):
        return sum(u*v*get(V[i],V[j]) for i,u in R[a].items() for j,v in R[b].items())
    assert all(gr(i,i)==1 for i in A)
    assert sum(w*gr(i,j) for i,j,w in W)==Q
    for i,j in product(range(len(V)),repeat=2):
        assert gr(L[i],B[j])==get(V[i],V[j])
    if bfs:
        girth=10**9
        for v in A:
            ds={v:0};pa={v:None};q=deque([v])
            while q:
                u=q.popleft()
                for w in A[u]:
                    if w not in ds:ds[w]=ds[u]+1;pa[w]=u;q.append(w)
                    elif pa[u]!=w and pa[w]!=u:girth=min(girth,ds[u]+ds[w]+1)
        assert girth>=g
    return R,C,W,L,B,A,Q,K,M,p

count=pivots=vertices=edges=0
for d in range(2,8):
    for t in map(lambda n:F(n,d),range(-d+1,d)):
        for g in (4,8):
            co,W,a,P,Q,K,k=local(t,g);count+=1;pivots+=k
# Literal protected high-girth #2020 supplier under varying t values:
# its entire graph checked by inherited constructor. Sample edge value types then exact local transfer.
C,E,inner,inv,gg=construct(1,{},4,F(1,10),True)
for t in sorted(set(E.values()))[::max(1,len(set(E.values()))//3)]:
    co,W,a,P,Q,K,k=local(t,4);count+=1;pivots+=k
for g in (4,8,12):
    X=[[F(1),F(0),F(3,5)],[F(0),F(1),F(4,5)],[F(3,5),F(4,5),F(1)]]
    E={frozenset((0,1)):F(0),frozenset((1,2)):F(4,5)}
    R,C,W,L,B,A,Q,K,M,p=verify(range(3),E,lambda i,j:X[i][j],g)
    vertices+=len(R);edges+=len(W);pivots+=p
# Exact full operator realization for Clifford complete orthogonality sources.
I=sp.I;Id=sp.eye(2);P1=sp.Matrix([[0,1],[1,0]]);P2=sp.Matrix([[0,-I],[I,0]]);P3=sp.diag(1,-1)
def kron(*a):return sp.kronecker_product(*a) if a else sp.eye(1)
def gammas(r):
    if r==1:return [sp.eye(1)]
    k=r//2;mat=[]
    for j in range(k):
        mat.extend([kron(*([P3]*j+[P1]+[Id]*(k-j-1))),kron(*([P3]*j+[P2]+[Id]*(k-j-1)))])
    if r%2:mat.append(kron(*([P3]*k)))
    return mat
opcount=crosscount=0
for r in range(1,7):
    E={frozenset((i,j)):F(0) for i,j in combinations(range(r),2)}
    R,C,W,L,B,A,Q,K,M,p=verify(range(r),E,lambda i,j:F(i==j),4,bfs=r<=4)
    vertices+=len(R);edges+=len(W);pivots+=p
    gs=gammas(r);d=2**(r//2)
    assert all(a.rows==d and a==a.H and a*a==sp.eye(d) for a in gs)
    for i,j in combinations(range(r),2):assert gs[i]*gs[j]+gs[j]*gs[i]==sp.zeros(d)
    obs=[sum((sp.Rational(x.numerator,x.denominator)*gs[i] for i,x in row.items()),sp.zeros(d)) for row in R]
    assert all(a==a.H and sp.simplify(a*a-sp.eye(d))==sp.zeros(d) for a in obs);opcount+=len(obs)
    for i,j,w in W:
        got=sp.simplify(sp.trace(obs[i]*obs[j])/d)
        want=sum(R[i].get(k,F(0))*R[j].get(k,F(0)) for k in range(r))
        assert got==sp.Rational(want.numerator,want.denominator);crosscount+=1
# Quantitative stress near-opt bound in exact rank2 local t=0 control.
co,W,diag,ps,Q,K,p=local(F(0),4)
N=len(co);V=[list(a) for a in co];V[2]=[F(3,5),F(4,5)]
A=[[F(0) for _ in range(N)] for _ in range(N)]
for i in range(N):A[i][i]=diag[i]
for i,j,w in W:A[i][j]=-w;A[j][i]=-w
gap=Q-sum(w*sum(a*b for a,b in zip(V[i],V[j])) for i,j,w in W)
assert gap>=0
L=lcm(*(x.denominator for r in A for x in r));H=L*sum(diag);rankA=N-2
lam=1/(L*H**(rankA-1))
R=[[F(i==j)-(co[i][j] if j<2 else 0) for j in range(N)] for i in range(N)]
err=sum((V[i][k]-sum(co[i][j]*V[j][k] for j in range(2)))**2 for i in range(N) for k in range(2))
assert err <= sum(abs(x) for r in R for x in r)**2*2*gap/lam
print('PASS local exact cycles',count,'LDL pivots',pivots,'global vertices',vertices,'global edges',edges,'exact lifted operators',opcount,'scored traces',crosscount,'robust rational stress control',1)
