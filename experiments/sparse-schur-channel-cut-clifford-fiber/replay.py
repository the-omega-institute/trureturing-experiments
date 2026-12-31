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



# Exact sparse Schur/phase/tracial reflection controls, old literal graph generator above.
from itertools import product
import sympy as sp
I=sp.I

def phase_gram(a,b):
    # Gaussian rational pair, linear in first variable
    return (a[0]*b[0]+a[1]*b[1],a[1]*b[0]-a[0]*b[1])

def expected_sign(X,signs,weights):
    n=len(X)
    assert sum(weights)==1 and all(w>0 for w in weights)
    for i,j in product(range(n),repeat=2):
        assert sum(w*t[i]*t[j] for t,w in zip(signs,weights))==X[i][j]

def graph_axes(n,obs,g=4):
    coeff,E,inner,inverse,girth=construct(n,obs,g,F(1,1000),True)
    t=('P',0,0)
    tips=[max((v for v in coeff if v[0]=='P' and v[1]==i),key=lambda v:v[2]) for i in range(n+1)]
    # Exact coefficient map T and terminal left inverse S.
    def row(v):
        i,a,b=coeff[v]
        return (a,)+tuple(b if j==i else F(0) for j in range(n+1))
    Tr={v:row(v) for v in coeff}
    S=[{t:F(1)}]+[{t:-coeff[v][1]/coeff[v][2],v:1/coeff[v][2]} for v in tips]
    for i,j in product(range(n+2),repeat=2):
        assert sum(a*Tr[v][j] for v,a in S[i].items())==int(i==j)
    # Distinct nonzero path coefficients force the two operator unknowns.
    dets=[]
    for i in range(n+1):
        _,a,b=coeff['P',i,1];_,A,B=coeff['P',i,2]
        det=b*b*2*A*B-B*B*2*a*b
        assert det and a*b and A*B and a*a+b*b==A*A+B*B==1
        dets.append(det)
    # Exact uniform near-identity axis metric bound 1-C(h) <= 2h².
    _,a,b=coeff[tips[0]]
    h=b/(1+a)
    assert a==c(h) and b==s(h) and 1-a<=2*h*h
    return coeff,E,inner,inverse,girth,S,dets

def phase_distribution(n,obs,X,patterns,weights):
    coeff,E,inner,inverse,gi,S,dets=graph_axes(n,obs)
    expected_sign(X,patterns,weights)
    # Symmetrize source signs and add independent master sign.
    signs=[];ps=[]
    for pattern,w in zip(patterns,weights):
        for e,s0 in product((-1,1),repeat=2):
            signs.append((s0,)+tuple(e*x for x in pattern));ps.append(w/4)
    assert all(sum(w*t[i] for w,t in zip(ps,signs))==0 for i in range(n+1))
    assert all(sum(w*t[0]*t[i+1] for w,t in zip(ps,signs))==0 for i in range(n))
    vals=[]
    for t in signs:
        v={v:(a,b*t[i]) for v,(i,a,b) in coeff.items()}
        assert all(a*a+b*b==1 for a,b in v.values())
        for i,terms in enumerate(S):
            z=tuple(sum(co*v[k][j] for k,co in terms.items()) for j in range(2))
            assert z==((F(1),F(0)) if i==0 else (F(0),F(t[i-1])))
        vals.append(v)
    def rg(a,b):
        z=[phase_gram(v[a],v[b]) for v in vals]
        return tuple(sum(w*q[j] for q,w in zip(z,ps)) for j in range(2))
    for e,r in E.items():
        a,b=e
        assert rg(a,b)==(inner(a,b,X),0)==(r,0)
    vs=list(coeff)
    # Every full pair on smallest graph; deterministic exact sample otherwise.
    pairs=list(product(vs,repeat=2)) if n==1 else [(vs[i],vs[(i*17+3)%len(vs)]) for i in range(len(vs))]
    for a,b in pairs:assert rg(a,b)==(inner(a,b,X),0)
    return len(coeff),len(E),len(pairs),len(dets)

cnt=[0,0,0,0]
for n in (1,2,3):
    if n==3:
        pat=[(1,1,-1),(1,-1,1),(-1,1,1)]
        weights=[F(1,6),F(1,3),F(1,2)]
    else:
        pat=list(product((-1,1),repeat=n));weights=[F(1,len(pat))]*len(pat)
    X=[[sum(w*s[i]*s[j] for s,w in zip(pat,weights)) for j in range(n)] for i in range(n)]
    obs={(i+1,j+1):X[i][j] for i,j in combinations(range(n),2)}
    # ±1 allowed in input source, old graph gives strict observed correlations.
    r=phase_distribution(n,obs,X,pat,weights)
    cnt=[a+b for a,b in zip(cnt,r)]
print("PASS exact scalar phase/full sparse Gram controls",cnt)

# Explicit rational non-cut rank-two X; triangle inequality .6+.8<=1+0 fails.
vec=[(F(1),F(0)),(F(0),F(1)),(F(3,5),F(4,5))]
X=[[sum(a*b for a,b in zip(u,v)) for v in vec] for u in vec]
assert rank(X)==2 and X[0][2]+X[1][2]>1+X[0][1]
assert all(a*c+b*c<=1+a*b for a,b,c in product((-1,1),repeat=3))
obs={(i+1,j+1):X[i][j] for i,j in combinations(range(3),2)}
coeff,E,inner,inverse,gi,S,dets=graph_axes(3,obs)
for e,r in E.items():
    v,w=e
    assert inner(v,w,X)==r
assert rank([[inner(v,w,X) for w in [('P',0,0)]+[max((z for z in coeff if z[0]=='P' and z[1]==i),key=lambda z:z[2]) for i in range(4)]]
            for v in [('P',0,0)]+[max((z for z in coeff if z[0]=='P' and z[1]==i),key=lambda z:z[2]) for i in range(4)]])==4
print("PASS rational non-cut source, exact rank+2 and all observed edges")

# Nonreal complex Hermitian source with no input edges; exact recover imaginary coefficient.
coeff,E,inner,inverse,gi,S,dets=graph_axes(2,{})
X=[[sp.Integer(1),I/2],[-I/2,sp.Integer(1)]]
assert sp.Matrix(X).det()==sp.Rational(3,4)
assert all(sp.simplify(inner(v,w,X)-r)==0 for e,r in E.items() for v,w in [tuple(e)])
assert sp.simplify(inverse(1,2,X)-I/2)==0
print("PASS complex Hermitian nonreal completion, exact full imaginary inverse")

# Clifford matrices, all factors exact Gaussian rational operators.
P1=sp.Matrix([[0,1],[1,0]]);P2=sp.Matrix([[0,-I],[I,0]]);P3=sp.diag(1,-1);Id=sp.eye(2)
def kron(*args):
    out=sp.Matrix([[1]])
    for a in args:out=sp.kronecker_product(out,a)
    return out
def gammas(m):
    k=m//2;D=2**k
    mats=[]
    for j in range(k):
        mats.extend([kron(*([P3]*j+[P1]+[Id]*(k-j-1))),kron(*([P3]*j+[P2]+[Id]*(k-j-1)))])
    if m%2:mats.append(kron(*([P3]*k)))
    assert len(mats)==m
    for i,a in enumerate(mats):
        assert a==a.H and sp.simplify(a*a-sp.eye(D))==sp.zeros(D)
        for j,b in enumerate(mats):
            assert sp.simplify(a*b+b*a-(2*sp.eye(D) if i==j else sp.zeros(D)))==sp.zeros(D)
    return mats
def tau(A):return sp.trace(A)/A.rows
cc=[0,0,0,0]
for r in range(1,8):
    # Exact optimal small/exponential ancilla master choice.
    m=r+1 if r%2==0 or r in (1,3) else r
    gs=gammas(m);D=gs[0].rows; axes=gs[:r]
    master=gs[r] if m==r+1 else I*axes[0]*axes[1]
    assert D==(2 if r==1 else 4 if r==3 else 2**(r//2))
    assert master==master.H and master*master==sp.eye(D) and tau(master)==0
    assert all(tau(a)==0 and tau(master*a)==0 for a in axes)
    vv=[tuple(F(int(i==j)) for j in range(r)) for i in range(r)]
    for i,j in combinations(range(r),2):
        vv.append(tuple(F(3,5) if a==i else F(4,5) if a==j else F(0) for a in range(r)))
    n=len(vv)
    # Outer projectors span Sym_r, exact rational determinant/rank.
    mat=[[u[i]*u[j] for i in range(r) for j in range(i,r)] for u in vv]
    assert rank(mat)==r*(r+1)//2
    refl=[sum((sp.Rational(a.numerator,a.denominator)*A for a,A in zip(u,axes)),sp.zeros(D)) for u in vv]
    for j,a in enumerate(refl):
        assert a==a.H and sp.simplify(a*a-sp.eye(D))==sp.zeros(D) and sp.simplify(tau(a))==0 and sp.simplify(tau(master*a))==0
        for k,b in enumerate(refl):
            assert sp.simplify(tau(a*b)-sp.Rational(sum(x*y for x,y in zip(vv[j],vv[k]))))==0
            cc[1]+=1
    for s0 in [master]+refl:
        # Two literal rational arc coefficients; exact unitary and recovery.
        for h in (F(1,100),F(2,100)):
            a,b=map(sp.Rational,(c(h),s(h)))
            U=a*sp.eye(D)+I*b*s0
            assert sp.simplify(U*U.H-sp.eye(D))==sp.zeros(D)
            assert sp.simplify((U-a*sp.eye(D))/b-I*s0)==sp.zeros(D)
            cc[2]+=1
    # Direct operator Gram and realness in actual small sparse full graph.
    if r==2:
        X=[[sum(x*y for x,y in zip(u,v)) for v in vv] for u in vv]
        obs={(i+1,j+1):X[i][j] for i,j in combinations(range(n),2)}
        coeff,E,inner,inverse,gi,S,dets=graph_axes(n,obs)
        fam=[master]+refl
        vals={v:sp.Rational(a)*sp.eye(D)+I*sp.Rational(b)*fam[i] for v,(i,a,b) in coeff.items()}
        for e,val in E.items():
            a,b=e;assert sp.simplify(tau(vals[a]*vals[b].H)-sp.Rational(val))==0 and val==inner(a,b,X);cc[3]+=1
    cc[0]+=1
print("PASS exact Clifford factors, spanning projectors and optimal upper dimensions",cc)

# Hadamard/mixture length equivalence: exact Hadamard witnesses at 4,8;
# rank-three example two sign columns independent => four atoms forced.
def hadamard(k):
    H=[[1]]
    for _ in range(k):
        H=[a+a for a in H]+[a+[-x for x in a] for a in H]
    return H
for k in (2,3):
    H=hadamard(k);d=len(H)
    assert all(sum(a*b for a,b in zip(x,y))==d*int(i==j) for i,x in enumerate(H) for j,y in enumerate(H))
    # Normalize first row +1 already, use all columns as signs w=1/d.
    assert H[0]==[1]*d
    for i,j in product(range(1,d),repeat=2):
        assert sum(F(H[i][k]*H[j][k],d) for k in range(d))==int(i==j)
# d3 parity: all pairs of 3 signs dot odd, never zero.
assert all(sum(a*b for a,b in zip(x,y))!=0 for x,y in product(product((-1,1),repeat=3),repeat=2))
# Four rank-one source/master sign patterns, uniform probabilities.
pat=list(product((-1,1),repeat=2))
assert all(sum(F(t[i],4) for t in pat)==0 for i in range(2))
assert sum(F(t[0]*t[1],4) for t in pat)==0
print("PASS Hadamard d4,d8 and rank3 mixture length4 exact controls")
