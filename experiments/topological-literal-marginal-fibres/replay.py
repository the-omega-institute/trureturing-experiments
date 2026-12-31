#!/usr/bin/env python3
"""Exact homology-to-literal-codimension-one marginal fibre controls."""
from fractions import Fraction as F
from itertools import combinations,permutations,product
from collections import defaultdict,deque
from math import gcd,lcm
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from sympy.matrices.normalforms import ZZ

def sign_sort(a):return (-1)**sum(x>y for i,x in enumerate(a) for y in a[i+1:])
def addori(c,a,w=1):
    if len(set(a))<len(a):return
    a=tuple(a);k=tuple(sorted(a));c[k]=c.get(k,0)+w*sign_sort(a)
def clean(c):return {a:v for a,v in c.items() if v}
def boundary(c):
    b={}
    for f,w in c.items():
        for i in range(len(f)):addori(b,f[:i]+f[i+1:], w*(-1)**i)
    return clean(b)
def scale(c,n):return clean({a:n*v for a,v in c.items()})
def summ(*cs):
    o=defaultdict(int)
    for c in cs:
        for a,x in c.items():o[a]+=x
    return clean(o)
def moore(ds):
    # Wedge via common base vertex 0. Cylinder of d-fold simplicial circle cover plus fan cap.
    nxt=1;top=set();gen=[];loops=[]
    for d in ds:
        b=[0,nxt,nxt+1];nxt+=2
        a=list(range(nxt,nxt+3*d));nxt+=3*d
        z=nxt;nxt+=1;c={};loop={}
        for j in range(3):addori(loop,[b[j],b[(j+1)%3]])
        for i in range(3*d):
            j=i%3;x=a[i];y=a[(i+1)%(3*d)]
            for f,w in [([x,y,b[(j+1)%3]],-1),([x,b[(j+1)%3],b[j]],-1),([z,x,y],1)]:
                top.add(tuple(sorted(f)));addori(c,f,w)
        assert boundary(c)==scale(loop,d)
        gen.append(clean(c));loops.append(loop)
    return top,gen,loops,nxt
def suspend(top,gen,loops,nxt):
    v,w=nxt,nxt+1
    T={tuple(sorted(f+(u,))) for f in top for u in [v,w]}
    def su(c):
        o={}
        for f,a in c.items():addori(o,f+(v,),a);addori(o,f+(w,),-a)
        return clean(o)
    return T,list(map(su,gen)),list(map(su,loops)),nxt+2
def faces(top,k):return sorted({f0 for f in top for f0 in combinations(f,k)})
def snf_torsion(top):
    d=len(next(iter(top)))-1;R=faces(top,d);C=sorted(top);ix={e:i for i,e in enumerate(R)}
    M=sp.zeros(len(R),len(C))
    for j,f in enumerate(C):
        for i in range(d+1):M[ix[f[:i]+f[i+1:]],j]=(-1)**i
    D=smith_normal_form(M,domain=ZZ)
    diag=[abs(int(D[i,i])) for i in range(min(D.shape)) if D[i,i]]
    return [a for a in diag if a>1], len(C)-len(diag)
def flags(top):
    return sorted({tuple(tuple(sorted(p[:j+1])) for j in range(len(p)))
                   for f in top for p in permutations(f)})
def sd(c):
    # Oriented barycentric chain: tuple of faces in increasing dimension, sign of permutation.
    out={}
    for f,w in c.items():
        for p in permutations(f):
            q=tuple(tuple(sorted(p[:j+1])) for j in range(len(p)))
            out[q]=out.get(q,0)+w*sign_sort(p)
    return clean(out)
def sbound(c):
    b=defaultdict(int)
    for f,w in c.items():
        for j in range(len(f)):b[f[:j]+f[j+1:]]+=(-1)**j*w
    return clean(b)
def all_marg(c):
    R=defaultdict(int)
    for f,w in c.items():
        for j in range(len(f)):R[j,f[:j]+f[j+1:]]+=w
    return clean(R)
def incidence(T):
    rows=defaultdict(list)
    for i,f in enumerate(T):
        for j in range(len(f)):rows[j,f[:j]+f[j+1:]].append(i)
    return rows
def reconstruct_mask(T):
    # Every complete tuple passing all d-marginal supports must be a chain.
    n=len(T[0]);allowed=set(incidence(T));out=[]
    # Explicit combinatorial chain extension, not Cartesian explosion.
    alph=[sorted({f[j] for f in T}) for j in range(n)]
    def extend(p):
        j=len(p)
        if j==n:
            if all((i,p[:i]+p[i+1:]) in allowed for i in range(n)):out.append(p)
            return
        for x in alph[j]:
            if not p or set(p[-1])<set(x):extend(p+(x,))
    extend(())
    # For this flag complex pair membership in every d-marginal gives comparability,
    # hence no rejected nonchain can be supported. Verify allowed rows are chains.
    assert all(all(set(x)<set(y) for x,y in zip(f,f[1:])) for i,f in allowed)
    assert sorted(out)==T
    return alph
def rankmod(rows,n,p):
    basis={}
    for v in rows.values():
        r={i:1 for i in v}
        while r:
            j=min(r);a=r[j]%p
            if not a:del r[j];continue
            if j not in basis:
                iv=pow(a,-1,p);basis[j]={i:w*iv%p for i,w in r.items() if w%p};break
            for i,w in basis[j].items():
                t=(r.get(i,0)-a*w)%p
                if t:r[i]=t
                elif i in r:del r[i]
    return len(basis)
def lower_marg(b,n,S):
    j=next(i for i in range(n) if i not in S);o=defaultdict(int)
    for (k,f),x in b.items():
        if k!=j:continue
        vals=dict(zip((i for i in range(n) if i!=j),f))
        o[tuple(vals[i] for i in S)]+=x
    # Independently compare every possible containing supplied marginal.
    for k in range(n):
        if k in S:continue
        q=defaultdict(int)
        for (h,f),x in b.items():
            if h!=k:continue
            vals=dict(zip((i for i in range(n) if i!=k),f));q[tuple(vals[i] for i in S)]+=x
        assert clean(q)==clean(o)
    return clean(o)
def ambient_extension(b,alph):
    n=len(alph);base=[a[0] for a in alph];q=defaultdict(int)
    for k in range(n):
        for S in combinations(range(n),k):
            lm=lower_marg(b,n,S)
            for f,x in lm.items():
                z=base[:]
                for i,a in zip(S,f):z[i]=a
                q[tuple(z)]+=(-1)**(n-k+1)*x
    q=clean(q)
    assert all(x.denominator==1 for x in q.values())
    assert all_marg(q)==b
    return q

# Exact Moore cyclic/group classes and suspended higher-dimensional cases.
cases=flags_count=classes=ext_count=0
for ds,dim,smith_expected in [([2],2,[2]),([3],2,[3]),([4],2,[4]),([5],2,[5]),([2,2],2,[2,2]),([2,3],2,[6]),([3,4],2,[12]),([2],3,[2]),([3],3,[3])]:
    K,G,B,n=moore(ds)
    for _ in range(dim-2):
        K,G,B,n=suspend(K,G,B,n)
    assert snf_torsion(K)==(smith_expected,0)
    for c,b,d in zip(G,B,ds):assert boundary(c)==scale(b,d)
    T=flags(K);A=incidence(T);alph=reconstruct_mask(T)
    p=101
    assert all(p%d for d in ds)
    assert rankmod(A,len(T),p)==len(T)
    gg=list(map(sd,G));bb=list(map(sd,B))
    for c,b,d in zip(gg,bb,ds):
        assert sbound(c)==scale(b,d)
        assert set(c)<=set(T)
    for ks in product(*(range(d) for d in ds)):
        x={f:F(1)+sum(F(k,d)*c.get(f,0) for k,d,c in zip(ks,ds,gg)) for f in T}
        assert all(y>0 for y in x.values())
        b=all_marg(x);assert all(y.denominator==1 and y>0 for y in b.values())
        z=ambient_extension(b,alph);ext_count+=1
        # Exact denominator and full scale spectrum by rank injectivity.
        order=lcm(*(d//gcd(k,d) for k,d in zip(ks,ds)))
        assert lcm(*(v.denominator for v in x.values()))==order
        for m in range(1,2*order+1):
            assert all((m*y).denominator==1 for y in x.values())==(m%order==0)
        classes+=1
    cases+=1;flags_count+=len(T)

# Closed orientable sphere, closed nonorientable RP2, open disk:
# literal barycentric all-codimension-one marginals and dual graph parity.
rp2=[(1,2,3),(1,2,4),(1,3,5),(1,4,6),(1,5,6),(2,3,6),(2,4,5),(2,5,6),(3,4,5),(3,4,6)]
sphere=list(combinations(range(4),3));disk=[(0,1,2)]
surf=0;dual_edges=0;markov=0
for K,expect in [(set(sphere),'even'),(set(rp2),'odd'),(set(disk),'boundary')]:
    T=flags(K);A=incidence(T);alph=reconstruct_mask(T)
    H={i:set() for i in range(len(T))};unary=set()
    for ids in A.values():
        assert len(ids) in (1,2)
        if len(ids)==1:unary.add(ids[0])
        else:a,b=ids;H[a].add(b);H[b].add(a);dual_edges+=1
    color={0:0};q=deque([0]);odd=False
    while q:
        a=q.popleft()
        for b in H[a]:
            if b not in color:color[b]=1-color[a];q.append(b)
            else:odd|=color[a]==color[b]
    assert len(color)==len(T)
    assert expect==('boundary' if unary else 'odd' if odd else 'even')
    if expect=='boundary':
        x={f:F(1) for f in T};assert rankmod(A,len(T),101)==len(T);assert all(v==1 for v in x.values())
    else:
        x={f:F(1,2) for f in T}
        assert all(v==1 for v in all_marg(x).values())
        if expect=='odd':
            assert rankmod(A,len(T),101)==len(T)
            assert all((m*F(1,2)).denominator==1 if m%2==0 else (m*F(1,2)).denominator==2 for m in range(1,9))
        else:
            assert rankmod(A,len(T),101)==len(T)-1
            move={f:(-1)**color[i] for i,f in enumerate(T)}
            assert not all_marg(move)
            for m in range(1,7):
                for z in range(m+1):
                    u={f:F(z if color[i]==0 else m-z) for i,f in enumerate(T)}
                    assert all(v==m for v in all_marg(u).values())
                markov+=m
            assert sum(v>0 for v in move.values())==sum(v<0 for v in move.values())
    ambient_extension(all_marg(x),alph);surf+=1
print('PASS Moore/suspension complexes',cases,'literal flags',flags_count,'torsion classes',classes,'signed ambient extensions',ext_count,'surface controls',surf,'dual adjacencies',dual_edges,'primitive move transitions',markov)
