#!/usr/bin/env python3
"""Exact common-Kramers and clock classification of the known F6 fiber."""
from itertools import permutations,product
# Q(z,d), z=zeta12, z^4-z^2+1=0, d^2-(1-sqrt3)d+1=0.
Z0=(0,0,0,0);Z1=(1,0,0,0);Z=(0,1,0,0)
def ba(a,b):return tuple(x+y for x,y in zip(a,b))
def bs(a,k):return tuple(x*k for x in a)
def bm(a,b):
    p=[0]*7
    for i,x in enumerate(a):
        for j,y in enumerate(b):p[i+j]+=x*y
    for i in range(6,3,-1):p[i-2]+=p[i];p[i-4]-=p[i]
    return tuple(p[:4])
zp=[Z1]
for _ in range(12):zp.append(bm(zp[-1],Z))
assert zp[12]==Z1
def bz(k):return zp[k%12]
def bc(a):
    q=Z0
    for i,x in enumerate(a):q=ba(q,bs(bz(-i),x))
    return q
A=ba(Z1,bs(ba(bz(1),bz(-1)),-1)) # 1-sqrt3
O=(Z0,Z0);ONE=(Z1,Z0);D=(Z0,Z1)
def add(a,b):return ba(a[0],b[0]),ba(a[1],b[1])
def neg(a):return bs(a[0],-1),bs(a[1],-1)
def cm(a,b):
    u,v=a;x,y=b;vy=bm(v,y)
    return ba(bm(u,x),bs(vy,-1)),ba(ba(bm(u,y),bm(v,x)),bm(A,vy))
def cc(a):
    u,v=map(bc,a)
    return ba(u,bm(A,v)),bs(v,-1)
def z(k):return bz(k),Z0
def ns(a):return cm(a,cc(a))
def cs(xs):
    q=O
    for x in xs:q=add(q,x)
    return q
assert cm(D,cc(D))==ONE
assert cm(D,D)==add(neg(ONE),cm((A,Z0),D))
def normalize(v):return tuple(cm(x,cc(v[0])) for x in v)
def mode(v,k):return tuple(cm(x,z(2*k*r)) for r,x in enumerate(v))
dchirp=tuple(z(3*(r%2)+4*(r%3)**2) for r in range(6))
gauss={normalize(mode(v,k)) for v in (dchirp,tuple(cc(x) for x in dchirp)) for k in range(6)}
i=z(3);di=cc(D)
bj=(ONE,cm(i,D),neg(D),neg(i),neg(di),cm(i,di))
non={normalize(mode(tuple(bj[(r-l)%6] for r in range(6)),k)) for k,l in product(range(6),repeat=2)}
assert len(gauss)==12 and len(non)==36 and not gauss&non
V=sorted(gauss|non)
for v in V:
    assert all(ns(x)==ONE for x in v) and v[0]==ONE
    assert all(ns(cs(mode(v,k)))==((6,0,0,0),Z0) for k in range(6))
def inner(a,b):return cs(cm(cc(x),y) for x,y in zip(a,b))
adj=[set() for _ in V]
for i,j in product(range(len(V)),repeat=2):
    if i<j and inner(V[i],V[j])==O:adj[i].add(j);adj[j].add(i)
cliques=[]
def rec(q,cand):
    if len(q)==6:cliques.append(q);return
    if len(q)+len(cand)<6:return
    for a in sorted(cand):
        rec(q+(a,),{b for b in cand if b>a and b in adj[a]})
rec((),set(range(48)))
assert len(cliques)==16
# All antiunitaries preserving I and F6 modulo global phase.
pair=[]
for a,b,t in product((1,5),range(6),range(6)):
    pi=tuple((a*r+b)%6 for r in range(6))
    kram=all(pi[pi[r]]==r and (2*t*(r-pi[r]))%12==6 for r in range(6))
    pair.append((pi,t,kram))
assert len(pair)==72 and sum(kram for _,_,kram in pair)==6
def J(v,pi,t):return normalize(tuple(cm(z(2*t*r),cc(v[pi[r]])) for r in range(6)))
def pairparts(pi):
    return tuple((r,pi[r]) for r in range(6) if r<pi[r])
def clock(v,parts,lab):
    e=[0]*6
    for (r,s),j in zip(parts,lab):e[r]=e[s]=4*j
    return normalize(tuple(cm(x,z(e[r])) for r,x in enumerate(v)))
Fcols={mode((ONE,)*6,k) for k in range(6)}
from collections import Counter
# Basis representations: I columns are standard coordinate unit vectors;
# F and all third bases have unimodular dephased columns. The normalization
# of each nonstandard basis is sqrt6, omitted projectively.
Icols=tuple(tuple(ONE if i==j else O for i in range(6)) for j in range(6))
Fcoltuple=tuple(mode((ONE,)*6,k) for k in range(6))
bases=[Icols,Fcoltuple]+[tuple(V[i] for i in q) for q in cliques]
# Pair antiunitary permutations on any individual ray set.
def projectively_equal(a,b):
    j=next((j for j in range(6) if b[j]!=O),None)
    return j is not None and a[j]!=O and all(cm(a[r],b[j])==cm(a[j],b[r]) for r in range(6))
def Jraw(v,pi,t):return tuple(cm(z(2*t*r),cc(v[pi[r]])) for r in range(6))
def perm_on_basis(pi,t,B):
    out=[]
    for v in B:
        w=Jraw(v,pi,t)
        matches=[j for j,b in enumerate(B) if projectively_equal(w,b)]
        if len(matches)!=1:return None
        out.append(matches[0])
    if len(set(out))!=6:return None
    return tuple(out)
# Cache common antiunitary permutations for every basis.
perms={}
for idx,(pi,t,kram) in enumerate(pair):
    for bi,B in enumerate(bases):
        # I and F permutations known directly, but general exact control.
        pp=perm_on_basis(pi,t,B)
        if pp is not None:perms[(idx,bi)]=pp
# Build clock matrix unnormalized; using H diag(w) H* with norm factors
# omitted gives scale 1 for I and scale 6 for others. Ray tests ignore scale.
def make_clock(B,parts,lab):
    exps=[0]*6
    for (r,s),j in zip(parts,lab):exps[r]=exps[s]=4*j
    return [[cs(cm(cm(B[c][r],z(exps[c])),cc(B[c][s])) for c in range(6))
             for s in range(6)] for r in range(6)]
def apply(M,v):return tuple(cs(cm(row[j],v[j]) for j in range(6)) for row in M)
def preserving_clock(M,B):
    out=[]
    for v in B:
        w=apply(M,v)
        matches=[j for j,b in enumerate(B) if projectively_equal(w,b)]
        if len(matches)!=1:return False
        out.append(matches[0])
    # other designated bases require exactly two 3-cycles
    return len(set(out))==6 and all(out[c]!=c and out[out[out[c]]]==c for c in range(6))
# For every Kramers idx and fixed basis B, cache all valid clock assignments
# and which OTHER actual bases it permutes by two 3-cycles.
clock_cache={}
for idx,(pi,t,kram) in enumerate(pair):
    if not kram:continue
    for bi,B in enumerate(bases):
        pp=perms.get((idx,bi))
        if pp is None:continue
        parts=pairparts(pp)
        assert len(parts)==3 and all(pp[pp[r]]==r and pp[r]!=r for r in range(6))
        good=[]
        for lab in permutations(range(3)):
            M=make_clock(B,parts,lab)
            # Normalize labels to quotient by global clock cube root phases.
            if lab[0]!=0:continue
            targets={ti for ti,T in enumerate(bases) if ti!=bi and preserving_clock(M,T)}
            good.append((lab,targets))
        clock_cache[(idx,bi)]=good
def clocks_for(family,idx):
    res={}
    for fixed in family:
        good=[lab for lab,targets in clock_cache.get((idx,fixed),[]) if set(family)-{fixed}<=targets]
        if good:res[fixed]=tuple(good)
    return res
def classify(family):
    anti=[idx for idx,(_,_,kram) in enumerate(pair) if all((idx,b) in perms for b in family)]
    kj=[idx for idx in anti if pair[idx][2]]
    clockres={idx:clocks_for(family,idx) for idx in kj}
    # distinct projective clock matrices for each fixed basis (J ignored)
    # compare exact labels in canonical row-pair partition; two J may share partition.
    clockset=set()
    for idx,cs0 in clockres.items():
        for fixed,labels in cs0.items():
            parts=pairparts(perms[idx,fixed])
            for lab in labels:
                ep=[0]*6
                for (r,s),j in zip(parts,lab):ep[r]=ep[s]=j
                ep=tuple((x-ep[0])%3 for x in ep)
                clockset.add((fixed,ep))
    return len(anti),len(kj),tuple(sorted(Counter(f for f,e in clockset).items())),sum(bool(c) for c in clockres.values()),len(clockset)
print("known 48 exact lines,16 six-cliques,orthogonal pairs",sum(map(len,adj))//2)
rows=[]
for bi,q in enumerate(cliques):
    anti,nK,cs,nKC,nC=classify((0,1,bi+2))
    counts=tuple(dict(cs).get(f,0) for f in (0,1,bi+2))
    rows.append((bi,q,anti,nK,counts,nKC,nC,all(V[i] in gauss for i in q)))
for row in rows:print("triple",*row)
dist=Counter((a,k,tuple(sorted(c)),nKC,nC,g) for _,_,a,k,c,nKC,nC,g in rows)
print("triple distribution (anti,Kramers,sorted fixed clocks,K-with-clock,clock count,Gauss)",dict(dist))
qdist=Counter()
for i,j in product(range(16),repeat=2):
    if i>=j:continue
    a,k,cs,nKC,nC=classify((0,1,i+2,j+2))
    qdist[(a,k,nKC,nC)]+=1
print("120 hypothetical completion pairs structural distribution (anti,Kramers,K-with-clock,clock count)",dict(qdist))
print("candidate pairs covered by any common J-clock",sum(v for (a,k,nKC,nC),v in qdist.items() if nC))
