from itertools import combinations, permutations, product
from collections import Counter
from math import comb, gcd
from functools import reduce

def relators(n,h):
    # 1..n signs; n+1..2n-1 adjacent transpositions; 2n=z; 2n+1=t
    z,t=2*n,2*n+1
    a=list(range(1,n+1));s=list(range(n+1,2*n))
    out=[([x,x],x) for x in a+s]+[([z,z],None),([t]*h,t)]
    def comm(x,y):return [x,y,-x,-y]
    out += [(comm(x,y),None) for x,y in combinations(a,2)]
    out += [(comm(x,y),None) for x,y in combinations(s,2) if y-x>1]
    out += [([x,x+1]*3,None) for x in s[:-1]]
    for i,x in enumerate(s):
        for j,y in enumerate(a):
            y2=a[i+1] if j==i else a[i] if j==i+1 else y
            out.append(([x,y,-x,-y2],None))
    out += [([z]+[-x for x in a[::-1]],None)]
    out += [(comm(t,x),None) for x in a+s+[z]]
    return out
def chain(w):
    path=[]
    for x in w:
        u,v=2*abs(x)-1,2*abs(x)
        path.extend([0,u,v] if x>0 else [0,v,u])
    return path
def sign(p):
    return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def flags(tri):
    for p in permutations(range(3)):
        a,b,c=[tri[j] for j in p]
        yield (a,tuple(sorted((a,b))),tuple(sorted(tri))),sign(p)
def rows(f):
    return [(0,f[0],f[1]),(1,f[0],f[2]),(2,f[1],f[2])]
def margins(T):
    C=Counter()
    for f,v in T.items():
        for r in rows(f):C[r]+=v
    return C
def clean(C):return {k:v for k,v in C.items() if v}
def build(n,h):
    T={};powers={};vnext=4*n+3
    for word,x in relators(n,h):
        path=chain(word);L=len(path);src=list(range(vnext,vnext+L));ap=vnext+L;vnext=ap+1
        C={}
        for j in range(L):
            j1=(j+1)%L
            for tri,coef in [((src[j],src[j1],path[j1]),-1),((src[j],path[j1],path[j]),-1),((ap,src[j],src[j1]),1)]:
                for f,e in flags(tri):
                    assert f not in T
                    T[f]=1;C[f]=coef*e
        M=margins(C);expected=Counter()
        for i,u in enumerate(path):
            v=path[(i+1)%L];ed=tuple(sorted((u,v)))
            expected[(0,u,ed)]+=1;expected[(0,v,ed)]-=1
        assert clean(M)==clean(expected)
        if x is not None:powers[x]=C
    return T,powers
def extension(P,T):
    a0,b0,c0=next(iter(T))
    # Independently compare all one-color sums.
    P01={ (u,v):m for (j,u,v),m in P.items() if j==0}
    P02={ (u,v):m for (j,u,v),m in P.items() if j==1}
    P12={ (u,v):m for (j,u,v),m in P.items() if j==2}
    def single(A,j):
        c=Counter()
        for key,m in A.items():c[key[j]]+=m
        return clean(c)
    s0,s1,s2=single(P01,0),single(P01,1),single(P02,1)
    assert s0==single(P02,0) and s1==single(P12,0) and s2==single(P12,1)
    U=Counter()
    for (a,b),m in P01.items():U[a,b,c0]+=m
    for (a,c),m in P02.items():U[a,b0,c]+=m
    for (b,c),m in P12.items():U[a0,b,c]+=m
    for a,m in s0.items():U[a,b0,c0]-=m
    for b,m in s1.items():U[a0,b,c0]-=m
    for c,m in s2.items():U[a0,b0,c]-=m
    U[a0,b0,c0]+=sum(s0.values())
    assert clean(margins(U))==clean(P)
    return len(U)
def apply(n,h,x,S):
    i=abs(x)
    if i<=n:return S, -1 if i-1 in S else 1
    if i<2*n:
        a=i-n-1;b=a+1
        return frozenset(b if k==a else a if k==b else k for k in S),1
    return S,-1 if i==2*n else 1

# Same four-sheet cover of the literal presentation K, not a second unrelated complex.
def increment(n,u,v):
    lo,hi=sorted((u,v))
    if lo!=0 or hi%2!=1:return 0
    x=(hi+1)//2
    return 1 if x<=n else 2 if x<2*n else 0
def cover(n,m):
    T={};powers={};vnext=4*n+3
    for word,x in relators(n,m):
        path=chain(word);L=len(path);src=list(range(vnext,vnext+L));ap=vnext+L;vnext=ap+1
        for sheet in range(4):
            sh=sheet;path2=[]
            for j,u in enumerate(path):
                path2.append(4*u+sh);sh^=increment(n,u,path[(j+1)%L])
            assert sh==sheet
            src2=[4*u+sheet for u in src];ap2=4*ap+sheet;C={}
            for j in range(L):
                j1=(j+1)%L
                for tri,coef in [((src2[j],src2[j1],path2[j1]),-1),((src2[j],path2[j1],path2[j]),-1),((ap2,src2[j],src2[j1]),1)]:
                    for f,e in flags(tri):
                        assert f not in T
                        T[f]=1;C[f]=coef*e
            expected=Counter()
            for j,u in enumerate(path2):
                v=path2[(j+1)%L];ed=tuple(sorted((u,v)))
                expected[(0,u,ed)]+=1;expected[(0,v,ed)]-=1
            assert clean(margins(C))==clean(expected)
            if x==2*n+1 and sheet==0:powers[x]=C
    return T,powers
def project(f):
    a,b,c=f
    return a//4,tuple(v//4 for v in b),tuple(v//4 for v in c)
def all_simplices(T):
    simplices=set()
    for _,_,tri in T:
        for k in [1,2,3]:simplices.update(combinations(tri,k))
    return simplices
def count_cover(T,U):
    A=all_simplices(T);B=all_simplices(U)
    S=Counter(tuple(x//4 for x in t) for t in B)
    assert set(S)==A and all(c==4 for c in S.values())
    # For every original simplex, exactly one lift through each lift of each vertex.
    S2=Counter((tuple(x//4 for x in t),v) for t in B for v in t)
    assert len(S2)==sum(4*len(t) for t in A) and all(c==1 for c in S2.values())
    assert Counter(project(f) for f in U)==Counter({f:4 for f in T})
    return len(B),len(S2)
def canon(mask,full):return min(mask,full^mask)
def permute(mask,perm):
    return sum(((mask>>i)&1)<<j for i,j in enumerate(perm))
def parity(x):return x.bit_count()&1
def rotations(n):
    for a,b,c in combinations(range(n),3):
        perm=list(range(n));perm[a]=b;perm[b]=c;perm[c]=a;yield perm
scount=0;starlifts=0;ambient=0;scales=0;rel=0;orc=0
for n in [6,8,10]:
    for m in [1,3]:
        T,_=build(n,m);U,powers=cover(n,m)
        b,s=count_cover(T,U);scount+=b;starlifts+=s
        old=margins(U)
        for g in range(m):
            N={f:m for f in U}
            for f,e in powers[2*n+1].items():N[f]+=g*e
            assert all(0<v<2*m for v in N.values())
            P=margins(N);assert all(v%m==0 for v in P.values())
            P={k:v//m for k,v in P.items()}
            assert all(v>0 for v in P.values()) and P.keys()==old.keys()
            ambient+=extension(P,U)
            for k in range(1,2*m+1):
                assert all(k*v%m==0 for v in N.values())==(k*g%m==0);scales+=1
    full=(1<<n)-1
    X={canon(x,full) for x in range(1<<n) if parity(x)}
    # Odd characters on even sign subspace, complement identification, no fixed complement.
    signs=[(1<<i)|(1<<j) for i,j in combinations(range(n),2)]
    P=list(rotations(n))
    seen=set();sizes=[]
    for x in sorted(X):
        if x in seen:continue
        new={x};queue=[x]
        for a in queue:
            for perm in P:
                y=canon(permute(a,perm),full)
                assert y in X
                if y not in new:new.add(y);queue.append(y)
        seen|=new;sizes.append(len(new));orc+=len(new)
    expected=[comb(n,k)//(2 if k==n//2 else 1) for k in range(1,n//2+1,2)]
    assert sorted(sizes)==sorted(expected)
    for a in X:
        for z in signs:
            assert parity(a&z)==parity((full^a)&z)
            for perm in P:
                b=canon(permute(a,perm),full)
                assert parity(a&z)==parity(b&permute(z,perm))
                rel+=1
        assert parity(a&full)==1
for p in [3,5,7,11,13,17,19,23,29,31]:
    C=comb(2*p,p);assert C%4==0 and C%p==2;A=C//4;B=C//2
    assert gcd(A,p)==gcd(B,p)==1
    c=(p-1)*(A-1)
    def feasible(x,b):return x>=next(j*b for j in range(p) if j*b%p==x%p)
    assert not feasible(c-1,A) and all(feasible(c+j,A) for j in range(p))
    assert feasible(A,A) and not feasible(A,B) and feasible(2*A,B)
    assert all(comb(2*p,k)%(2*p)==0 for k in range(1,p,2))
print('PASS',scount,'actual lifted simplices;',starlifts,'unique vertex/simplex lifts;',ambient,'signed ambient entries;',scales,'scale panels;',orc,'odd character orbit entries;',rel,'sign-equivariance checks; 10 conductor/strictness panels')
