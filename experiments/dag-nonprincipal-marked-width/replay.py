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

checks=0;flagcount=0;ambient=0;repcheck=0
for n in [2,4,6,10]:
    h=5
    T,powers=build(n,h);flagcount+=len(T)
    base=margins(T)
    for g0,g1,gh in product(range(2),range(2),range(h)):
        den=2*h;N={f:den for f in T}
        for x,c,m in [(1,g0,den//2),(n+1,g1,den//2),(2*n+1,gh,den//h)]:
            for f,v in powers[x].items():N[f]+=c*m*v
        assert all(0<v<2*den for v in N.values())
        P=margins(N);assert all(v%den==0 for v in P.values())
        P={k:v//den for k,v in P.items()}
        assert all(v>0 for v in P.values()) and P.keys()==base.keys()
        ambient+=extension(P,T)
        for k in range(1,2*h+1):
            assert all((k*v)%den==0 for v in N.values()) == ((g0*k)%2==0 and (g1*k)%2==0 and (gh*k)%h==0)
            checks+=1
    for k in range(1,n,2):
        Slist=[frozenset(S) for S in combinations(range(n),k)]
        for S in Slist:
            for word,_ in relators(n,h):
                A=S;e=1
                for x in reversed(word):
                    A,d=apply(n,h,x,A);e*=d
                assert A==S and e==1
                repcheck+=1

for n in range(2,201,2):
    C=[comb(n,k) for k in range(1,n,2)]
    assert reduce(gcd,C)==(n&-n)
for p in [3,5,7,11,13,17,19,23,29,31]:
    n=2*p;B=comb(n,p)//2
    assert gcd(B,p)==1
    assert all(comb(n,k)%(2*p)==0 for k in range(1,n,2) if k!=p)
    # Minimum value in residue class r is jB (0 <= j < p).
    apery=sorted(j*B for j in range(p))
    assert len({x%p for x in apery})==p
    c=(p-1)*(B-1)
    assert max(apery)-p==c-1
    def feasible(w):return w>=next(x for x in apery if x%p==w%p)
    assert not feasible(c-1)
    assert all(feasible(c+j) for j in range(p))
print('PASS',checks,'literal scale panels;',flagcount,'literal flags;',ambient,'signed ambient support entries;',repcheck,'signed orbit relators; 100 gcds and 10 exact conductor panels')
