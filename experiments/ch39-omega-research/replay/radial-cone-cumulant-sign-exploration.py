# Exploration, not a proof: tests on random small graphs whether (-1)^{k-1} Z^k kappa_k >= 0
# coefficientwise, for k = 2..5 terminals (see section 5 of radial-cone-upper-end-inequality-partial.md).
# Subsets are bitmasks over internal vertices. Usage: python3 <this file> [seed]; standard library only.
import itertools, random, sys
def z1(adjE,vs,edges,S):
    """weight 4^comp 2^edges of induced subgraph on vs; 0 if two of S connected"""
    par={v:v for v in vs}
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    m=0
    for (u,v,mu) in edges:
        if u in par and v in par:
            m+=mu; a,b=f(u),f(v)
            if a!=b: par[a]=b
    r=[f(s) for s in S]
    if len(set(r))<len(r): return 0
    return 4**len({f(v) for v in vs})*2**m
def conv(a,b,n):
    N=1<<n; c=[0]*N
    for X in range(N):
        s=0; Y=X
        while True:
            s+=a[Y]*b[X^Y]
            if Y==0: break
            Y=(Y-1)&X
        c[X]=s
    return c
def partitions(lst):
    if not lst: yield []; return
    f=lst[0]
    for r in partitions(lst[1:]):
        for i in range(len(r)): yield r[:i]+[[f]+r[i]]+r[i+1:]
        yield [[f]]+r
from math import factorial
def zkkappa(k,nint,edges):
    """vector over internal subsets of Z^k kappa_k with terminals 0..k-1"""
    N=1<<nint
    ZS={}
    for r in range(k+1):
        for S in itertools.combinations(range(k),r):
            ZS[S]=[z1(None,list(S)+[k+i for i in range(nint) if X>>i&1],edges,S) for X in range(N)]
    tot=[0]*N
    for P in partitions(list(range(k))):
        m=len(P); coef=(-1)**(m-1)*factorial(m-1)
        term=[1]+[0]*(N-1)
        for B in P: term=conv(term,ZS[tuple(sorted(B))],nint)
        for _ in range(k-m): term=conv(term,ZS[()],nint)
        tot=[a+coef*b for a,b in zip(tot,term)]
    return tot
if __name__=='__main__':
    random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    for k in (2,3,4,5):
        mn=None; bad=0; tr=0
        for t in range({2:400,3:400,4:300,5:120}[k]):
            nint=random.randint(1,{2:5,3:4,4:4,5:3}[k]); n=k+nint; p=random.random()
            E=[(u,v,1) for u in range(n) for v in range(u+1,n) if random.random()<p]
            v=[(-1)**(k-1)*x for x in zkkappa(k,nint,E)]; tr+=1
            if min(v)<0:
                bad+=1
                if bad<=3: print('k',k,'NEG',nint,[(a,b) for a,b,_ in E],v)
        print('k',k,'trials',tr,'negative',bad)
