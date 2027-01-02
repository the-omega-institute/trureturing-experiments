from itertools import combinations, permutations, product
from collections import Counter
from math import gcd

def sign(seq):return (-1)**sum(seq[i]>seq[j] for i in range(len(seq)) for j in range(i+1,len(seq)))
def add(C,v,a=1):
    if len(set(v))!=len(v):return
    C[tuple(sorted(v))]+=a*sign(v)
def clean(C):return {k:v for k,v in C.items() if v}
def bd(C):
    B=Counter()
    for s,a in C.items():
        for i in range(len(s)):B[s[:i]+s[i+1:]]+=(-1)**i*a
    return Counter(clean(B))
def mul(C,a):return Counter({k:a*v for k,v in C.items()})
def faces(C,k):return {f for s in C for f in combinations(s,k)}
def sd(C):
    D=Counter()
    for s,c in C.items():
        for p in permutations(s):
            f=tuple(tuple(sorted(p[:i+1])) for i in range(len(p)))
            D[f]+=sign(p)*c
    return Counter(clean(D))
def moore(h):
    C=Counter(); B=Counter(); A={}; n=3*h
    def put(u,v,x):
        if (u,v) in A:assert (A[u,v]-x)%h==0
        A[u,v]=x%h;A[v,u]=-x%h
    for j in range(3):add(B,(j,(j+1)%3));put(j,(j+1)%3,int(j==0))
    apex=3+n;pre=0
    for j in range(n):
        b=j%3;c=(j+1)%3
        u=3+j;v=3+(j+1)%n;x=A[b,c]
        add(C,(u,v,c),-1);add(C,(u,c,b),-1);add(C,(apex,u,v),1)
        put(u,b,0);put(u,c,x);put(u,v,x);put(apex,u,pre);pre=(pre+x)%h
    assert pre==0 and bd(C)==mul(B,h)
    for u,v,w in C:assert (A[u,v]+A[v,w]-A[u,w])%h==0
    return C,B,A,apex+1
def circle(h):
    C=Counter();A={}
    for j in range(3):
        u=j;v=(j+1)%3;add(C,(u,v));A[u,v]=int(j==0);A[v,u]=-int(j==0)%h
    return C,A

# Oriented staircase product chains of sorted simplex factors. Disjoint interiors.
def cart(C,D,dimB):
    E=Counter()
    for u,a in C.items():
      for v,b in D.items():
        m,n=len(u)-1,len(v)-1
        for L in combinations(range(m+n),m):
            L=set(L);i=j=0;path=[u[i]*dimB+v[j]]
            for k in range(m+n):
                if k in L:i+=1
                else:j+=1
                path.append(u[i]*dimB+v[j])
            inversions=sum(k-i for i,k in enumerate(sorted(L)))
            add(E,path,a*b*(-1)**inversions)
    return Counter(clean(E))
def pointjoin(C,p,q):
    E=Counter()
    for s,a in C.items():add(E,s+(p,),a);add(E,s+(q,),-a)
    return Counter(clean(E))
def wedge(G,top,offset):
    # identify vertex numbered 0; all remaining labels fresh (positive).
    V={v for s in top for v in s};mp={0:0}
    for v in sorted(V-{0}):mp[v]=offset;offset+=1
    for s,a in top.items():add(G,tuple(mp[v] for v in s),a)
    return offset

def good(h):
    C,B,A,n=moore(h);Z,D=circle(h)
    top=cart(C,Z,3);y=cart(B,Z,3)
    def a(u,v):
        x=u//3;z=v//3
        return 0 if x==z else A[x,z]
    def b(u,v):
        x=u%3;z=v%3
        return 0 if x==z else D[x,z]
    tau=lambda f: a(f[0],f[1])*b(f[1],f[2])%h
    return top,y,top,tau,a,b
def bad(h):
    C,B,A,n=moore(h);Z,D=circle(h)
    top=pointjoin(C,n,n+1);y=pointjoin(B,n,n+1);G=Counter(top)
    offset=wedge(G,cart(C,Counter({(0,1):1}),2),n+2)
    wedge(G,cart(Z,Counter({(0,1,2):1}),3),offset)
    def tau(f):
        return A[f[0],f[1]]%h if f[2]==n and f[1]<n else 0
    return top,y,G,tau,None,None

def last(f):return f[-1]
def phi(f,t):
    g=tuple(last(u) for u in f)
    if len(set(g))<len(g):return 0
    assert g==tuple(sorted(g))
    return t(g)
def margins(T):
    M=Counter()
    for f,c in T.items():
        for i in range(4):M[i,f[:i]+f[i+1:]]+=c
    return Counter(clean(M))
def ambient(P,F):
    anchors=F
    allidx=set(range(4));subsets={}
    for k in range(4):
        for S in combinations(range(4),k):
            miss=min(allidx-set(S));J=[i for i in range(4) if i!=miss];loc=[J.index(i) for i in S];M=Counter()
            for (j,key),v in P.items():
                if j==miss:M[tuple(key[i] for i in loc)]+=v
            subsets[S]=M
    U=Counter()
    for S,M in subsets.items():
        for key,v in M.items():
            K=list(anchors)
            for i,w in zip(S,key):K[i]=w
            U[tuple(K)]+=(-1)**(5-len(S))*v
    assert margins(U)==P
    return len(clean(U))

def check(h,get):
    C,y,T,tau,a,b=get(h)
    assert bd(C)==mul(y,h) and not bd(y)
    # Local triangular phase and tetrahedron cocycle on original and every subdivided simplex.
    for f in faces(T,4):
        assert sum((-1)**i*tau(f[:i]+f[i+1:]) for i in range(4))%h==0
    assert sum(v*tau(f) for f,v in y.items())%h==1
    U=sd(T);c=sd(C);Y=sd(y)
    assert bd(c)==mul(Y,h) and all(abs(x)==1 for x in c.values()) and set(c)<=set(U)
    F=faces(U,3)
    def t(f):return phi(f,tau)
    assert sum(v*t(f) for f,v in Y.items())%h==1
    for f in U:
        assert sum((-1)**i*t(f[:i]+f[i+1:]) for i in range(4))%h==0
    scal=0;signs=0;hol=0
    for k in range(h):
        N={f:h+k*c.get(f,0) for f in U}
        assert all(0<v<2*h for v in N.values())
        P=margins(N);assert all(v%h==0 for v in P.values())
        P=Counter({f:v//h for f,v in P.items()});assert all(v>0 for v in P.values())
        signs+=ambient(P,next(iter(U)))
        d=h//gcd(h,k)
        for scale in range(1,2*h+1):
            assert all(scale*v%h==0 for v in N.values())==(scale%d==0);scal+=1
        if a is not None:
            # actual group of monomial matrices omega^(c) Z^b X^a, omega primitive d-th root
            # omega = exp(2pi i k/h), so use same primitive phase after reduction.
            def mult(u,v):
                x,y,z=u;X,Y,Z=v
                return ((x+X)%d,(y+Y)%d,(z+Z+x*Y)%d)
            def inv(u):
                x,y,z=u
                return (-x%d,-y%d,(x*y-z)%d)
            def edge(f,g):
                x=last(f);y=last(g)
                return (a(x,y)%d,b(x,y)%d,0)
            for f in F:
                u,v,w=f;L=mult(mult(edge(u,v),edge(v,w)),inv(edge(u,w)))
                assert L==(0,0,t(f)%d)
                hol+=1
        # exact phase order on generator y
        assert [r for r in range(1,2*h+1) if (r*k)%h==0]==[r for r in range(1,2*h+1) if r%d==0]
    return len(U),len(F),scal,signs,hol
tot=[0]*5
for h in [2,3,4,5]:
    for K in [good,bad]:
        out=check(h,K);tot=[x+y for x,y in zip(tot,out)]
print('PASS actual flags / triangles / scalar panels / signed ambient entries / Weyl face equations',tot)
