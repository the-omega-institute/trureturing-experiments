from fractions import Fraction as F
from collections import defaultdict, Counter
from itertools import permutations, product
from functools import reduce

def base(k,j):
    # k omitted in actual labels; first vertex common
    return ('b',0,0),('b',j+1,1),('b',j+1,2)
def make(cols,k):
    r=len(cols)
    words=[[(j,1 if n>0 else -1) for j,n in enumerate(a) for _ in range(abs(n))] for a in cols]
    for i,w in enumerate(words):
        if not w:w.extend([(0,1),(0,-1)])
    for j in range(k):
        if not any(z==j for w in words for z,s in w):words[0].extend([(j,1),(j,-1)])
    Fg=[];sgn=[];idx=[];length=[]
    for i,w in enumerate(words):
        assert tuple(sum(s for jj,s in w if jj==j) for j in range(k))==cols[i]
        path=[]
        for j,s in w:
            b,v,z=base(k,j)
            path.extend([b,v,z] if s==1 else [b,z,v])
        L=len(path);length.append(len(w));assert L>=3
        T=[]
        for t,b in enumerate(path):
            a=('a',i,t);aa=('a',i,(t+1)%L);bb=path[(t+1)%L]
            assert b!=bb
            T.extend([((a,aa,bb),-1),((a,bb,b),-1),((('z',i,0),a,aa),1)])
        for tri,sz in T:
            for p in permutations(range(3)):
                a,b,c=(tri[j] for j in p)
                Fg.append((frozenset([a]),frozenset([a,b]),frozenset([a,b,c])))
                sgn.append(sz*(-1)**sum(p[x]>p[y] for x in range(3) for y in range(x+1,3)))
                idx.append(i)
        assert Counter(sgn[j] for j,o in enumerate(idx) if o==i)=={1:27*len(w),-1:27*len(w)}
    assert len(Fg)==len(set(Fg))
    R=defaultdict(list)
    for i,f in enumerate(Fg):
        for j in range(3):R[j,f[:j]+f[j+1:]].append(i)
    # Independent base cycles as actual oriented barycentric edge paths.
    delta={}
    for j in range(k):
        B=base(k,j)
        for a,b in zip(B,B[1:]+B[:1]):
            ed=frozenset([a,b])
            for v,s in [(a,1),(b,-1)]:
                key=(2,(frozenset([v]),ed));assert key not in delta
                delta[key]=(j,s)
    assert len(delta)==6*k and set(delta)<=set(R)
    graph=defaultdict(list)
    for key,ii in R.items():
        if key in delta:
            j,s=delta[key]
            assert tuple(sum(sgn[t] for t in ii if idx[t]==i) for i in range(r))==tuple(s*a[j] for a in cols)
        else:
            assert len(ii)==2
            u,v=ii
            assert idx[u]==idx[v] and sgn[u]==-sgn[v]
            graph[u].append(v);graph[v].append(u)
    for i in range(r):
        root=idx.index(i); seen={root};stack=[root]
        while stack:
            for z in graph[stack.pop()]:
                if z not in seen:seen.add(z);stack.append(z)
        assert seen=={j for j,o in enumerate(idx) if o==i}
    return Fg,sgn,idx,R,delta,length
def margins(R,x):
    return {key:sum(x[i] for i in ii) for key,ii in R.items()}
def multiply(cols,u):
    return tuple(sum(a[j]*t for a,t in zip(cols,u)) for j in range(len(cols[0])))
def grade(h,m):return sum(a*b for a,b in zip(h,m))
def verify(cols,k,h):
    Fg,c,idx,R,delta,length=make(cols,k)
    r=len(cols);z=[0 if s==1 else 2 for s in c];raw=margins(R,z)
    def target(m,H):return {key:H*v+(m[delta[key][0]]*delta[key][1] if key in delta else 0) for key,v in raw.items()}
    def literal(u,H):return [H*a+s*u[i] for a,s,i in zip(z,c,idx)]
    # Build ambient full signed extension for arbitrary grades incl outside span
    # by putting each base-cycle pair row at a chosen triangle anchor.
    anchor=Fg[0][2]; ambient_cells=ambient_checks=0
    for m in product(range(-1,2),repeat=k):
        H=1;full=defaultdict(int)
        for f,v in zip(Fg,z):
            if v:full[f]+=H*v
        for key,(j,s) in delta.items():
            full[key[1]+(anchor,)]+=m[j]*s
        full={f:v for f,v in full.items() if v}
        check=defaultdict(int)
        for f,v in full.items():
            for j in range(3):check[j,f[:j]+f[j+1:]]+=v
        assert {key:v for key,v in check.items() if v}=={key:v for key,v in target(m,H).items() if v}
        ambient_cells+=len(full);ambient_checks+=len(check)
    # Exact all-box finite panels and table margin checks.
    nodes=checks=moves=0;bounded=Counter()
    for H in range(3):
        buckets=defaultdict(list)
        for u in product(range(2*H+1),repeat=r):
            m=multiply(cols,u);x=literal(u,H)
            assert min(x)>=0 and all(isinstance(v,int) for v in x)
            assert margins(R,x)==target(m,H)
            for i in range(r):
                j=next(j for j,o in enumerate(idx) if o==i and c[j]==1)
                assert x[j]==u[i]
            buckets[m].append(u);bounded[H,m]+=1
            nodes+=1;checks+=len(R)
        # independent bounded vector partition dynamic programming
        dp=Counter({(0,)*k:1})
        for a in cols:
            nxt=Counter()
            for m,v in dp.items():
                for q in range(2*H+1):nxt[tuple(b+q*g for b,g in zip(m,a))]+=v
            dp=nxt
        assert dict(dp)=={m:len(U) for m,U in buckets.items()}
        for m,U in buckets.items():
            for u,v in zip(U,U[1:]):
                w=tuple(a-b for a,b in zip(u,v))
                move=[s*w[i] for s,i in zip(c,idx)]
                assert not any(margins(R,move).values())
                assert sum(max(0,q) for q in move)==27*sum(L*abs(v) for L,v in zip(length,w))
                moves+=1
    pointed=0
    if h is not None:
        aw=[grade(h,a) for a in cols];assert min(aw)>=1
        # Positive height removes every upper bound, compare exact DP through grade 8.
        dp=Counter({(0,)*k:1})
        for a,g in zip(cols,aw):
            nxt=Counter()
            for m,v in dp.items():
                for t in range((8-grade(h,m))//g+1):nxt[tuple(b+t*c for b,c in zip(m,a))]+=v
            dp=nxt
        enum=Counter()
        for u in product(*(range(8//g+1) for g in aw)):
            H=grade(h,multiply(cols,u))
            if H<=8:
                m=multiply(cols,u);enum[m]+=1
                assert all(t<=H for t in u)
                if H<=4:
                    x=literal(u,H);assert margins(R,x)==target(m,H) and min(x)>=0
                    checks+=len(R)
        assert enum==dp;pointed=len(dp)
        # actual strict positive interior target and exact rational lattice hole candidate
        u=[F(1,2)]*r;m=multiply(cols,u)
        H=grade(h,m)
        assert min(literal(u,H))>0 and margins(R,literal(u,H))==target(m,H)
    return len(Fg),len(R),sum(map(len,R.values())),ambient_cells,ambient_checks,nodes,checks,moves,pointed
cases=[
 ('nonnegative rank2',[(2,0),(0,2),(3,1),(1,3)],2,(1,1)),
 ('signed pointed',[(1,-1),(1,1),(2,0)],2,(1,0)),
 ('rank deficient signed pointed',[(2,-2,0),(3,-3,0)],3,(1,0,0)),
 ('nonpointed with zero col',[(1,0),(-1,0),(0,1),(0,0)],2,None),
 ('signed arbitrary rank2',[(1,-2),(-2,1),(1,1)],2,None),
 ('zero singleton',[(0,0)],2,None),
 ('singleton signed pointed',[(-1,2)],2,(0,1)),
]
tot=[0]*9
for n,cols,k,h in cases:
    out=verify(cols,k,h);tot=[a+b for a,b in zip(tot,out)];print(n,out)
print('TOTAL flags rows incidences signed ambient cells signed ambient row checks bounded vector substitutions literal margins moves pointed grades',tot)
print('PASS')
