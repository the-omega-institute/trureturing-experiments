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
from itertools import combinations
def gate_columns(n,sets):
    e=lambda j:tuple(int(l==j) for l in range(2*n))
    cols=[tuple(int(j in S) if j<n else 0 for j in range(2*n)) for S in sets]
    for j in range(n):
        E,G=e(j),e(n+j)
        cols.extend([G,tuple(a+2*b for a,b in zip(E,G)),tuple(4*a+2*b for a,b in zip(E,G)),tuple(-4*a+2*b for a,b in zip(E,G))])
    return cols
def verify_hard(n,sets):
    t=len(sets);k=2*n;cols=gate_columns(n,sets);r=len(cols)
    assert all(len(S)==3 and len(set(S))==3 and min(S)>=0 and max(S)<n for S in sets)
    d=[sum(j in S for S in sets) for j in range(n)]
    h=(1,)*n+(3,)*n
    assert min(grade(h,a) for a in cols)>0
    m=(1,)*k;H=1
    # Strict real certificate at every grade coordinate, independent of solution.
    ep=F(1,4*(t+1));u=[ep]*t;sg=[]
    for j in range(n):
        res=1-d[j]*ep
        a=c=F(1,16);b=(res+3*a)/4
        g=1-2*(a+b+c)
        u.extend([g,a,b,c])
        sg.extend([-1,1,0,0])
        assert F(3,4)<res<=1 and min(g,a,b,c)>0 and max(g,a,b,c)<1
        # integer gate tuple exhaustive, irrespective of primary exact-cover.
        valid=[p for p in product(range(3),repeat=4) if p[0]+2*sum(p[1:])==1]
        assert valid==[(1,0,0,0)]
    assert multiply(cols,u)==m and all(0<x<1 for x in u)
    signed=[0]*t+sg;assert multiply(cols,signed)==m
    # Signed pivot inversion: 2n unit grades obtained from unit gate columns
    # and elementary difference of e+2g and twice g.
    for j in range(n):
        V=[0]*r;V[t+4*j]=1;assert multiply(cols,V)==tuple(int(i==n+j) for i in range(k))
        V[t+4*j]=-2;V[t+4*j+1]=1
        assert multiply(cols,V)==tuple(int(i==j) for i in range(k))
    # Actual presentation relator words: after g_j, a_j g_j^2, eliminate
    # all the remaining word's letters. This checks the group-killing pivots.
    words=[tuple((j,1 if a>0 else -1) for j,a in enumerate(col) for _ in range(abs(a))) for col in cols]
    for j in range(n):
        assert words[t+4*j]==((n+j,1),)
        assert words[t+4*j+1]==((j,1),(n+j,1),(n+j,1))
    assert max(map(len,words))<=6
    Fg,c,idx,R,delta,L=make(cols,k)
    assert len(Fg)==54*(3*t+16*n)
    assert len(Fg)==len(c)==len(idx) and max(map(len,R.values()))<=max(max(d)+9,7)
    vertices={next(iter(f[0])) for f in Fg}
    edges={f[1] for f in Fg};triangles={f[2] for f in Fg}
    # Exact Euler and connectedness of actual original simplicial complex.
    assert len(vertices)-len(edges)+len(triangles)==1+t+2*n
    dg=defaultdict(set)
    for ed in edges:
        a,b=ed;dg[a].add(b);dg[b].add(a)
    root=next(iter(vertices));seen={root};stack=[root]
    while stack:
        for w in dg[stack.pop()]:
            if w not in seen:seen.add(w);stack.append(w)
    assert seen==vertices
    assert all(len(f)==3 and all(f[i] < f[i+1] for i in range(2)) for f in Fg)
    # Literal target and reconstruct using direct full-cell marginals, with
    # omitted cells/pairs defined as zero; compare every nonzero actual row.
    z=[0 if s==1 else 2 for s in c]
    tar={key:v+(delta[key][1] if key in delta else 0) for key,v in margins(R,z).items()}
    def actual(u):
        W={f:b+s*u[i] for f,b,s,i in zip(Fg,z,c,idx)}
        out=defaultdict(F)
        for cell,v in W.items():
            for j in range(3):out[j,cell[:j]+cell[j+1:]]+=v
        assert dict(out)==tar
        return W
    W=actual(u)
    assert min(W.values())>0 and max(W.values())<2 and all(v>0 for v in tar.values())
    assert all(isinstance(v,int) for v in tar.values()) and max(tar.values())<2*max(map(len,R.values()))
    for key,b in tar.items():
        if key not in delta:assert b==2
        else:
            j,ori=delta[key]
            expected=(9 if ori==1 else 2*d[j]+9) if j<n else (1 if ori==1 else 13)
            assert b==expected
    if max(d)<=3:assert set(tar.values())<={1,2,9,11,13,15}
    Ws=actual(signed);assert any(x<0 for x in Ws.values())
    # Exact subset enumeration, independent arithmetic enumeration over
    # 0,1,2 primary coefficients with all four gate values independently
    # exhausted above; corresponding full integer tables compared literally.
    covers=[x for x in product(range(2),repeat=t)
            if all(sum(b for b,S in zip(x,sets) if j in S)==1 for j in range(n))]
    allowed=[x for x in product(range(3),repeat=t)
             if multiply(cols,list(x)+[q for _ in range(n) for q in (1,0,0,0)])==m]
    assert covers==allowed
    for x in allowed:
        U=list(x)+[q for _ in range(n) for q in (1,0,0,0)]
        Wi=actual(U);assert min(Wi.values())>=0 and max(Wi.values())<=2
    # All omitted rows/cells provably zero by complete-grid convention and
    # forbidden nested-pair mask. The counts account for these without
    # allocating the cubic ambient table.
    V,E,T=len(vertices),len(edges),len(triangles)
    full_rows=V*E+V*T+E*T
    return (len(Fg),len(R),sum(map(len,R.values())),full_rows,full_rows-len(R),
            V*E*T-len(Fg),len(allowed),max(tar.values()),t+2*n,3**t,2**t, len(allowed)*len(R))
cases=[
 ('single yes',3,[(0,1,2)]),
 ('same-size yes',6,[(0,1,2),(3,4,5),(0,3,4),(1,2,5)]),
 ('same-size no',6,[(0,1,2),(0,3,4),(1,3,5),(2,4,5)]),
 ('isolated no',6,[(0,1,2),(0,1,3)]),
 ('empty no',3,[]),
 ('unbounded occurrence yes',6,[(0,1,2),(3,4,5),(0,1,3),(0,1,4),(0,1,5)]),
 ('regular yes',6,[(0,1,2),(0,1,3),(0,1,4),(2,3,5),(2,4,5),(3,4,5)]),
 ('regular no',6,[(0,1,2),(0,1,3),(0,4,5),(1,4,5),(2,3,4),(2,3,5)]),
 ('three-disjoint yes',9,[(0,1,2),(3,4,5),(6,7,8)]),
]
out={}
for label,n,sets in cases:
    a=verify_hard(n,sets);out[label]=a;print(label,a,flush=True)
assert out['same-size yes'][8]==out['same-size no'][8]==16
assert out['same-size yes'][6]==2 and out['same-size no'][6]==0
assert out['regular yes'][8]==out['regular no'][8]==18
assert out['regular yes'][6]==3 and out['regular no'][6]==0
assert out['regular yes'][:6]==out['regular no'][:6]
assert out['single yes'][6]==1 and out['empty no'][6]==0
print('TOTAL literal flags rows incidences complete pair rows omitted zero rows omitted cells exact covers maxrow summed(not maximum) wedge rank primary box brute subsets integer margin checks',
    tuple(map(sum,zip(*out.values()))))
print('PASS')
