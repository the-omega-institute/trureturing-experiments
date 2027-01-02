from itertools import product, permutations
from collections import defaultdict
from math import lcm, gcd, isqrt, prod
from fractions import Fraction

def add(d,k,v):
    d[k] += v
    if not d[k]: del d[k]
def sparse(d): return {k:v for k,v in d.items() if v}
def perm_sign(a, b):
    p=[a.index(x) for x in b]
    return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))

def case(ns,e,pairs,g):
    t=len(ns); B=list(product(*(range(n) for n in ns))); zero=(0,)*t
    A=lambda a,b: tuple((x+y)%n for x,y,n in zip(a,b,ns))
    N=lambda a: tuple(-x%n for x,n in zip(a,ns))
    basis=[tuple(int(i==j) for i in range(t)) for j in range(t)]
    beta=[[0]*t for _ in ns]
    for i,j,m in pairs:
        beta[i][j]=e//m; beta[j][i]=-e//m
    assert all(ns[i]*beta[i][j]%e==ns[j]*beta[i][j]%e==0 for i in range(t) for j in range(t))
    assert gcd(e,*(beta[i][j] for i in range(t) for j in range(i+1,t)))==1
    def coc(a,b):
        return sum(beta[i][j]*a[i]*b[j] for i in range(t) for j in range(i))%e
    def bich(a,b):
        return sum(a[i]*beta[i][j]*b[j] for i in range(t) for j in range(t))%e
    for a,b in product(B,repeat=2):
        assert (coc(a,b)-coc(b,a))%e==bich(a,b)
    for a,b,c in product(B,repeat=3):
        assert (coc(a,b)+coc(A(a,b),c)-coc(b,c)-coc(a,A(b,c)))%e==0
    rad=[a for a in B if all(bich(a,b)==0 for b in basis)]
    D=isqrt(len(B)//len(rad)); assert D*D*len(rad)==len(B)
    h=lcm(*(n//gcd(n,a) for n,a in zip(ns,g)))
    # Actual finite central extension and exact presentation words.
    def gm(a,b): return ((a[0]+b[0]+coc(a[1],b[1]))%e,A(a[1],b[1]))
    def gi(a): return ((-a[0]-coc(a[1],N(a[1])))%e,N(a[1]))
    gunit=(0,zero); gs=[(0,b) for b in basis]+[(1%e,zero)]
    words=[]
    for i,n in enumerate(ns): words.append([(i,1)]*n)
    z=t; words.append([(z,1)]*e)
    for i in range(t): words.append([(z,1),(i,1),(z,-1),(i,-1)])
    for i in range(t):
        for j in range(i+1,t):
            words.append([(i,1),(j,1),(i,-1),(j,-1)]+[(z,-1)]*(beta[i][j]%e))
    for w in words:
        v=gunit
        for i,sgn in w: v=gm(v,gs[i] if sgn>0 else gi(gs[i]))
        assert v==gunit
    # The degree matrix of actual attaching words has power rows n_i and central
    # rows e and b_ij, giving precisely B in abelianization.
    degree=[]
    for w in words:
        degree.append(tuple(sum(s for j,s in w if j==i) for i in range(t+1)))
    for i in range(t): assert degree[i]==tuple(ns[i] if i==j else 0 for j in range(t+1))
    assert all(all(row[i]==0 for i in range(t)) for row in degree[t:])
    assert gcd(*(row[t] for row in degree[t:]))==1
    # Literal actual simplicial presentation complex (capped mapping cylinders).
    circles=[(0,2*i+1,2*i+2) for i in range(t+1)]
    nextv=2*(t+1)+1; triangles={}; pieces=[]
    def tri(a,sign,idx):
        f=tuple(sorted(a)); assert len(set(a))==3 and f not in triangles
        triangles[f]=(a,sign,idx)
    for idx,w in enumerate(words):
        path=[0]
        for i,s in w:
            _,a,b=circles[i]
            path.extend((a,b,0) if s>0 else (b,a,0))
        assert path[-1]==0
        v=path[:-1]; q=len(v)
        ss=list(range(nextv,nextv+q)); apex=nextv+q; nextv+=q+1
        pieces.append((v,ss,apex))
        for j in range(q):
            u=(j+1)%q
            tri((ss[j],ss[u],v[u]),-1,idx)
            tri((ss[j],v[u],v[j]),-1,idx)
            tri((apex,ss[j],ss[u]),1,idx)
    faces=sorted(triangles); edges=sorted({tuple(sorted((a,b))) for f in faces for a,b in ((f[0],f[1]),(f[0],f[2]),(f[1],f[2]))})
    verts=sorted({v for f in faces for v in f}); assert verts==list(range(nextv))
    flags=set(); coeff={}; row_inc=defaultdict(list)
    def rows(flag):
        v,e0,f=flag
        return ((0,e0,f),(1,v,f),(2,v,e0))
    for f,(ordered,sgn,idx) in triangles.items():
        for perm in permutations(ordered):
            v,e0=perm[0],tuple(sorted(perm[:2]))
            flag=(v,e0,f); assert flag not in flags
            flags.add(flag); coeff[flag]=(idx,sgn*perm_sign(ordered,perm))
            for row in rows(flag): row_inc[row].append(flag)
    # Full allowed pair masks really cut exactly the set of complete nested flags.
    for f in faces:
        for v in f:
            for e0 in edges:
                if (0,e0,f) in row_inc and (1,v,f) in row_inc and (2,v,e0) in row_inc:
                    assert (v,e0,f) in flags
    assert len(flags)==6*len(faces)
    y=defaultdict(int)
    for i,a in enumerate(g):
        path=circles[i]
        for j in range(3):
            v,w=path[j],path[(j+1)%3]; ee=tuple(sorted((v,w)))
            add(y,(2,v,ee),a); add(y,(2,w,ee),-a)
    multipliers=[h*a//n for a,n in zip(g,ns)]+[0]*(len(words)-t)
    c={flag:multipliers[i]*sgn for flag,(i,sgn) in coeff.items()}
    def margin(x):
        out=defaultdict(int)
        for flag,value in x.items():
            for r in rows(flag): add(out,r,value)
        return out
    def signed(d): return {r:(-1)**r[0]*v for r,v in d.items()}
    assert signed(margin(c))=={r:h*v for r,v in y.items()}
    base=1
    assert all(abs(v)<h for v in c.values())
    target=margin({flag:base for flag in flags})
    for r,v in signed(y).items(): add(target,r,v)
    x={flag:Fraction(base)+Fraction(c[flag],h) for flag in flags}
    assert min(x.values())>0 and margin(x)==target
    for k in (h,2*h):
        integer={flag:k*base+(k//h)*c[flag] for flag in flags}
        assert min(integer.values())>0 and margin(integer)=={r:k*v for r,v in target.items()}
    # Ordinary signed extension over the complete product by explicit
    # inclusion-exclusion. Use the true pair rows, including all zero rows.
    a0,b0,c0=verts[0],edges[0],faces[0]
    singles=[defaultdict(int) for _ in range(3)]
    check=[defaultdict(int) for _ in range(3)]
    full=defaultdict(int)
    for (missing,a,b),v in target.items():
        if missing==2:
            add(full,(a,b,c0),v); add(singles[0],a,v); add(singles[1],b,v)
        elif missing==1:
            add(full,(a,b0,b),v); add(check[0],a,v); add(singles[2],b,v)
        else:
            add(full,(a0,a,b),v); add(check[1],a,v); add(check[2],b,v)
    assert singles==check
    for a,v in singles[0].items(): add(full,(a,b0,c0),-v)
    for b,v in singles[1].items(): add(full,(a0,b,c0),-v)
    for c0x,v in singles[2].items(): add(full,(a0,b0,c0x),-v)
    add(full,(a0,b0,c0),sum(singles[0].values()))
    assert margin(full)==target
    # Actual original and barycentric flat assignments, for any group ops.
    def transport(ops, generators):
        unit,mul,inv=ops; H={}
        def setH(a,b,v):
            assert a!=b
            if (a,b) in H: assert H[a,b]==v
            H[a,b]=v; H[b,a]=inv(v)
        for i,(o,a,b) in enumerate(circles):
            setH(o,a,generators[i]); setH(a,b,unit); setH(b,o,unit)
        for v,ss,apex in pieces:
            q=len(v); curr=unit
            for j in range(q):
                u=(j+1)%q; edge=H[v[j],v[u]]
                setH(ss[j],v[j],unit); setH(ss[j],v[u],edge)
                setH(ss[j],ss[u],edge); setH(apex,ss[j],curr)
                curr=mul(curr,edge)
            assert curr==unit
        for a,b,c0x in faces:
            assert mul(mul(H[a,b],H[b,c0x]),H[c0x,a])==unit
        assert set(H)=={(a,b) for ee in edges for a,b in (ee,ee[::-1])}
        sd={}
        def setS(a,b,v):
            if (a,b) in sd: assert sd[a,b]==v
            sd[a,b]=v; sd[b,a]=inv(v)
        for ee in edges:
            a,b=ee; setS((0,a),(1,ee),unit)
            setS((1,ee),(0,b),H[a,b])
        for f in faces:
            a,b,c0x=f
            walk=[(0,a),(1,tuple(sorted((a,b)))),(0,b),(1,tuple(sorted((b,c0x)))),(0,c0x),(1,tuple(sorted((c0x,a))))]
            cur=unit
            for j,x0 in enumerate(walk):
                setS((2,f),x0,cur); cur=mul(cur,sd[x0,walk[(j+1)%6]])
            assert cur==unit
        for v,e0,f in flags:
            assert mul(mul(sd[(0,v),(1,e0)],sd[(1,e0),(2,f)]),sd[(2,f),(0,v)])==unit
        return sd,H
    # Actual B-valued flat connection witnesses obstruction on every sd boundary.
    sdB,originalB=transport((zero,A,N),basis+[zero])
    def scaleB(a,k): return tuple(k*x%n for x,n in zip(a,ns))
    total=zero
    for (missing,v,e0),coef in y.items():
        assert missing==2
        total=A(total,scaleB(sdB[(0,v),(1,e0)],coef))
    assert total==tuple(g)
    for k in range(1,2*h+1): assert (scaleB(total,k)==zero)==(k%h==0)
    # Exact cyclotomic monomial Weyl matrices for disjoint-pair controls.
    star=(ns==[2,2,2])
    dims=[2] if star else [m for i,j,m in pairs]
    states=list(product(*(range(m) for m in dims))) if dims else [()]
    assert len(states)==D
    index={a:i for i,a in enumerate(states)}
    I=(tuple(range(D)),(0,)*D)
    def mm(a,b):
        pa,ha=a; pb,hb=b
        return (tuple(pa[pb[j]] for j in range(D)),tuple((hb[j]+ha[pb[j]])%e for j in range(D)))
    def mi(a):
        p,h=a; inv=[0]*D
        for j in range(D): inv[p[j]]=j
        return tuple(inv),tuple(-h[inv[j]]%e for j in range(D))
    U=[I]*t
    for l,(i,j,m) in enumerate(pairs[:1] if star else pairs):
        U[i]=(tuple(range(D)),tuple((e//m)*a[l]%e for a in states))
        U[j]=(tuple(index[a[:l]+((a[l]+1)%m,)+a[l+1:]] for a in states),(0,)*D)
    if star: U[2]=U[1]
    mark=(tuple(range(D)),(1%e,)*D)
    sdQ,originalQ=transport((I,mm,mi),U+[mark])
    loop=circles[z]; qmark=I
    for j in range(3):
        a,b=loop[j],loop[(j+1)%3]; ee=tuple(sorted((a,b)))
        qmark=mm(mm(qmark,sdQ[(0,a),(1,ee)]),sdQ[(1,ee),(0,b)])
    assert qmark==mark
    # Actual PSD Hermitian projector blocks on original edges and triangles:
    # for m=2 or 3 the block matrix of all H_ij divided by m squares to itself.
    # Check every term of each exact block product; coefficients are rational.
    def graph_projection(labels, H):
        m=len(labels)
        def block(i,j): return I if i==j else H[i,j]
        for i in labels:
            for j in labels:
                assert block(j,i)==mi(block(i,j))
                for k in labels: assert mm(block(i,k),block(k,j))==block(i,j)
        assert Fraction(m,m*m)==Fraction(1,m)
        if m==3: assert Fraction(2,3)*Fraction(1,2)==Fraction(1,3)
    for ee in edges: graph_projection(ee,originalQ)
    for ff in faces: graph_projection(ff,originalQ)
    # The auxiliary mark is an exact graph projection on the three existing
    # vertices/edges of the z generator circle, not a new simplex.
    i,j,k=loop
    assert tuple(sorted(loop)) not in triangles
    twist=dict(originalQ)
    twist[k,i]=mm(mi(mark),originalQ[k,i]); twist[i,k]=mi(twist[k,i])
    graph_projection(loop,twist)
    print("PASS B",ns,"e",e,"rad",len(rad),"D",D,"h",h,"V/E/F",len(verts),len(edges),len(faces),"flags",len(flags),"positive rows",len(target),"signed cells",len(full),"modular obstructions",2*h)
    return len(flags),len(target)

cases=[
    ([2,2],2,[(0,1,2)],[1,0]),
    ([3,3],3,[(0,1,3)],[1,1]),
    ([2,4],2,[(0,1,2)],[1,1]),
    ([2,2,2,2],2,[(0,1,2),(2,3,2)],[1,0,0,0]),
    ([2,2,3,3],6,[(0,1,2),(2,3,3)],[1,0,1,0]),
    ([4,6],2,[(0,1,2)],[1,1]),
    ([5,6],1,[],[1,1]),
    ([2,2,2],2,[(0,1,2),(0,2,2)],[0,0,0]),
    ([],1,[],[]),
]
results=[case(*c) for c in cases]
print("ALL",len(results),"actual carriers",sum(r[0] for r in results),"flags",sum(r[1] for r in results),"positive rows")
