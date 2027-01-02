from collections import defaultdict, Counter
from fractions import Fraction as Q
from math import gcd, lcm
def sphere(F):
    if F==4:return [(0,2,1),(0,1,3),(1,2,3),(2,0,3)]
    m=F//2
    return [(m,i,(i+1)%m) for i in range(m)]+[(m+1,(i+1)%m,i) for i in range(m)]
def evaluate(coeff,x):
    y=0
    for c in reversed(coeff):y=y*x+c
    return y
def panel(F):
    faces=sphere(F);assert len(faces)==F
    V=sorted({v for face in faces for v in face})
    flags={}
    rows=defaultdict(list)
    for f,vs in enumerate(faces):
        for j in range(3):
            v,w=vs[j],vs[(j+1)%3]
            e=tuple(sorted((v,w)))
            for u,s in [(v,1),(w,-1)]:
                h=(u,e,f);flags[h]=s
                for tag,key in [(0,(u,e)),(1,(u,f)),(2,(e,f))]:rows[tag,key].append(h)
    E=sorted({h[1] for h in flags})
    assert len(flags)==6*F and len(rows)==9*F and len(E)==3*F//2
    assert Counter(flags.values())=={1:3*F,-1:3*F}
    for hs in rows.values():assert len(hs)==2 and sum(flags[h] for h in hs)==0
    # Actual full complete ambient mask from literal pair rows, not an abstract signed system.
    support={(v,e,f) for v in V for e in E if (0,(v,e)) in rows
             for f in range(F) if (1,(v,f)) in rows and (2,(e,f)) in rows}
    assert support==set(flags)
    adj=defaultdict(set)
    for a,b in rows.values():adj[a].add(b);adj[b].add(a)
    seen={next(iter(flags))};todo=list(seen)
    while todo:
        for h in adj[todo.pop()]:
            if h not in seen:seen.add(h);todo.append(h)
    assert seen==set(flags) and all(len(g)==3 for g in adj.values())
    special=next(h for h,s in flags.items() if s==-1)
    baseline={h:(3 if h==special else 1) for h in flags}
    target={r:sum(baseline[h] for h in hs) for r,hs in rows.items()}
    N=3*F;M=2*N+2
    assert Counter(target.values())=={2:9*F-3,4:3}
    assert sum(baseline.values())==M
    for a in [Q(0),Q(1,2),Q(1),Q(6,5),Q(4,3),Q(3,2),Q(2)]:
        b=2-a;t=a-1
        x={h:baseline[h]+s*t for h,s in flags.items()}
        assert min(x.values())>=0 and sum(x.values())==M
        assert all(sum(x[h] for h in hs)==target[r] for r,hs in rows.items())
        for e in E:
            ef=sorted({h[2] for h in flags if h[1]==e});assert len(ef)==2
            m=[[x[v,e,f] for f in ef] for v in e]
            det=m[0][0]*m[1][1]-m[0][1]*m[1][0]
            assert abs(det)==abs(6*a-8 if e==special[1] else 4*a-4)
            S=sum(map(sum,m));assert S==(6 if e==special[1] else 4)
            for i in range(2):
                for j in range(2):
                    assert abs(m[i][j]*S-sum(m[i])*sum(m[k][j] for k in range(2)))==abs(det)
        assert max(abs(4*a-4),abs(6*a-8))>=Q(4,5)
    # Polynomial factorization (X-1)(2 + X + ... + X^(N-1)) = X^N+X-2.
    p=[2]+[1]*(N-1)
    f=[0]*(N+1)
    for j,c in enumerate(p):f[j]-=c;f[j+1]+=c
    assert f==[-2,1]+[0]*(N-2)+[1]
    assert evaluate(p,1)==N+1 and evaluate(f,-1)==-2
    for y in [Q(1,2),Q(1),Q(5,4),Q(2)]:
        a=2*y/(1+y);b=2/(1+y)
        assert a+b==2
        # Exact stationarity numerator, no logarithm approximation.
        assert (a**N-b**(N-1)*(b+2))*(1+y)**N/2**N==y**N-y-2
        assert y**N-y-2==evaluate(f,-y)==(-y-1)*evaluate(p,-y)
    # Exceptional unnormalized MI product at a=b=1.
    mat=[[1,1],[3,1]];R=[sum(row) for row in mat];C=[sum(mat[i][j] for i in range(2)) for j in range(2)]
    prod=Q(1)
    for i in range(2):
        for j in range(2):prod*=Q(6*mat[i][j],R[i]*C[j])**mat[i][j]
    assert prod==Q(3**9,2**14)>1
    print("F",F,"flags",len(flags),"rows",len(rows),"degree",N-1)
for F in [4,6,8,10,12,16,24,32,64,128,256]:panel(F)
# Independent exact finite-field factor-degree controls for prime degree cases.
# If one good prime has irreducible reduction, transitive group; if a second good
# prime has precisely one even factor degree=2 and all others odd, Frobenius
# yields transposition by an odd power. A transitive prime-degree group is
# primitive, and a primitive group containing a transposition is symmetric.
def trim(a,p):
    a=[v%p for v in a]
    while a and a[-1]==0:a.pop()
    return a
def sub(a,b,p):
    return trim([(a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0)
                 for i in range(max(len(a),len(b)))],p)
def rem(a,b,p):
    a=trim(a,p);b=trim(b,p);assert b
    inv=pow(b[-1],-1,p)
    while len(a)>=len(b):
        c=a[-1]*inv%p;k=len(a)-len(b)
        for j,v in enumerate(b):a[k+j]=(a[k+j]-c*v)%p
        while a and a[-1]==0:a.pop()
    return a
def monic(a,p):
    return trim([v*pow(a[-1],-1,p) for v in a],p) if a else []
def pgcd(a,b,p):
    while b:a,b=b,rem(a,b,p)
    return monic(a,p)
def mulmod(a,b,f,p):
    if not a or not b:return []
    c=[0]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b):c[i+j]=(c[i+j]+v*w)%p
    return rem(c,f,p)
def power(a,k,f,p):
    b=[1]
    while k:
        if k&1:b=mulmod(b,a,f,p)
        a=mulmod(a,a,f,p);k//=2
    return b
def degrees(f,p):
    f=trim(f,p);d=len(f)-1
    if pgcd(f,trim([j*f[j] for j in range(1,d+1)],p),p)!=[1]:return None
    x=[0,1];q=x;count={};out=[]
    for k in range(1,d+1):
        q=power(q,p,f,p)
        u=len(pgcd(f,sub(q,x,p),p))-1
        u-=sum(j*count[j] for j in range(1,k) if k%j==0)
        assert u>=0 and u%k==0
        count[k]=u//k;out += [k]*count[k]
        if sum(out)==d:break
    assert sum(out)==d
    return out
def primes(n):
    return [p for p in range(2,n) if all(p%j for j in range(2,int(p**.5)+1))]
for d in [11,17,23]:
    f=[2]+[1]*d
    ir=None;tr=None
    for p in primes(2000):
        ds=degrees(f,p)
        if ds==[d] and ir is None:ir=(p,ds)
        if ds is not None and ds.count(2)==1 and all(j%2==1 or j==2 for j in ds) and tr is None:tr=(p,ds)
        if ir is not None and tr is not None:break
    assert ir is not None and tr is not None,(d,ir,tr)
    k=lcm(*(j for j in tr[1] if j!=2))
    assert k%2==1
    print("independent symmetric Galois certificate",d,"irreducible",ir,"transposition",tr)
print("PASS actual bounded-alphabet sphere, complete row mask, exact stationarity and conditional determinants, exact limiting log product, independent modular controls for d=11,17,23.")
