from collections import defaultdict, Counter
from itertools import permutations
from fractions import Fraction
from math import gcd

# Actual simplicial complex pieces sharing one base circle.
def disk(m,tag):
    T=[]
    for k in range(3*m):
        j=k%3
        a=('a',tag,k); aa=('a',tag,(k+1)%(3*m))
        b=('b',0,j); bb=('b',0,(j+1)%3)
        T.extend([((a,aa,bb),-1),((a,bb,b),-1),((('z',tag,0),a,aa),1)])
    return T
def flags(T):
    F=[]; c=[]
    for tri,sgn in T:
        for p in permutations(range(3)):
            u,v,w=(tri[j] for j in p)
            F.append((frozenset([u]),frozenset([u,v]),frozenset([u,v,w])))
            c.append(sgn*(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)))
    assert len(F)==len(set(F))
    return F,c
def rows(F):
    R=defaultdict(list)
    for i,f in enumerate(F):
        for j in range(3):
            R[j,f[:j]+f[j+1:]].append(i)
    return R
def margins(R,x):
    return {k:sum(x[i] for i in ids) for k,ids in R.items()}
def gcdex(a,b):
    if not b:return a,1,0
    g,x,y=gcdex(b,a%b);return g,y,x-(a//b)*y
def bezout(a):
    d=a[0]; cs=[1]
    for b in a[1:]:
        d,u,v=gcdex(d,b);cs=[u*c for c in cs]+[v]
    assert sum(a*b for a,b in zip(a,cs))==d
    return d,cs
def factorizations(a,m):
    if len(a)==1:
        if m%a[0]==0:yield (m//a[0],)
        return
    for n in range(m//a[0]+1):
        for z in factorizations(a[1:],m-a[0]*n):yield (n,)+z
def denumerants(a,M):
    dp=[1]+[0]*M
    for b in a:
        for m in range(b,M+1):dp[m]+=dp[m-b]
    return dp
def signed_full_extension(b,F):
    # Pair marginals, singleton reductions and signed anchor extension,
    # on the actual full alphabets, NOT just top flags.
    alph=[set(f[j] for f in F) for j in range(3)]
    anchors=[min(s,key=repr) for s in alph]
    single=[defaultdict(int) for j in range(3)]
    checks=0
    masses=[]
    for missing in range(3):
        reduced=[j for j in range(3) if j!=missing]
        for j in reduced:
            tmp=defaultdict(int)
            for (i,ft),v in b.items():
                if i==missing:tmp[ft[reduced.index(j)]]+=v
            tmp={f:v for f,v in tmp.items() if v}
            if single[j]:assert dict(single[j])==tmp
            single[j]=tmp
            checks+=len(tmp)
        masses.append(sum(v for (i,ft),v in b.items() if i==missing))
    assert len(set(masses))==1
    z=defaultdict(int)
    for (i,ft),v in b.items():
        x=list(ft);x.insert(i,anchors[i]);z[tuple(x)]+=v
    for j in range(3):
        for key,v in single[j].items():
            x=anchors[:];x[j]=key;z[tuple(x)]-=v
    z[tuple(anchors)]+=masses[0]
    zz={f:v for f,v in z.items() if v}
    check=defaultdict(int)
    for f,v in zz.items():
        assert isinstance(v,int)
        for j in range(3):
            assert f[j] in alph[j]
            check[j,f[:j]+f[j+1:]]+=v
    assert {k:v for k,v in check.items() if v}=={k:v for k,v in b.items() if v}
    return len(zz),checks,len(check)

def verify(a):
    rr=len(a); F=[]; c=[]; idx=[]; local=[]
    for i,m in enumerate(a):
        f,g=flags(disk(m,i+1));local.append((f,g))
        assert len(f)==54*m and Counter(g)=={1:27*m,-1:27*m}
        F+=f;c+=g;idx += [i]*len(f)
    assert len(F)==len(set(F))
    R=rows(F)
    # Relative top chain elimination: all nonbase rows binary, opposite
    # signs, and each piece's literal dual graph is connected.
    graph=defaultdict(list)
    base={}
    for key,ii in R.items():
        isbase=all(v[0]=='b' for face in key[1] for v in face)
        if isbase:
            coeff=[sum(c[j] for j in ii if idx[j]==i) for i in range(rr)]
            assert all(q%a[i]==0 for i,q in enumerate(coeff))
            assert len(set(q//a[i] for i,q in enumerate(coeff)))==1
            v=coeff[0]//a[0];assert abs(v)==1;base[key]=v
        else:
            assert len(ii)==2
            u,v=ii
            assert idx[u]==idx[v] and c[u]==-c[v]
            graph[u].append(v);graph[v].append(u)
    assert len(base)==6
    seen=set()
    for i in range(rr):
        root=idx.index(i); stack=[root]; ss={root}
        while stack:
            for nxt in graph[stack.pop()]:
                if nxt not in ss:ss.add(nxt);stack.append(nxt)
        assert ss=={j for j,o in enumerate(idx) if o==i}
        assert not (ss&seen);seen|=ss
    assert len(seen)==len(F)
    z=[0 if q==1 else 2 for q in c]
    raw=margins(R,z);b={k:v+base.get(k,0) for k,v in raw.items()}
    assert min(b.values())>0
    x=[q+Fraction(s,rr*a[i]) for q,s,i in zip(z,c,idx)]
    assert min(x)>0 and margins(R,x)==b
    # Delta is itself compatible because it is A(c_i/a_i).
    for i in range(rr):
        ci=[Fraction(s,a[i]) if j==i else 0 for s,j in zip(c,idx)]
        assert margins(R,ci)=={k:base.get(k,0) for k in R}
    ext,overlap,allrows=signed_full_extension(b,F)
    d,coef=bezout(a)
    w=[d*q+s*coef[i] for q,s,i in zip(z,c,idx)]
    assert all(isinstance(v,int) for v in w)
    assert margins(R,w)=={k:d*v for k,v in b.items()}
    # For gcd>1, there is no supported signed integral preimage of b,
    # independently evidenced by all relative rows and Bezout gcd.
    assert gcd(*a)==d
    D=denumerants(a,100)
    pairs=checks=0
    for m in range(101):
        fs=list(factorizations(a,m))
        assert len(fs)==D[m]
        assert bool(fs)==(D[m]>0)
        if m%d:assert not fs
        if m<=36:
            for f in fs:
                y=[m*q+s*f[i] for q,s,i in zip(z,c,idx)]
                assert min(y)>=0 and margins(R,y)=={k:m*v for k,v in b.items()}
                assert [y[idx.index(i)]-m*z[idx.index(i)] for i in range(rr)]==[c[idx.index(i)]*f[i] for i in range(rr)]
                checks+=len(R);pairs+=1
    # actual fibre moves correspond to integer factorizations; mass formula
    moves=0
    for m in range(37):
        fs=list(factorizations(a,m))
        for f,h in zip(fs,fs[1:]):
            v=[a-b for a,b in zip(f,h)]
            move=[s*v[i] for s,i in zip(c,idx)]
            assert not any(margins(R,move).values())
            assert sum(max(0,q) for q in move)==27*sum(n*abs(q) for n,q in zip(a,v))
            moves+=1
    return tuple((len(F),len(R),sum(map(len,R.values())),ext,overlap,allrows,pairs,checks,moves))

cases=[(1,),(2,),(2,3),(3,5,7),(4,6,9),(6,9,20),(4,6),(6,),(2,2,4),(5,8,11),(3,4,5),(7,8,9,10)]
tot=[0]*9
for a in cases:
    out=verify(a)
    print(a,out)
    tot=[x+y for x,y in zip(tot,out)]
print('TOTAL flags rows incidences signed extension cells consistency overlap reconstructed full signed rows literal fibres margin checks moves',tot)
print('PASS',len(cases)*101,'exact scale denumerants')
