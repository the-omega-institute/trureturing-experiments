"""Exact Q arithmetic proof replay for all square-zero coefficients, all central amplitudes."""
from functools import lru_cache
from itertools import product, permutations
from sympy.polys.matrices import DomainMatrix
from sympy import QQ
from collections import Counter
@lru_cache(None)
def norm(w):
    for i in range(len(w)-1):
        a,b=w[i:i+2]
        if a==b:return {}
        if a>b:
            out={k:-v for k,v in norm(w[:i]+(b,a)+w[i+2:]).items()}
            for t,c in {(1,4):[(1,-4)],(2,3):[(0,-4),(1,4)]}.get((b,a),[]):
                for (m,u),v in norm(w[:i]+w[i+2:]).items():
                    out[m,u+t]=out.get((m,u+t),0)+v*c
            return {k:v for k,v in out.items() if v}
    return {(sum(1<<(a-1) for a in w),0):1}
@lru_cache(None)
def word(m):return tuple(a for a in range(1,5) if m>>(a-1)&1)
def bs(d):
    return sorted([(m,t) for t in range(d//2+1) for m in range(16) if m.bit_count()+2*t<=d],key=lambda v:(v[0].bit_count()+2*v[1],v[1],v[0]))
def mul(a,b):return {(m,t+a[1]+b[1]):c for (m,t),c in norm(word(a[0])+word(b[0])).items()}
def X(d):return (1<<(d-1),0) if d else (0,0)
def prod(a,b):return {k:(-v if b else v) for k,v in mul(X(a),X(-b%5)).items()}
profiles=[(0,)+p for p in permutations(range(1,5))]
def hcomp(a,b):return tuple(a[b[i]] for i in range(5))
def hinv(a):return tuple(a.index(i)for i in range(5))
def dm(rows,n):
    return DomainMatrix({i:{j:QQ(v) for j,v in enumerate(row)if v} for i,row in enumerate(rows) if any(row)},(len(rows),n),QQ)
def checked_null(A):
    N=A.nullspace()
    assert A.matmul(N.transpose()).is_zero_matrix
    assert N.shape[0]==A.shape[1]-A.rank()==N.rank()
    return N
def null(A):return checked_null(A).to_list()
def rbasis(A):
    R,p=A.rref()
    assert len(p)==A.rank()
    return R.to_list()[:len(p)]
B=bs(2);BB=bs(4);D=len(B);DD=len(BB);bi={v:i for i,v in enumerate(B)};bbi={v:i for i,v in enumerate(BB)}
assert D==12 and DD==28 and BB[:D]==B
assert mul(X(1),X(1))=={} and mul(X(2),X(2))=={}
for a,b in product(range(1,5),repeat=2):
    p=Counter(mul(X(a),X(b)));p.update(mul(X(b),X(a)))
    p={k:v for k,v in p.items()if v}
    assert p==({(0,1):-4} if {a,b}=={1,4} else {(0,0):-4,(0,1):4} if {a,b}=={2,3} else {})
W={}
for h in profiles:
    L=[]
    for a,t in product(range(5),repeat=2):
        z=prod(a,h[t])
        if a!=t:
            c=(a+h[a]-h[t])%5
            for k,v in prod(c,h[a]).items():z[k]=z.get(k,0)+v
        elif h==profiles[0]:z[0,0]=z.get((0,0),0)-1
        row=[0]*D
        for k,v in z.items():row[bi[k]]=v
        L.append(row)
    W[h]=null(dm(L,D))
assert sum(map(len,W.values()))==59
print('initial exact sum of allowable profile-functional dimensions',sum(map(len,W.values())),flush=True)
Mu=[[0]*(D*D)for _ in range(DD)]
for i,a in enumerate(B):
    for j,b in enumerate(B):
        for k,c in mul(a,b).items():Mu[bbi[k]][i*D+j]=c
Mu=dm(Mu,D*D)
for roundn,expected in enumerate([23,1,0],1):
    W2={}
    for h in profiles:
        T=[]
        for g in profiles:
            j=hcomp(h,hinv(g))
            assert hcomp(j,g)==h
            for x in W[g]:
                for y in W[j]:T.append([a*b for a in x for b in y])
        N=checked_null(dm(T,D*D))
        WW=[list(w)+[QQ(0)]*(DD-D)for w in W[h]]
        WW.extend([[QQ(int(i==j)) for j in range(DD)]for i in range(D,DD)])
        if N.shape[0]==0:W2[h]=W[h];continue
        # Candidate extension w in WW; product-coefficient functional Mu^*w
        # must annihilate all of T's orthogonal complement.
        WD=dm(WW,DD)
        E=WD.matmul(Mu).matmul(N.transpose()).transpose()
        K=checked_null(E)
        out=K.matmul(WD).to_list()
        W2[h]=rbasis(dm([x[:D]for x in out],D))
    W=W2
    print('round',roundn,'exact sum',sum(map(len,W.values())),'id dimension',len(W[profiles[0]]),flush=True)
    for h in profiles:
        if W[h]:print(' ',''.join(map(str,h)),len(W[h]),flush=True)
    assert sum(map(len,W.values()))==expected
assert not W[profiles[0]]
print('PASS arbitrary-rank, arbitrary-central-amplitude square-zero branch impossible.')
