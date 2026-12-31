#!/usr/bin/env python3
from itertools import product, combinations
from collections import defaultdict

# Primitive polynomial table, independently test field inverses.
POLY={2:0b111,3:0b1011,4:0b10011,5:0b100101,6:0b1000011,7:0b10000011,8:0b100011011}
def mul(x,y,n):
    a=0
    while y:
        if y&1:a^=x
        y>>=1;x<<=1
        if x>>n:x^=POLY[n]
    return a
def tr(x,n):
    a=0
    for _ in range(n):
        a^=x;x=mul(x,x,n)
    assert a in (0,1)
    return a
def dot(x,y):return (x&y).bit_count()%2
def split(v,n):return v&((1<<n)-1),v>>n
def Q(v,n):
    a,b=split(v,n);return dot(a,b)^(a&1)^(b&1)
def B(v,w,n):
    a,b=split(v,n);c,d=split(w,n);return dot(a,d)^dot(b,c)
def basis(S):
    span={0};gs=[]
    for v in sorted(S):
        if v not in span:
            span|={v^w for w in span};gs.append(v)
    assert span==S
    return gs
def coords(x,y,n):
    return x | (sum(tr(mul(1<<i,y,n),n)<<i for i in range(n))<<n)
def phase(v,n):
    a,b=split(v,n);return (a&b).bit_count()%4
def pm(v,w,n):
    a,b=split(v,n);c,d=split(w,n)
    return (phase(v,n)+phase(w,n)-phase(v^w,n)+2*dot(b,c))%4
# Store coefficients as Gaussian integer pairs (not floats).
def rot(z,k):
    a,b=z
    return [(a,b),(-b,a),(-a,-b),(b,-a)][k%4]
def add(z,w):return z[0]+w[0],z[1]+w[1]
def smul(A,C,n):
    R=defaultdict(lambda:(0,0))
    for v,(a,b) in A.items():
      for w,(c,d) in C.items():
        R[v^w]=add(R[v^w],rot((a*c-b*d,a*d+b*c),pm(v,w,n)))
    return {v:z for v,z in R.items() if z!=(0,0)}
def scale(A,k):return {v:(a*k,b*k) for v,(a,b) in A.items()}
def projector(gs,eps,n):
    A={0:(1,0)}
    for g,e in zip(gs,eps):A=smul(A,{0:(1,0),g:(e,0)},n)
    return A
for n,p in POLY.items():
    D=1<<n;d=D//2
    for x in range(1,D):assert {mul(x,y,n) for y in range(D)}==set(range(D))
    assert len({coords(0,y,n) for y in range(D)})==D
    Ls=[{coords(x,mul(x,c,n),n) for x in range(D)} for c in range(D)]+[{coords(0,y,n) for y in range(D)}]
    us=[];seen=set();seenL=set();gs=[]
    for L in Ls:
        assert len(L)==D and not (seenL&(L-{0}))
        seenL|=L-{0}
        U={v for v in L if Q(v,n)==0}
        assert len(U)==d and not (seen&(U-{0}))
        seen|=U-{0};us.append(U);g=basis(U);gs.append(g)
        assert len(g)==n-1 and all(B(v,w,n)==0 for v,w in combinations(g,2))
    assert seenL==set(range(1,D*D))
    assert seen=={v for v in range(1,D*D) if not Q(v,n)}
    # Nondegenerate cross pairing tested on all basis pairs by binary row-space.
    for g,h in combinations(gs,2):
        rows={sum(B(v,w,n)<<i for i,w in enumerate(h)) for v in g}
        span={0}
        for v in rows:span|={v^w for w in span}
        assert len(span)==d
    count=0
    if n<=4:
        P=[]
        for g in gs:
            group=[projector(g,eps,n) for eps in product((-1,1),repeat=n-1)]
            assert all(A[0]==(1,0) and len(A)==d and all(Q(v,n)==0 and b==0 for v,(a,b) in A.items()) for A in group)
            S=defaultdict(lambda:(0,0))
            for A in group:
                for v,z in A.items():S[v]=add(S[v],z)
            assert {v:z for v,z in S.items() if z!=(0,0)}=={0:(d,0)}
            for i,A in enumerate(group):
                for j,C in enumerate(group):assert smul(A,C,n)==(scale(A,d) if i==j else {})
            P.append(group)
        for group,other in combinations(P,2):
            for A in group:
                for C in other:
                    assert smul(smul(A,C,n),A,n)==scale(A,d)
                    assert smul(smul(C,A,n),C,n)==scale(C,d)
                    count+=2
    print(f'H^{d}: {len(us)} bases, {len(seen)} singular labels, {len(us)*(len(us)-1)//2} perfect pairings, {count} exact bidirectional compression checks',flush=True)
