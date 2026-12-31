#!/usr/bin/env python3
"""Exact replay: no search, no floating point, no external dependencies."""
I=((1,0),(0,1),(-1,0),(0,-1))
def phase(x):return (x.bit_count()-1)%4 if x else 0
def gaussmul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def conj(a):return (a[0],-a[1])
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def sub(a,b):return (a[0]-b[0],a[1]-b[1])
def support(n):
    if n==5:return {1,7,8,10,11,16,17,23,24,26,27}
    m=n-1
    v=sum(1<<j for j in range(1,m-1,2))
    span={a^b^c for a in [0,1] for b in [0,1<<(m-1)] for c in [0,v]}
    assert len(span)==8
    return ({a for a in span}|{a^(1<<m) for a in span})-{0}
def conjugate(n,j,P):
    # Derive Pauli masks from the literal CNOT sequence and H last.
    if P=='X':x,z,t=1<<j,0,0
    elif P=='Z':x,z,t=0,1<<j,0
    else:x,z,t=1<<j,1<<j,1
    for k in range(n-1):
        if x>>(k+1)&1:x^=1<<k
        if z>>k&1:z^=1<<(k+1)
    a=(x>>(n-1))&1;b=(z>>(n-1))&1
    if a!=b:x^=1<<(n-1);z^=1<<(n-1)
    if a==b==1:t+=2
    return x,z,t%4
def expected_mask(n,j,P):
    m=n-1;em=1<<m
    if j==m:
        return {'X':(1<<(m-1),em,0),'Z':(em,0,0),
                'Y':((1<<(m-1))|em,em,3)}[P]
    r=(1<<j)|((1<<(j-1)) if j else 0)
    z=sum(1<<k for k in range(j,m))
    return {'X':(r,0,0),'Z':(em,z,0),'Y':(r|em,z,1)}[P]
def cross(n,D,j,P):
    s,z,t=conjugate(n,j,P)
    c=[0]*4
    for u in D:
        w=u^s
        if w not in D:c[(phase(u)-phase(w)+t+2*(z&u).bit_count())%4]+=1
    return tuple(c)
def sign(n,j,P):return -1 if j==n-1 and P=='Y' else 1
def physical_vector(n,D,t):
    # psi = S H_last D_f H^n |0>; exact Gaussian integer ket
    # divided by sqrt(2^(n+1)).
    q=1<<(n-1);N=q*2
    A=[I[(phase(x)+t*(x in D))%4] for x in range(N)]
    for x in range(q):
        a,b=A[x],A[x+q]
        A[x],A[x+q]=add(a,b),sub(a,b)
    B=[None]*N
    for x in range(N):
        y=x
        for k in reversed(range(n-1)):
            if (y>>(k+1))&1:y^=1<<k
        assert B[y] is None
        B[y]=A[x]
    return B
def expect(A,s,z,t):
    c=(0,0)
    for u,a in enumerate(A):
        w=u^s
        phase=I[(t+2*(z&u).bit_count())%4]
        c=add(c,gaussmul(gaussmul(phase,a),conj(A[w])))
    return c
# Exact symbolic crossing checks and structural F conditions.
rows=balance=0
expected5=[
(1,2,0,2),(1,2,0,2),(1,0,0,0),
(4,0,3,0),(4,0,3,0),(1,0,0,0),
(4,0,3,0),(4,0,3,0),(1,0,0,0),
(4,0,3,0),(4,0,3,0),(1,0,0,0),
(1,4,0,4),(0,4,1,4),(1,0,0,0)]
for n in range(5,258,2):
    D=support(n);m=n-1
    if n>=7:
        T=D|{0}
        assert len(T)==16 and all(a^b in T for a in T for b in T)
        for j in range(1,m):
            r=(1<<j)|(1<<(j-1))
            assert r not in T
            assert sum((r&y).bit_count()%2 for y in T)==8
            balance+=1
    for j in range(n):
        for k,P in enumerate('XYZ'):
            assert conjugate(n,j,P)==expected_mask(n,j,P)
            c=cross(n,D,j,P)
            if n==5:assert c==expected5[3*j+k]
            assert (c[0]-c[2],c[1]-c[3])==(sign(n,j,P),0)
            rows+=1
# Physically reconstruct before/after H and CNOT at all four roots.
# The expectation is of the form C0+C1 cos(theta)+C2 sin(theta) since
# h is binary. Four values uniquely determine the three coefficients.
physical=orbit=0
for n in [5,7,9,11]:
    D=support(n);N=1<<n
    for t in range(4):
        A=physical_vector(n,D,t)
        assert expect(A,0,0,0)==(2*N,0)
        for j in range(n):
            for k,P in enumerate('XYZ'):
                s=(1<<j) if P in 'XY' else 0
                z=(1<<j) if P in 'ZY' else 0
                p=1 if P=='Y' else 0
                assert expect(A,s,z,p)==(4*sign(n,j,P)*(1,0,-1,0)[t],0)
                physical+=1
        # Reconstruct all actual group elements on smaller orders.
        if n<=9:
            for a in range(1<<n):
                z=0
                for j in range(n-1):
                    if a>>j&1:z^=(3<<j)
                s=N-1 if a>>(n-1)&1 else 0
                assert expect(A,s,z,0)==((2*N if a==0 else 0),0)
                orbit+=1
print(f"PASS exact crossing Pauli rows={rows}; linear-subspace parity checks={balance}; physical circuit Pauli checks={physical}; actual orbit Gram checks={orbit}; all odd n analytic proof accompanies these finite controls.")
