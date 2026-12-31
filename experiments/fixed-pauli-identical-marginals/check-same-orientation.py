#!/usr/bin/env python3
"""Exact same-orientation crossing, physical circuit and five-party inequivalence."""
from fractions import Fraction as Q
I=((1,0),(0,1),(-1,0),(0,-1))
def phase(x):return (x.bit_count()-1)%4 if x else 0
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cj(a):return a[0],-a[1]
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def sub(a,b):return (a[0]-b[0],a[1]-b[1])
def support(n):
    small={4:{12,15},5:{24,30},6:{7,21,34,48},7:{9,61,84,96},8:{19,54,192,229}}
    if n in small:return small[n]
    m=n-1;t=3<<(m-1);c=[1,2,4,7]
    return {t^sum(((a&c[i%4]).bit_count()%2)<<i for i in range(m)) for a in range(8)}
def mask(n,j,P):
    m=n-1;em=1<<m
    if j==m:return {'X':(1<<(m-1),em,0),'Y':((1<<(m-1))|em,em,3),'Z':(em,0,0)}[P]
    r=(1<<j)|((1<<(j-1)) if j else 0)
    z=sum(1<<k for k in range(j,m))
    return {'X':(r,0,0),'Y':(r|em,z,1),'Z':(em,z,0)}[P]
def crossing(n,D,j,P):
    s,z,t=mask(n,j,P);c=[0]*4
    for u in D:
        y=u^s
        if y not in D:c[(phase(u)-phase(y)+t+2*(z&u).bit_count())%4]+=1
    return c[0]-c[2],c[1]-c[3]
def ket(n,D):
    q=1<<(n-1);N=q*2
    A=[I[(phase(x)+2*(x in D))%4] for x in range(N)]
    for x in range(q):a,b=A[x],A[x+q];A[x],A[x+q]=add(a,b),sub(a,b)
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
        c=add(c,mul(mul(I[(t+2*(z&u).bit_count())%4],a),cj(A[w])))
    return c
table=[[6,2,5,4],[7,3,4,5],[5,1,6,7],[1,5,2,3]]
rows=char=0
for n in range(4,258):
    D=support(n);m=n-1
    for j in range(n):
        for P in 'XYZ':
            v=crossing(n,D,j,P)
            assert v[0]==(-1 if j==m and P=='Y' else 0)
            rows+=1
    if n>=9:
        assert len(D)==8
        t=3<<(m-1);L={t^x for x in D}
        assert all(x.bit_count()>=4 for x in L if x)
        c=[1,2,4,7];prefix=[0,1,3,7]
        for j in range(1,m):
            assert c[(j-1)%4]^c[j%4]
            value=c[(j-1)%4]^prefix[m%4]^prefix[(j+1)%4]
            assert value==table[m%4][j%4] and value
            char+=1
physical=orbit=0
for n in range(4,12):
    D=support(n);A=ket(n,D);N=1<<n
    assert expect(A,0,0,0)==(2*N,0)
    for j in range(n):
        for P in 'XYZ':
            s=(1<<j) if P in 'XY' else 0;z=(1<<j) if P in 'YZ' else 0;t=1 if P=='Y' else 0
            assert expect(A,s,z,t)==(4,0)
            physical+=1
    if n<=9:
        for a in range(N):
            z=0
            for j in range(n-1):
                if a>>j&1:z^=3<<j
            s=N-1 if a>>(n-1)&1 else 0
            assert expect(A,s,z,0)==((2*N if a==0 else 0),0)
            orbit+=1
A=ket(5,support(5))
def reduced(pair):
    rest=[i for i in range(5) if i not in pair]
    def embed(t,r):return sum(((t>>j)&1)<<k for j,k in enumerate(pair))+sum(((r>>j)&1)<<k for j,k in enumerate(rest))
    B=[]
    for a in range(4):
        row=[]
        for b in range(4):
            w=(0,0)
            for r in range(8):w=add(w,mul(A[embed(a,r)],cj(A[embed(b,r)])))
            row.append(w)
        B.append(row)
    return B
B=reduced((0,1));C=reduced((0,2))
assert B==[[(18,0),(6,-12),(0,-2),(2,-2)],[(6,12),(16,0),(0,0),(2,0)],[(0,2),(0,0),(16,0),(-4,10)],[(2,2),(2,0),(-4,-10),(14,0)]]
assert C==[[(18,0),(2,0),(0,-2),(-2,2)],[(2,0),(16,0),(0,0),(2,0)],[(0,2),(0,0),(16,0),(0,-2)],[(-2,-2),(2,0),(0,2),(14,0)]]
def purity(M):return Q(sum(x*x+y*y for row in M for x,y in row),64**2)
assert purity(B)==Q(207,512) and purity(C)==Q(135,512)
print(f"PASS {rows} exact crossing rows; {char} periodic-character checks; {physical} actual circuit Pauli checks; {orbit} actual orbit Gram checks; exact n5 two-body purities {purity(B)} != {purity(C)}.")
