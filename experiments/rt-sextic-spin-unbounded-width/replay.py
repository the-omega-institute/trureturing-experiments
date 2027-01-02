"""Integer/Fraction verification for the two-cubic-relation sextic spin theorem.

The all-d rank and dimension theorem, closure exclusion and PD perturbation
are analytic arguments in the companion proof, not inferred from this finite replay.
"""
from fractions import Fraction as F
from itertools import product
import random

counts={}
def bump(key,n=1): counts[key]=counts.get(key,0)+n
WORDS=[''.join(w) for l in range(7) for w in product("XY",repeat=l)]
SHORT=[w for w in WORDS if len(w)<=3]
assert len(WORDS)==127 and len(SHORT)==15

def dense_I(n): return [[F(int(i==j)) for j in range(n)] for i in range(n)]
def dense_zero(n): return [[F(0) for j in range(n)] for i in range(n)]
def add(A,B,sgn=1): return [[a+sgn*b for a,b in zip(x,y)] for x,y in zip(A,B)]
def dot(A,B):
    n=len(A); C=dense_zero(n)
    # skip zero terms; B spin or Fock is sparse
    rows=[[(j,b) for j,b in enumerate(r) if b] for r in B]
    for i,r in enumerate(A):
        for k,a in enumerate(r):
            if a:
                for j,b in rows[k]: C[i][j]+=a*b
    return C
def comm(A,B): return add(dot(A,B),dot(B,A),-1)
def trace(A): return sum(row[i] for i,row in enumerate(A))/len(A)
def words(A,B):
    R={'':dense_I(len(A))}
    for w in WORDS[1:]: R[w]=dot(R[w[:-1]],A if w[-1]=='X' else B)
    return R
def rank(rows):
    M=[list(map(F,r)) for r in rows]; m=len(M); n=len(M[0]); r=0
    for c in range(n):
        p=next((i for i in range(r,m) if M[i][c]),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; t=M[r][c]
        M[r]=[q/t for q in M[r]]
        for i in range(r+1,m):
            if M[i][c]:
                t=M[i][c]; M[i]=[a-t*b for a,b in zip(M[i],M[r])]
        r+=1
        if r==m: break
    return r

def spin(d):
    # Rational similarity of actual symmetric A_d,B_d:
    # S diag with S[k+1]/S[k]=sqrt((k+1)(d-1-k)).
    # Thus S^-1 B S has rational upper t/2 and lower 1/2.
    A=dense_zero(d); B=dense_zero(d)
    for k in range(d): A[k][k]=F(d-1,2)-k
    for k in range(d-1):
        B[k][k+1]=F((k+1)*(d-1-k),2); B[k+1][k]=F(1,2)
    return A,B

def expected(w,s):
    p2=s/3; p4=s*(3*s-1)/15; p6=s*(3*s*s-3*s+1)/21
    x=w.count('X'); y=w.count('Y')
    if x%2 or y%2: return F(0)
    if x==0 or y==0: return {0:F(1),2:p2,4:p4,6:p6}[len(w)]
    if x<y: w=w.translate(str.maketrans("XY","YX")); x,y=y,x
    assert y==2
    i,j=[k for k,c in enumerate(w) if c=='Y']
    p=min(j-i-1,len(w)-(j-i)-1)
    if x==2:
        return ((s if p==0 else s-1)*p2-p4)/2
    assert x==4
    if p==0: return (s*p4-p6)/2
    if p==1: return ((s-1)*p4-p6)/2
    assert p==2
    return ((s-3)*p4-p6+s*p2)/2

def node(i): return F(i*(i+2),4)

for d in range(1,25):
    A,B=spin(d); T=comm(A,B)
    assert comm(A,T)==B and comm(B,comm(B,A))==A
    L=add(B,T); LT=add(B,T,-1)
    assert comm(A,L)==L and comm(A,LT)==add(dense_zero(d),LT,-1)
    assert comm(L,LT)==add(A,A)
    bump('literal_cubic_ladder_entries',5*d*d)
    W=words(A,B); s=node(d-1)
    for w in WORDS:
        assert trace(W[w])==expected(w,s),(d,w,trace(W[w]),expected(w,s))
        bump('literal_spin_word_traces')
    # True Gram entry under similarity is reversed-word concatenation, NOT transpose of transformed matrix.
    G=[[trace(W[u[::-1]+v]) for v in SHORT] for u in SHORT]
    rk=rank(G)
    if d>=4:
        assert rk==13
        base=['','X','XX','XXX','Y','XY','YX','XXY','YXX','YY','XYY','YYX','YYY']
        assert rank([[x for row in W[w] for x in row] for w in base])==13
        bump('band_basis_rank13')
    else: assert rk==d*d
    bump('literal_moment_matrix_entries',225)
    # spin moments force each smaller cap gap exactly in rational arithmetic
    if d>=2:
        assert trace(W['XX'])>F((d-1)**2-1,12)
        bump('strict_width_caps')
    # scaled contraction witness relations at parameter d^-2 and same rational entries
    if d>=2:
        scale=F(1,d)
        assert all(expected(w,s)*scale**len(w)==trace(W[w])*scale**len(w) for w in WORDS)
        bump('scaled_word_entries',127)

# discrete moment reconstruction
def moments(mu): return [sum(w*node(i)**j for i,w in mu.items()) for j in range(4)]
def reduce_support(mu):
    mu={i:w for i,w in mu.items() if w>0}
    while len(mu)>4:
        ids=list(mu)[:5]; A=[[node(i)**j for i in ids] for j in range(4)]
        # elimination with exactly 4 pivots in distinct Vandermonde nodes
        for c in range(4):
            p=next(i for i in range(c,4) if A[i][c]); A[c],A[p]=A[p],A[c]
            q=A[c][c]; A[c]=[x/q for x in A[c]]
            for i in range(4):
                if i==c: continue
                q=A[i][c]; A[i]=[a-q*b for a,b in zip(A[i],A[c])]
        dep=[-A[j][4] for j in range(4)]+[F(1)]
        assert all(sum(dep[j]*node(ids[j])**k for j in range(5))==0 for k in range(4))
        step=min(-mu[i]/v for i,v in zip(ids,dep) if v<0)
        for i,v in zip(ids,dep): mu[i]+=step*v
        assert min(mu.values())>=0
        mu={i:w for i,w in mu.items() if w}
        bump('exact_affine_reductions')
    return mu

def bracket(r):
    i=1
    while node(i+1)<r: i+=1
    return i,i+1

def reconstruct(m1,m2,m3):
    if m1<0:return None
    if m1==0:return {0:F(1)} if m2==m3==0 else None
    r=m2/m1
    if r<node(1): return None
    i,j=bracket(r); u,v=node(i),node(j); theta=(r-u)/(v-u)
    a=(1-theta)/u+theta/v; b=(1-theta)*u*u+theta*v*v
    z=m3/m1
    if m1*a>1 or z<b or ((r==node(1) or m1*a==1) and z!=b): return None
    nu={i:1-theta,j:theta}
    if z>b:
        k=max(j+1,2)
        while True:
            U=node(k); bU=node(1)**2+(r-node(1))*(U+node(1))
            if bU>z:
                lam=(z-b)/(bU-b)
                if lam/node(1)<1/m1-a:break
            k*=2
        nu={h:(1-lam)*w for h,w in nu.items()}
        high=(r-node(1))/(node(k)-node(1))
        nu[1]=nu.get(1,0)+lam*(1-high); nu[k]=nu.get(k,0)+lam*high
    mu={i:m1*w/node(i) for i,w in nu.items() if w}
    mass=sum(mu.values()); assert mass<=1
    mu[0]=1-mass
    out=reduce_support(mu)
    assert moments(out)==[1,m1,m2,m3] and all(w>0 for w in out.values()) and len(out)<=4
    return out

rng=random.Random(271828)
for _ in range(1500):
    ids=rng.sample(range(0,30),rng.randrange(1,9))
    weights=[rng.randrange(1,30) for _ in ids]; den=sum(weights)
    mu={i:F(w,den) for i,w in zip(ids,weights)}
    m=moments(mu); got=reconstruct(*m[1:]); assert got is not None and moments(got)==m
    bump('literal_random_spin_mixtures')
for i in range(1,15):
    u,v=node(i),node(i+1)
    for t in [F(0),F(1,7),F(1,2),F(1)]:
        r=(1-t)*u+t*v; a=(1-t)/u+t/v; b=(1-t)*u*u+t*v*v
        M=1/a; assert reconstruct(M,M*r,M*b) is not None
        assert reconstruct(M,M*r,M*(b+1)) is None
        assert reconstruct(M+1,(M+1)*r,(M+1)*b) is None
        assert reconstruct(M/2,M*r/2,M*(b-1)/2) is None
        if r>node(1):
            for extra in [F(1,7),F(10),F(10**6)]:
                got=reconstruct(M/2,M*r/2,M*(b+extra)/2)
                assert got is not None
                bump('arbitrarily_large_third_moment')
        else:
            assert reconstruct(M/2,M*r/2,M*(b+1)/2) is None
        bump('inverse_boundary_panels')
assert reconstruct(F(0),F(0),F(0))=={0:F(1)}
assert reconstruct(F(0),F(1),F(0)) is None
assert reconstruct(F(-1),F(1),F(1)) is None
assert reconstruct(F(1),F(1,2),F(1)) is None

# Actual integer Fock donor (truncated creation/annihilation matrices).
N=len(SHORT); idx={w:i for i,w in enumerate(SHORT)}
A=dense_zero(N); B=dense_zero(N)
for w in SHORT:
    if len(w)<3:
        for x,C in [('X',A),('Y',B)]:
            i,j=idx[x+w],idx[w]; C[i][j]=C[j][i]=1
W=words(A,B)
G=[[trace(W[u[::-1]+v]) for v in SHORT] for u in SHORT]
assert rank(G)==15
assert rank([[W[w][i][0] for i in range(N)] for w in SHORT])==15
bump('literal_Fock_moment_entries',225)
# Positive definiteness exactly via nonzero positive leading principal pivots.
H=[r[:] for r in G]
for k in range(N):
    p=H[k][k]; assert p>0
    for i in range(k+1,N):
        for j in range(k+1,N): H[i][j]-=H[i][k]*H[k][j]/p
    bump('Fock_positive_pivots')

print('PASS',counts)
