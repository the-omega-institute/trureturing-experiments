"""Finite replay for light-paths-with-fewest-segments.md.

A vector v = (t, x1, x2, x3) of integers has the norm q(v) = t^2 - x1^2 - x2^2 - x3^2.  A light segment is an
integer vector with q = 0 and t > 0.  N(v) is the least number of light segments with sum v.  The map Phi
turns integral Hermitian 2 x 2 matrices K over the Gaussian integers into vectors with q(Phi K) = 2 det K.
D stands for q(v)/2 = det K.  A form K is stored as (a, d, b1, b2) with diagonal a, d and corner b1 + i b2.

  Part 1   Phi, its inverse and the action K -> g K g*
  Part 2   brute force for t <= 8 against Proposition 5, statement B and Proposition 7
  Part 3   the four vectors named in the text
  Part 4   all even vectors with q > 0 and t <= 28 up to signs and permutations
  Part 5   the descent of Theorem H in ranks 2 and 3, which proves B and A
  Part 6   squarefree D with all primes 3 modulo 4
  Part 7   theta series for determinant 7, 19, 31 and 83
  Part 8   the four reflections of Proposition 12 and the matrices of Proposition 13

Integers and fractions only.  Floating-point numbers bound the ranges of searches, with a margin.  Standard
library, no input, nothing random.

Run:
    python3 experiments/quantum-geometry/ch39-structure-theorems/light-paths-with-fewest-segments.py
"""

import itertools
import math
import sys
from fractions import Fraction

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok  ", label)
    else:
        FAILURES += 1
        print("FAIL", label + ": got", got, ", expected", expected)


BAD = []


def need(condition, message):
    """Collect a violation; close() turns the collected list into one check."""
    if not condition:
        BAD.append(message)


def close(label):
    check(label, BAD[:3], [])
    BAD.clear()


class G:
    __slots__=('r','i')
    def __init__(s,r=0,i=0): s.r=r; s.i=i
    def __add__(s,o): o=g(o); return G(s.r+o.r,s.i+o.i)
    __radd__=__add__
    def __sub__(s,o): o=g(o); return G(s.r-o.r,s.i-o.i)
    def __rsub__(s,o): return g(o)-s
    def __neg__(s): return G(-s.r,-s.i)
    def __mul__(s,o): o=g(o); return G(s.r*o.r-s.i*o.i, s.r*o.i+s.i*o.r)
    __rmul__=__mul__
    def conj(s): return G(s.r,-s.i)
    def norm(s): return s.r*s.r+s.i*s.i
    def __eq__(s,o): o=g(o); return s.r==o.r and s.i==o.i
    def __hash__(s): return hash((s.r,s.i))
    def __repr__(s): return '(%s%+di)'%(s.r,s.i) if s.i else '%s'%s.r
    def iszero(s): return s.r==0 and s.i==0
def g(x): return x if isinstance(x,G) else G(x,0)
def divround(a,b):
    """nearest Gaussian integer to a/b"""
    n=b.norm(); t=a*b.conj()
    return G((2*t.r+n)//(2*n),(2*t.i+n)//(2*n))
def divexact(a,b):
    n=b.norm(); t=a*b.conj()
    assert t.r%n==0 and t.i%n==0, (a,b)
    return G(t.r//n,t.i//n)
def divides(b,a):
    n=b.norm(); t=a*b.conj(); return t.r%n==0 and t.i%n==0
def ggcd(a,b):
    while not b.iszero():
        q=divround(a,b); a,b=b,a-q*b
    return a
def xgcd(a,b):
    """returns (d,x,y) with x*a+y*b=d=gcd"""
    x0,y0,x1,y1=G(1),G(0),G(0),G(1)
    while not b.iszero():
        q=divround(a,b)
        a,b=b,a-q*b
        x0,x1=x1,x0-q*x1
        y0,y1=y1,y0-q*y1
    return a,x0,y0
UNITS=[G(1),G(0,1),G(-1),G(0,-1)]
# matrices: lists of lists of G
def mat(n,m,f): return [[g(f(i,j)) for j in range(m)] for i in range(n)]
def mmul(A,B): return [[sum((A[i][k]*B[k][j] for k in range(len(B))),G()) for j in range(len(B[0]))] for i in range(len(A))]
def star(A): return [[A[j][i].conj() for j in range(len(A))] for i in range(len(A[0]))]
def eye(n): return mat(n,n,lambda i,j:1 if i==j else 0)
def meq(A,B): return all(A[i][j]==B[i][j] for i in range(len(A)) for j in range(len(A[0])))
def det(A):
    n=len(A)
    if n==1: return A[0][0]
    if n==2: return A[0][0]*A[1][1]-A[0][1]*A[1][0]
    return sum(((-1)**j)*A[0][j]*det([r[:j]+r[j+1:] for r in A[1:]]) for j in range(n))
def hval(M,x):  # x^* M x
    n=len(M); return sum((x[k].conj()*M[k][l]*x[l] for k in range(n) for l in range(n)),G()).r
def is_hermitian(M): return all(M[i][j]==M[j][i].conj() for i in range(len(M)) for j in range(len(M)))
# ---------- sums of two squares ----------
def factor(n):
    f={};p=2
    while p*p<=n:
        while n%p==0: f[p]=f.get(p,0)+1; n//=p
        p+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
def is_s2(n):
    if n<0: return False
    if n==0: return True
    return all(e%2==0 for p,e in factor(n).items() if p%4==3)
def sq3part(n):
    s=1
    for p,e in factor(n).items():
        if p%4==3 and e%2: s*=p
    return s
def gauss_prime_over(p):
    """a Gaussian prime of norm p (p=2 or p%4==1)"""
    if p==2: return G(1,1)
    for a in range(1,math.isqrt(p)+1):
        b=math.isqrt(p-a*a)
        if a*a+b*b==p: return G(a,b)
    raise ValueError
class Res:
    def __init__(s,pi):
        s.pi=pi; N=pi.norm()
        f=factor(N)
        if N==2: s.kind='ram'; s.p=2; s.q=2
        elif len(f)==1 and list(f.values())[0]==1:
            s.kind='split'; s.p=N; s.q=N
            # i = r mod pi : a + b r = 0
            a,b=pi.r,pi.i
            s.rr=(-a*pow(b,-1,N))%N
        else:
            p=list(f)[0]; assert N==p*p and p%4==3; s.kind='inert'; s.p=p; s.q=p*p
    def red(s,z):
        z=g(z)
        if s.kind=='ram': return (z.r+z.i)%2
        if s.kind=='split': return (z.r+z.i*s.rr)%s.p
        return (z.r%s.p, z.i%s.p)
    def lift(s,e):
        if s.kind=='inert': return G(e[0],e[1])
        return G(e)
    def zero(s): return (0,0) if s.kind=='inert' else 0
    def one(s): return (1,0) if s.kind=='inert' else 1
    def add(s,a,b):
        if s.kind=='inert': return ((a[0]+b[0])%s.p,(a[1]+b[1])%s.p)
        return (a+b)%s.p
    def neg(s,a):
        if s.kind=='inert': return ((-a[0])%s.p,(-a[1])%s.p)
        return (-a)%s.p
    def mul(s,a,b):
        if s.kind=='inert': return ((a[0]*b[0]-a[1]*b[1])%s.p,(a[0]*b[1]+a[1]*b[0])%s.p)
        return (a*b)%s.p
    def inv(s,a):
        if s.kind=='inert':
            n=(a[0]*a[0]+a[1]*a[1])%s.p; ni=pow(n,-1,s.p); return ((a[0]*ni)%s.p,(-a[1]*ni)%s.p)
        return pow(a,-1,s.p)
    def iszero(s,a): return a==s.zero()
    def elems(s):
        if s.kind=='inert': return [(x,y) for x in range(s.p) for y in range(s.p)]
        return list(range(s.p))
    def kernel(s,M):
        """basis of {w : M w = 0} over the field, M list of lists of field elems"""
        n=len(M); m=len(M[0]); A=[row[:] for row in M]
        piv=[];r=0
        for c in range(m):
            pr=None
            for k in range(r,n):
                if not s.iszero(A[k][c]): pr=k;break
            if pr is None: continue
            A[r],A[pr]=A[pr],A[r]
            iv=s.inv(A[r][c]); A[r]=[s.mul(iv,x) for x in A[r]]
            for k in range(n):
                if k!=r and not s.iszero(A[k][c]):
                    f=A[k][c]; A[k]=[s.add(A[k][j],s.neg(s.mul(f,A[r][j]))) for j in range(m)]
            piv.append(c); r+=1
        free=[c for c in range(m) if c not in piv]
        basis=[]
        for fc in free:
            w=[s.zero()]*m; w[fc]=s.one()
            for i,pc in enumerate(piv): w[pc]=s.neg(A[i][fc])
            basis.append(w)
        return basis
def complete_basis(w):
    """w primitive column vector (list of G) -> U in GL_n(Z[i]) with last column w"""
    n=len(w)
    # build V with V w = u e_{n-1} by Euclid on entries, tracking V
    V=eye(n); x=[g(c) for c in w]
    for k in range(n-1):
        # combine x[k] and x[n-1] so that x[k] becomes 0
        a,b=x[k],x[n-1]
        if a.iszero(): continue
        d,s,t=xgcd(b,a)          # s*b + t*a = d
        # new rows: row_{n-1} <- s*row_{n-1} + t*row_k ; row_k <- (-a/d) row_{n-1} + (b/d) row_k
        ad=divexact(a,d); bd=divexact(b,d)
        rk=V[k]; rl=V[n-1]
        newl=[s*rl[j]+t*rk[j] for j in range(n)]
        newk=[-ad*rl[j]+bd*rk[j] for j in range(n)]
        V[k]=newk; V[n-1]=newl
        x[n-1]=d; x[k]=G(0)
    u=x[n-1]; assert u.norm()==1, u
    # V w = u e ; U = V^{-1} diag(1,..,u)
    Vinv=inverse_unimodular(V)
    U=[[Vinv[i][j]*(u if j==n-1 else G(1)) for j in range(n)] for i in range(n)]
    assert all(U[i][n-1]==w[i] for i in range(n))
    return U
def inverse_unimodular(V):
    n=len(V); dV=det(V); assert dV.norm()==1
    if n==1: return [[divexact(G(1),V[0][0])]]
    adjm=[[None]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            minor=[[V[r][c] for c in range(n) if c!=j] for r in range(n) if r!=i]
            adjm[j][i]=((-1)**(i+j))*det(minor) if n>1 else G(1)
    return [[divexact(adjm[i][j],dV) for j in range(n)] for i in range(n)]
def content_div(w):
    c=G(0)
    for x in w: c=ggcd(c,x) if not c.iszero() else x
    return [divexact(x,c) for x in w], c
def descent_vector(M,pi):
    """primitive w with M w = 0 mod pi and M(w) = 0 mod N(pi)"""
    F=Res(pi); n=len(M); N=pi.norm()
    Mb=[[F.red(M[i][j]) for j in range(n)] for i in range(n)]
    W=F.kernel(Mb); assert W, 'det not divisible by pi'
    cands=[]
    if F.kind!='inert' or len(W)==1:
        cands=[W[0]]
    else:
        w1,w2=W[0],W[1]
        cands=[w1]+[[F.add(F.mul(x,w1[k]),w2[k]) for k in range(n)] for x in F.elems()]
    for wb in cands:
        w=[F.lift(e) for e in wb]
        w,c=content_div(w)
        val=hval(M,w)
        if val%N==0:
            # check M w = 0 mod pi
            Mw=[sum((M[i][j]*w[j] for j in range(n)),G()) for i in range(n)]
            assert all(divides(pi,z) for z in Mw)
            return w
    raise AssertionError('no isotropic kernel vector (contradicts lemma)')
def real_gram(M):
    n=len(M); S=[[0]*(2*n) for _ in range(2*n)]
    for k in range(n):
        for l in range(n):
            m=M[l][k]   # h(e_k,e_l)=M_lk with h(x,y)=y^*Mx
            S[2*k][2*l]=m.r; S[2*k+1][2*l+1]=m.r; S[2*k+1][2*l]=-m.i; S[2*k][2*l+1]=m.i
    return S
def lll_gram(S,delta=Fraction(3,4)):
    """exact LLL on Gram matrix S (positive definite, integer). returns T (columns: new basis in old coords)"""
    n=len(S); T=[[1 if i==j else 0 for j in range(n)] for i in range(n)]  # rows = basis vectors
    def ip(a,b): return sum(T[a][i]*S[i][j]*T[b][j] for i in range(n) for j in range(n))
    def gs():
        mu=[[Fraction(0)]*n for _ in range(n)]; B=[Fraction(0)]*n
        for i in range(n):
            for j in range(i):
                mu[i][j]=(Fraction(ip(i,j))-sum(mu[j][k]*mu[i][k]*B[k] for k in range(j)))/B[j]
            B[i]=Fraction(ip(i,i))-sum(mu[i][k]**2*B[k] for k in range(i))
        return mu,B
    k=1; mu,B=gs()
    while k<n:
        for j in range(k-1,-1,-1):
            qq=round(mu[k][j])
            if qq:
                T[k]=[T[k][t]-qq*T[j][t] for t in range(n)]
                mu,B=gs()
        if B[k]>=(delta-mu[k][k-1]**2)*B[k-1]: k+=1
        else:
            T[k],T[k-1]=T[k-1],T[k]; mu,B=gs(); k=max(k-1,1)
    return T
def short_vectors(S,bound):
    """all integer x != 0 with x^T S x <= bound (Fincke-Pohst after LLL)"""
    n=len(S); T=lll_gram(S)
    S2=[[sum(T[a][i]*S[i][j]*T[b][j] for i in range(n) for j in range(n)) for b in range(n)] for a in range(n)]
    # Cholesky (rational) of S2: q_ii, q_ij
    Q=[[Fraction(S2[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            Q[j][i]=Q[i][j]; Q[i][j]=Q[i][j]/Q[i][i]
        for k in range(i+1,n):
            for l in range(k,n):
                Q[k][l]-=Q[k][i]*Q[i][l]
    out=[]; x=[0]*n
    def rec(i,rem):
        if i<0:
            if any(x): out.append(x[:])
            return
        c=-sum(Q[i][j]*x[j] for j in range(i+1,n))
        r=rem/Q[i][i]
        lo=math.ceil(c-math.sqrt(float(r))-1e-9); hi=math.floor(c+math.sqrt(float(r))+1e-9)
        for v in range(lo,hi+1):
            t=rem-Q[i][i]*(v-c)**2
            if t>=0:
                x[i]=v; rec(i-1,t)
        x[i]=0
    rec(n-1,Fraction(bound))
    res=[]
    for y in out:
        z=[sum(y[a]*T[a][i] for a in range(n)) for i in range(n)]
        res.append(z)
    return res
def unimodular_to_identity(M):
    """M PD unimodular Hermitian, n<=3: return R with M = R R^*"""
    n=len(M)
    if n==0: return []
    vs=short_vectors(real_gram(M),1)
    assert vs, 'no norm-1 vector (contradicts base case)'
    z=vs[0]; u=[G(z[2*k],z[2*k+1]) for k in range(n)]
    assert hval(M,u)==1
    U=complete_basis(u)          # last column u
    Gm=mmul(mmul(star(U),M),U)   # last diag 1
    # orthogonalise: subtract projections: new basis vectors x_k - h(x_k,u) u
    # in G-coordinates: E = I with E[n-1][k] = -G[n-1][k]  (column ops)
    E=eye(n)
    for k in range(n-1): E[n-1][k]=-Gm[n-1][k]
    G2=mmul(mmul(star(E),Gm),E)
    assert all(G2[n-1][k].iszero() and G2[k][n-1].iszero() for k in range(n-1)) and G2[n-1][n-1]==1
    sub=[r[:n-1] for r in G2[:n-1]]
    Rs=unimodular_to_identity(sub)
    Rb=[[ (Rs[i][j] if (i<n-1 and j<n-1) else (G(1) if i==j else G(0))) for j in range(n)] for i in range(n)]
    # G2 = Rb Rb^*, M = W^* ... : G2 = (UE)^* M (UE)  => M = (UE)^{-*} Rb Rb^* (UE)^{-1}
    UE=mmul(U,E); W=inverse_unimodular(UE)
    R=mmul(star(W),Rb)
    assert meq(mmul(R,star(R)),M)
    return R
def embed(M):
    """Lemma H_n: M PD Hermitian integral with det(M) a sum of two squares -> R with M=R R^*"""
    n=len(M); D=det(M).r; assert is_s2(D) and D>0
    if D==1: return unimodular_to_identity(M)
    f=factor(D)
    p=min(f)
    if p%4==3: pi=G(p)
    else: pi=gauss_prime_over(p)
    N=pi.norm(); assert D%N==0
    w=descent_vector(M,pi)
    U=complete_basis(w)
    Gm=mmul(mmul(star(U),M),U)
    Gp=[[Gm[i][j] for j in range(n)] for i in range(n)]
    for k in range(n-1):
        Gp[k][n-1]=divexact(Gm[k][n-1],pi); Gp[n-1][k]=divexact(Gm[n-1][k],pi.conj())
    assert Gm[n-1][n-1].i==0 and Gm[n-1][n-1].r%N==0
    Gp[n-1][n-1]=G(Gm[n-1][n-1].r//N)
    assert det(Gp).r*N==D
    Rp=embed(Gp)
    Dst=eye(n); Dst[n-1][n-1]=pi.conj()
    Uis=star(inverse_unimodular(U))
    R=mmul(mmul(Uis,Dst),Rp)
    assert meq(mmul(R,star(R)),M)
    return R

def q4(v): return v[0]*v[0]-v[1]*v[1]-v[2]*v[2]-v[3]*v[3]
def mink(v,w): return v[0]*w[0]-v[1]*w[1]-v[2]*w[2]-v[3]*w[3]
# ---- the Hermitian model Phi : Herm_2(Z[i]) -> L0 ----
def Phi(a,d,b1,b2):
    s=b1+b2
    return (a+d+s, a+s, b2-b1, -(d+s))
def Phiinv(v):
    t,x1,x2,x3=v
    assert (t+x1+x2+x3)%2==0
    a=t+x3; d=t-x1; s=x1-t-x3
    return (a,d,(s-x2)//2,(s+x2)//2)
def K2M(K):
    a,d,b1,b2=K; return [[G(a),G(b1,b2)],[G(b1,-b2),G(d)]]
def M2K(M): return (M[0][0].r,M[1][1].r,M[0][1].r,M[0][1].i)
def detK(K): a,d,b1,b2=K; return a*d-b1*b1-b2*b2
def kval(K,x,y):   # phi^* K phi for phi=(x,y), x,y Gaussian as tuples
    a,d,b1,b2=K; (xr,xi),(yr,yi)=x,y
    byr=b1*yr-b2*yi; byi=b1*yi+b2*yr
    return a*(xr*xr+xi*xi)+d*(yr*yr+yi*yi)+2*(xr*byr+xi*byi)
def vecs(K,X):
    a,d,b1,b2=K; D=detK(K); out=[]
    Ry=math.isqrt(X*a//D+1)+1
    for yr in range(-Ry,Ry+1):
        for yi in range(-Ry,Ry+1):
            ny=yr*yr+yi*yi
            if ny*D>X*a: continue
            cr=-(b1*yr-b2*yi)/a; ci=-(b1*yi+b2*yr)/a
            rem=(X-D*ny/a)/a
            if rem<0: continue
            rr=math.sqrt(rem)+1e-9
            for xr in range(math.ceil(cr-rr),math.floor(cr+rr)+1):
                for xi in range(math.ceil(ci-rr),math.floor(ci+rr)+1):
                    if (xr,xi,yr,yi)==(0,0,0,0): continue
                    v=kval(K,(xr,xi),(yr,yi))
                    if v<=X: out.append(((xr,xi),(yr,yi),v))
    return out
def isprim(x,y):
    c=ggcd(G(*x),G(*y)); return c.norm()==1
def crit_herm(K):
    """K primitively represents a divisor of det K"""
    D=detK(K)
    return any(D%v==0 and isprim(x,y) for (x,y,v) in vecs(K,D))
def reduced_forms(D):
    out=[]; a=1
    while a*a<=2*D:
        for b1 in range(-(a//2),a//2+1):
            for b2 in range(-(a//2),a//2+1):
                nb=b1*b1+b2*b2
                if (D+nb)%a: continue
                d=(D+nb)//a
                if d>=a: out.append((a,d,b1,b2))
        a+=1
    return out
# ---------- 1. algebra of Phi ----------
gm=[[G(1),G(0)],[G(1),G(1,1)]]
for a in range(-3,4):
  for d in range(-3,4):
    for b1 in range(-3,4):
      for b2 in range(-3,4):
        K=(a,d,b1,b2); v=Phi(*K)
        need(q4(v)==2*detK(K),'q(Phi K)=2det K %s'%(K,))
        need(Phiinv(v)==K,'Phiinv Phi %s'%(K,))
        H=mmul(mmul(gm,K2M(K)),star(gm))
        need(H[0][0]==G(v[0]+v[3]) and H[1][1]==G(v[0]-v[3]) and H[0][1]==G(v[1],v[2]),'H(Phi K)=gKg* %s'%(K,))
for v in itertools.product(range(-5,6),repeat=4):
    if q4(v)%2==0: need(Phi(*Phiinv(v))==v,'Phi Phiinv %s'%(v,))
close('Phi is a bijection onto the even vectors with q(Phi K) = 2 det K, and g K g* has the stated entries')
# ---------- 2. brute force N for t<=T ----------
T=8
nulls=[(a,)+y for a in range(1,T+1) for y in itertools.product(range(-a,a+1),repeat=3) if sum(c*c for c in y)==a*a]
S1=set(nulls)
S2=set(tuple(n[i]+m[i] for i in range(4)) for n in nulls for m in nulls if n[0]+m[0]<=T)
for n in nulls:
    a,d,b1,b2=Phiinv(n); need(a>=0 and d>=0 and a*d==b1*b1+b2*b2 and (a,d)!=(0,0),'null -> rank one PSD %s'%(n,))
cnt=0; worst=0
for t in range(1,T+1):
  for x in itertools.product(range(-t,t+1),repeat=3):
    v=(t,)+x; qv=q4(v)
    if qv<0 or qv%2: continue
    if qv==0: need(v in S1,'q=0 future is null'); continue
    cnt+=1
    two = v in S2
    three = two or any(tuple(v[i]-n[i] for i in range(4)) in S2 for n in nulls if n[0]<t)
    Nv=2 if two else (3 if three else 9)
    worst=max(worst,Nv)
    need(Nv<=3,'A fails at %s'%(v,))
    # criterion (i'): exists future null n with v.n=q/2  (search n<=v)
    c1=any(mink(v,n)*2==qv for n in nulls if n[0]<t)
    # criterion (iv): primitive future null n0 with v.n0 | q/2
    c4=any((qv//2)%mink(v,n)==0 for n in nulls if n[0]<t and math.gcd(*n)==1 and mink(v,n)>0)
    c3=crit_herm(Phiinv(v))
    need(two==c1==c3==c4,'two-segment criteria disagree at %s'%(v,))
    if is_s2(qv): need(two,'B fails at %s'%(v,))
    if all(c%2==1 for c in v): need(not two and three,'parity family fails at %s'%(v,))
close('brute force for t <= 8: N <= 3, the criteria of Proposition 5 agree, B and Proposition 7 hold')
check('number of even vectors with q > 0 and t <= 8', cnt, 2588)
check('largest N for t <= 8', worst, 3)
# ---------- 3. Claim C and the q=14 pair ----------
v=(3,1,1,1)
need(v not in S2 and (1,1,0,0) in S1 and (1,0,1,0) in S1 and (1,0,0,1) in S1,'C')
need((4,0,1,3) in S2 and (8,1,0,-7)==tuple(map(sum,zip((1,1,0,0),(7,0,0,-7)))),'N(4,0,1,3)=2 / (8,1,0,-7)')
need((4,1,0,1) not in S2 and q4((4,1,0,1))==14 and q4((8,1,0,-7))==14,'q=14 pair')
need(all(a%2==b%2 for a,b in zip((4,1,0,1),(8,1,0,-7))),'q=14 pair same residue mod 2')
close('N(3,1,1,1) = 3, N(4,0,1,3) = 2, N(8,1,0,-7) = 2 and N(4,1,0,1) = 3')
# ---------- 4. all even vectors with q > 0 and t <= 28 up to signs and permutations ----------
R=28
segs=sorted((math.isqrt(n2),)+y for y in itertools.product(range(-R,R+1),repeat=3)
            for n2 in [sum(c*c for c in y)] if 0<n2<=R*R and math.isqrt(n2)**2==n2)
by_time=[[s for s in segs if s[0]<t] for t in range(R+1)]
tot=not2=0
for t in range(1,R+1):
    for x1 in range(0,t+1):
        for x2 in range(x1,t+1):
            for x3 in range(x2,t+1):
                d=t*t-x1*x1-x2*x2-x3*x3
                if d<=0 or d%2: continue
                tot+=1
                if not any(2*(t*a-y1*x1-y2*x2-y3*x3)==d for a,y1,y2,y3 in by_time[t]): not2+=1
check('vectors with q > 0 even and t <= 28 up to symmetry, and those that need three segments',(tot,not2),(9101,3988))
# ---------- 5. constructive proofs of B (rank-2 descent) and A (rank-3 descent) ----------
def nulls_from_P(P,v):
    tot=[0,0,0,0]; k=0
    for j in range(len(P[0])):
        c0,c1=P[0][j],P[1][j]
        if c0.iszero() and c1.iszero(): continue
        b=c0*c1.conj(); n=Phi(c0.norm(),c1.norm(),b.r,b.i)
        need(q4(n)==0 and n[0]>0,'column gives future null')
        tot=[tot[i]+n[i] for i in range(4)]; k+=1
    need(tuple(tot)==v,'null vectors sum to v')
    return k
cA=cB=0
for D in range(1,31):
    for K in reduced_forms(D):
        M=K2M(K); v=Phi(*K)
        if is_s2(D):
            Rm=embed(M); need(meq(mmul(Rm,star(Rm)),M),'B embed'); need(nulls_from_P(Rm,v)==2,'B two'); cB+=1
        M3=[[M[0][0],M[0][1],G(0)],[M[1][0],M[1][1],G(0)],[G(0),G(0),G(D)]]
        R3=embed(M3); Pm=[R3[0],R3[1]]
        need(meq(mmul(Pm,star(Pm)),M),'A: K=PP*')
        need(nulls_from_P(Pm,v)<=3,'A three'); cA+=1
for D in range(31,61):
    if not is_s2(D): continue
    for K in reduced_forms(D):
        M=K2M(K); Rm=embed(M); need(meq(mmul(Rm,star(Rm)),M),'B embed'); need(nulls_from_P(Rm,Phi(*K))==2,'B two'); cB+=1
# a few larger fixed examples (rank-3 descent)
for v in [(41,1,3,5),(37,1,1,1),(53,3,5,7),(99,1,1,1),(64,7,11,13)]:
    if q4(v)%2: continue
    K=Phiinv(v); M=K2M(K); D=detK(K)
    M3=[[M[0][0],M[0][1],G(0)],[M[1][0],M[1][1],G(0)],[G(0),G(0),G(D)]]
    R3=embed(M3); Pm=[R3[0],R3[1]]; need(meq(mmul(Pm,star(Pm)),M),'A large'); nulls_from_P(Pm,v); cA+=1
close('the descent of Theorem H gives M = R R* and light segments with sum v in every case')
check('number of forms treated in rank 2 and in rank 3', (cB, cA), (605, 466))
# ---------- 6. q/2 squarefree with all primes 3 mod 4: N=2 iff diagonal ----------
def sq3(n):
    f=factor(n); return all(p%4==3 and e==1 for p,e in f.items())
c6=0
for D in range(3,151):
    if not sq3(D): continue
    for K in reduced_forms(D):
        M=K2M(K); two=False; diag=False
        for (x,y,val) in vecs(K,D):
            if D%val or not isprim(x,y): continue
            two=True
            U=complete_basis([G(*x),G(*y)])      # last column = phi
            Gm=mmul(mmul(star(U),M),U)
            need(divides(G(val),Gm[0][1]),'Sq3 key step d|beta at %s'%(K,))
            diag=True
        a,d,b1,b2=K
        if min(v for (_,_,v) in vecs(K,a))==a:      # a is the minimum: genuinely reduced form
            need(two==((b1,b2)==(0,0)),'Sq3 corollary (N=2 iff reduced form diagonal) at %s'%(K,))
        c6+=1
close('squarefree D <= 150 with primes 3 modulo 4: divisors split off, and N = 2 only for diagonal forms')
check('number of reduced forms in the squarefree case', c6, 1544)
# ---------- 7. theta series ----------
for p,classes in ((7,3),(19,5),(31,8),(83,16)):
    theta={}
    for K in reduced_forms(p):
        c=[0]*(2*p+1)
        for (x,y,val) in vecs(K,2*p): c[val]+=1
        theta.setdefault(tuple(c),crit_herm(K))
    check('determinant %d: different theta series, and those of forms with N = 2'%p,(len(theta),sum(theta.values())),(classes,1))
# ---------- 8. the whole group and one genus ----------
BASIS=[(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
def reflect(v,r):
    k=Fraction(2*mink(v,r),q4(r)); return tuple(a-k*b for a,b in zip(v,r))
GENS=[((0,1,-1,0),[[G(-1),G(0)],[G(1),G(1)]]),((0,0,1,-1),[[G(-1),G(0,1)],[G(0),G(-1)]]),
      ((0,0,0,1),[[G(-1),G(-1,1)],[G(0),G(0,-1)]]),((1,-1,-1,-1),[[G(-1),G(0)],[G(0,-2),G(-1)]])]
for r,h in GENS:
    need(det(h).norm()==1,'determinant is no unit')
    for K in BASIS:
        Kbar=(K[0],K[1],K[2],-K[3])
        need(reflect(Phi(*K),r)==Phi(*M2K(mmul(mmul(h,K2M(Kbar)),star(h)))),(r,K))
close('the four reflections of Proposition 12 are K -> g conj(K) g* on a basis')
K1=K2M((1,7,0,0)); K2=[[G(3),G(-1,-1)],[G(-1,1),G(3)]]
for k,s,d in ((3,[[G(-4,-2),G(-1)],[G(2,-3),G(1,1)]],G(0,-9)),(5,[[G(-8,-2),G(-1)],[G(1,-2),G(3,-1)]],G(-25))):
    P=mmul(mmul(s,K1),star(s))
    check('S_%d K_1 S_%d* = %d K_2 with the stated determinant'%(k,k,k*k),(meq(P,[[z*G(k*k) for z in row] for row in K2]),det(s)==d),(True,True))
check('Phi(K_1), Phi(K_2)',(Phi(1,7,0,0),Phi(3,3,-1,-1)),((8,1,0,-7),(4,1,0,-1)))
check('N = 2 for K_1 and not for K_2',(crit_herm((1,7,0,0)),crit_herm((3,3,-1,-1))),(True,False))

print()
print(CHECKS, "checks,", FAILURES, "failures")
sys.exit(1 if FAILURES else 0)
