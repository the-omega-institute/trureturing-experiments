"""Exact replay: second-kind Lucas all-prime decision and dyadic density.
Finite fixtures check actual normalized matrices and residue ball arithmetic.
The universal density statements rely on accompanying analytic proof, not sampling.
"""
from fractions import Fraction as F
from itertools import product
from math import lcm

def val(x,p=2):
    x=F(x)
    if not x:return 10**9
    a,b=abs(x.numerator),x.denominator;r=0
    while a%p==0:a//=p;r+=1
    while b%p==0:b//=p;r-=1
    return r
def mm(A,B):return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def mv(A,x):return [sum(A[i][k]*x[k] for k in range(2)) for i in range(2)]
def rw(x,A):return [sum(x[k]*A[k][i] for k in range(2)) for i in range(2)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def det(A):return A[0][0]*A[1][1]-A[0][1]*A[1][0]
def inv(A):return [[F(A[1][1],det(A)),F(-A[0][1],det(A))],[F(-A[1][0],det(A)),F(A[0][0],det(A))]]
def mp(A,j):
    if j<0:A=inv(A);j=-j
    R=[[1,0],[0,1]]
    while j:
        if j&1:R=mm(R,A)
        A=mm(A,A);j//=2
    return R
def residue(x,m):
    x=F(x);return x.numerator*pow(x.denominator,-1,m)%m
def modmat(A,m):return [[residue(x,m) for x in row] for row in A]
def mpmod(A,j,m):
    R=[[1,0],[0,1]];A=modmat(A,m)
    while j:
        if j&1:R=modmat(mm(R,A),m)
        A=modmat(mm(A,A),m);j//=2
    return R

def order(A,m):
    I=[[1,0],[0,1]];R=I;n=0
    while True:
        R=modmat(mm(R,A),m);n+=1
        if R==I:return n
def seq(a,b,n):
    V=[2,a]
    for _ in range(2,n+1):V.append(a*V[-1]+b*V[-2])
    return V
def normalized(a,b,p):
    B=val(b,p);t=(a*a+2*b)//p**B;d=(b*b)//p**(2*B)
    assert t*p**B==a*a+2*b and d*p**(2*B)==b*b and val(d,p)==0
    M=[[t,-d],[1,0]];w=[t,2];wm=mv(M,w)
    den=det([w,wm]);assert den!=0
    v0=a;v1=F(a**3+3*a*b,p**B)
    l=[[0,1],[F(v0*wm[1]-v1*w[1],den),F(w[0]*v1-wm[0]*v0,den)]]
    c=min(val(z,p) for z in w);x=[F(z,p**c) for z in w]
    D=max(0,-min(val(z,p)for r in l for z in r));L=[[z*p**D for z in rr]for rr in l]
    h=order(M,p*p);e=val(det([x,mv(mp(M,h),x)]),p)
    X=[mv(mp(M,i),x)for i in range(h)]
    W=[[val(dot(lr,xx),p)for xx in X]for lr in L]
    return B,M,x,L,c,D,h,e,X,W
def chart(x,p):
    j=0 if val(x[0],p)==0 else 1
    assert val(x[j],p)==0
    return j,F(x[1-j],x[j])
def ball(B,M,L,h,e,X,W,t,i,r,s,j):
    k=(i+j)%h;Delta=W[s][k]-W[r][i]
    assert B*j+Delta==t
    N=rw(L[s],mp(M,j));D=L[r];z=det([N,D])
    if not z:return None
    d=e+val(z)-W[s][k]-W[r][i]
    y=F(dot(N,X[i]),dot(D,X[i]))/F(2)**Delta
    assert val(y)==0 and d>=1
    return d,residue(y,2**d)
# Explicit published-defect and dyadic nondensity fixtures.
for n,z in enumerate(seq(15,-54,60)):
    if n:assert z==9**n+6**n and val(z,3)==n
for n,z in enumerate(seq(4,4,60)):
    if n:assert val(z)==n+1
# Normalize actual recurrence and verify all residue-level orbit bijections.
normal=orbits=projective=0
fixtures=[(2,2,2),(4,4,2),(2,4,2),(6,-4,2),(4,-2,2),(-20,-30,2),(9,-18,3),(3,9,3),(5,5,5),(7,1,7)]
for a,b,p in fixtures:
    B,M,x,L,c,D,h,e,X,W=normalized(a,b,p)
    V=seq(a,b,90)
    for m in range(40):
        xx=mv(mp(M,m),x)
        for s in (0,1):
            vv=F(dot(L[s],xx))*F(p)**(B*m+c-D)
            assert vv==V[2*m+s];normal+=1
    for i in range(min(h,8)):
        xx=X[i];j,z=chart(xx,p)
        for depth in (1,2,3):
            vals=set()
            for k in range(p**depth):
                q=mv(mpmod(M,i+h*k,p**(e+depth)),x);jj,y=chart(q,p)
                assert jj==j and val(y-z,p)>=e
                vals.add(residue((y-z)/p**e,p**depth));orbits+=1
                if k:
                    assert val(det([xx,q]),p)==e+val(k,p);projective+=1
            assert len(vals)==p**depth
# Exact dyadic density certificate: cutoff 2 suffices. Check every
# valuation mod 16 (not merely sample target values).
B,M,x,L,c,D,h,e,X,W=normalized(2,2,2)
assert (B,M,x,L,h,e,W)==(1,[[4,-1],[1,0]],[2,1],[[0,1],[1,-1]],4,3,[[0,1,0,1],[0,0,0,0]])
cutoff=2;K=cutoff+2*max(sum(W,[]))+1;T=lcm(h,order(M,2**K));assert K==5 and T==16
coverage=images=0
for t in range(B*T):
    ims=[]
    for r,s,i,k in product(range(2),range(2),range(h),range(h)):
        Delta=W[s][k]-W[r][i]
        if (t-Delta)%B:continue
        j=(t-Delta)//B
        if (i+j)%h!=k:continue
        im=ball(B,M,L,h,e,X,W,t,i,r,s,j)
        if im and im[0]<=cutoff:ims.append(im)
        # Check actual ratios within this image on independent deep orbit controls.
        if im:
            for u in range(5):
                m=i+h*(u+max(0,-j)+1);xx=mv(mp(M,m),x)
                v=F(dot(rw(L[s],mp(M,j)),xx),dot(L[r],xx))/F(2)**Delta
                assert val(v)==0 and residue(v,2**im[0])==im[1]
                images+=1
    for z in (1,3):
        assert any(z%2**d==y for d,y in ims);coverage+=1
# Exact odd p=3 bad-prime positive fixture α=3, β=6:
# V_n=3^n(1+2^n), q residue order 2. Construct arbitrary low-depth
# prescribed ratio unit/valuation using analytic inverse congruences.
odd=0
for t in range(-2,3):
    for unit in (1,2,4,5,7,8):
        # Choose even shift j>t+2 with 3∤j. For odd n=1+2m,
        # u=2^n mod 3^K ranges through all residues ≡-1 mod3.
        j=max(2,t+4)
        if j%2:j+=1
        while j%3==0:j+=2
        q=2**j;z=F(3)**(j-t)/unit
        # (1+u)/(1+q u)=z, solve exactly u=(z-1)/(1-zq).
        u=(z-1)/(1-z*q);assert val(1+u,3)>=1
        K3=j-t+5;mod=3**K3;target=residue(u,mod)
        # 2 is primitive modulo powers of 3; direct finite power scan.
        power=2%mod;n=1
        while power!=target:
            power=power*4%mod;n+=2
            assert n<=2*3**(K3-1)+1
        num=(1+pow(2,n+j,mod))%mod;den=(1+pow(2,n,mod))%mod
        ratio=F(3)**j*F(num,den)
        assert val(ratio,3)==t and val(ratio-F(3)**t*unit,3)>=t+3
        odd+=1
print(f"PASS 60 published-error and 60 dyadic-nondense valuations; {normal} exact normalized values, {orbits} orbit residues, {projective} projective LTE; {coverage} exhaustive dyadic unit classes, {images} actual image controls; {odd} odd bad-prime inverse-congruence targets.")
