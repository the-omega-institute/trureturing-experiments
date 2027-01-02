"""Exact finite verification controls for arbitrary-seed order-two all-prime quotient decision. The infinite theorem is the accompanying proof."""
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
def seq(a,b,c0,c1,n):
    V=[c0,c1]
    for _ in range(2,n+1):V.append(a*V[-1]+b*V[-2])
    return V
def normalized(a,b,c0,c1,p):
    B=val(b,p);t=(a*a+2*b)//p**B;d=(b*b)//p**(2*B)
    assert t*p**B==a*a+2*b and d*p**(2*B)==b*b and val(d,p)==0
    M=[[t,-d],[1,0]];w=[F(a*c1+b*c0,p**B),c0];wm=mv(M,w)
    den=det([w,wm]);assert den!=0
    v0=c1;v1=F((a*a+b)*c1+a*b*c0,p**B)
    l=[[0,1],[F(v0*wm[1]-v1*w[1],den),F(w[0]*v1-wm[0]*v0,den)]]
    c=min(val(z,p) for z in w);x=[F(z)*F(p)**(-c) for z in w]
    D=max(0,-min(val(z,p)for r in l for z in r));L=[[z*p**D for z in rr]for rr in l]
    h=order(M,p*p);e=val(det([x,mv(mp(M,h),x)]),p)
    X=[mv(mp(M,i),x)for i in range(h)]
    W=[[val(dot(lr,xx),p)for xx in X]for lr in L]
    return B,M,x,L,c,D,h,e,X,W
def chart(x,p):
    j=0 if val(x[0],p)==0 else 1
    assert val(x[j],p)==0
    return j,F(x[1-j],x[j])
def ball(B,M,L,h,e,X,W,t,i,r,s,j,p):
    k=(i+j)%h;Delta=W[s][k]-W[r][i]
    assert B*j+Delta==t
    N=rw(L[s],mp(M,j));D=L[r];z=det([N,D])
    if not z:return None
    d=e+val(z,p)-W[s][k]-W[r][i]
    y=F(dot(N,X[i]),dot(D,X[i]))/F(p)**Delta
    assert val(y,p)==0 and d>=1
    return d,residue(y,p**d)

def has_zero(xi,L,e,p):
    z=[-L[1],L[0]];c=min(val(zv,p)for zv in z);z=[zv*F(p)**(-c)for zv in z]
    return val(det([xi,z]),p)>=e
fixtures=[
 # a,b,c0,c1,p, zero-incidence (for equal-slope distinct two-component)
 (5,-6,-3,-10,5,True),(5,-6,3,8,5,False),
 (9,-18,-3,-6,3,True),(27,-72,-3,12,3,False),
 (4,-3,-8,-6,2,True),(2,2,-4,-2,2,False),
 (2,2,2,2,2,False),(4,4,2,4,2,False),
 (1,1,3,2,5,True),(2,2,0,1,2,True)
]
normal=orbit=inc=0
for a,b,c0,c1,p,z_expected in fixtures:
    B,M,x,L,c,D,h,e,X,W=normalized(a,b,c0,c1,p)
    V=seq(a,b,c0,c1,84)
    assert any(has_zero(xi,l,e,p) for xi in X for l in L)==z_expected
    inc+=1
    for m in range(40):
        xx=mv(mp(M,m),x)
        for s in (0,1):
            assert F(dot(L[s],xx))*F(p)**(B*m+c-D)==V[2*m+s];normal+=1
    for i in range(min(h,6)):
        xi=X[i];j,z=chart(xi,p)
        for depth in (1,2):
            residues=set()
            for k in range(p**depth):
                xx=mv(mpmod(M,i+h*k,p**(e+depth)),x);jj,y=chart(xx,p)
                assert jj==j and val(y-z,p)>=e
                residues.add(residue((y-z)/p**e,p**depth));orbit+=1
            assert len(residues)==p**depth
# Direct arbitrary-seed zero-free dyadic dense fixture a=b=2, seeds -4,-2.
B,M,x,L,c,D,h,e,X,W=normalized(2,2,-4,-2,2)
assert (B,h,e,W)==(1,4,3,[[1,0,1,0],[0,0,0,0]])
cut=2;K=cut+2*max(sum(W,[]))+1;T=lcm(h,order(M,2**K));assert T==16
covers=imchecks=0
for t in range(B*T):
    ims=[]
    for r,s,i,k in product(range(2),range(2),range(h),range(h)):
        delta=W[s][k]-W[r][i]
        if (t-delta)%B:continue
        j=(t-delta)//B
        if (i+j)%h!=k:continue
        im=ball(B,M,L,h,e,X,W,t,i,r,s,j,2)
        if im and im[0]<=cut:ims.append(im)
        if im:
            for k2 in range(4):
                m=i+h*(k2+max(0,-j)+1);xx=mv(mp(M,m),x)
                y=F(dot(rw(L[s],mp(M,j)),xx),dot(L[r],xx))/F(2)**delta
                assert val(y)==0 and residue(y,2**im[0])==im[1];imchecks+=1
    for v in (1,3):
        assert any(v%2**dep==z for dep,z in ims);covers+=1
# Arbitrary-seed zero-free bad-prime negative case roots24,3:
# x_n=3^n(8^n-4), valuations odd for all n; no val1 ratio.
B,M,x,L,c,D,h,e,X,W=normalized(27,-72,-3,12,3)
for n,v in enumerate(seq(27,-72,-3,12,80)):
    assert val(v,3)==n+int(n%2==0)
for r,s,i,k in product(range(2),range(2),range(h),range(h)):
    delta=W[s][k]-W[r][i]
    assert (1-delta)%B or (i+(1-delta)//B)%h!=k
# B=0 actual value balls, independent of projective chart:
# finite original recurrence periods modulo p^k, verify all elements
# of a neighborhood of zero in these genuine non-Lucas fixtures.
values=0
for a,b,c0,c1,p,e0 in [(5,-6,-3,-10,5,1),(4,-3,-8,-6,2,3)]:
    for k in range(e0,e0+4):
        mod=p**k;cur=(c0%mod,c1%mod);start=cur;seen=set()
        while True:
            seen.add(cur[0]);cur=(cur[1],(a*cur[1]+b*cur[0])%mod)
            if cur==start:break
        assert set(range(0,mod,p**e0))<=seen;values+=mod//p**e0
# Arbitrary-seed B>0 zero-branch actual inverse targets:
# x_n=3^n(2^n-4). Even n => 2^n traverses the 1 mod3 subgroup.
odd=0
for t in range(-2,3):
    for u in (1,2,4,5,7,8):
        j=max(1,t+3)
        if j%2==0:j+=1
        z=F(3)**(j-t)/u
        target=(4-4*z)/(1-z*2**j);assert val(target-1,3)>=1
        K3=j-t+5;mod=3**K3;tar=residue(target,mod)
        n=0;w=1
        while w!=tar:
            n+=2;w=w*4%mod
            assert n<2*3**(K3-1)
        num=(pow(2,n+j,mod)-4)%mod;den=(pow(2,n,mod)-4)%mod
        ratio=F(3)**j*F(num,den)
        assert val(ratio,3)==t and val(ratio-F(3)**t*u,3)>=t+3;odd+=1
# Repeated-root actual examples, including denominator non-integral d.
for c1 in (6,4,12):
    for n,v in enumerate(seq(6,-9,1,c1,40)):
        d=F(c1,3)-1
        assert v==3**n*(1+d*n)
        if c1==12:assert val(v,3)==n
# Verify explicit repeated-root inverse formula on all units and slopes.
repeated=0
for rho,p,c,d in [(3,3,F(1),F(1)),(3,3,F(1),F(1,3)),(3,2,F(1),F(1)),(2,3,F(1),F(1))]:
  r=-c/d
  assert val(r,p)>=0
  for t in range(-2,3):
    for v in range(1,p):
      u=F(p)**t*v
      if u==1:continue
      if val(rho,p)>0:
        j=max(1,(t+1)//val(rho,p)+1)
      else:
        K=max(0,val(u-1,p))+2;j=(p-1)*p**K
      z=F(j)/(u/F(rho)**j-1)
      assert z and val(z,p)>=0 and F(rho)**j*(1+F(j)/z)==u;repeated+=1
print(f"PASS {inc} exact zero-incidence fixtures; {normal} normalized values; {orbit} projective orbit residues; {covers} exhaustive unit classes plus {imchecks} actual Möbius image controls; {values} actual determinant-unit value residue controls; {odd} arbitrary-seed odd bad-prime inverse-congruence targets; {repeated} repeated-root inverse targets.")
