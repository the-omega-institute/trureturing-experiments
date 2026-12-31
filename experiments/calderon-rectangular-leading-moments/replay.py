#!/usr/bin/env python3
from math import gcd
from itertools import product
def add(x,y,m=None):
    z=(x[0]+y[0],x[1]+y[1]);return tuple(t%m for t in z) if m else z
def neg(x,m=None):return add((-x[0],-x[1]),(0,0),m)
def scale(x,c,m=None):
    z=(x[0]*c,x[1]*c);return tuple(t%m for t in z) if m else z
def mul(x,y,T,N,m=None):
    a,b=x;c,d=y
    z=(a*c-N*b*d,a*d+b*c+T*b*d)
    return tuple(t%m for t in z) if m else z
def inv(x,T,N,m):
    a,b=x;iv=pow((a*a+T*a*b+N*b*b)%m,-1,m)
    return ((a+T*b)*iv%m,-b*iv%m)
def ppow(x,j,T,N,m):
    r=(1,0)
    while j:
        if j&1:r=mul(r,x,T,N,m)
        x=mul(x,x,T,N,m);j//=2
    return r
def vp(x,p):
    if x==0:return 10**9
    n=0
    while x%p==0:n+=1;x//=p
    return n
def vpair(x,p):return min(vp(x[0],p),vp(x[1],p))
def moments(p,k,T,N,m,jmax):
    P=p**k;H=[(0,0)]*jmax
    for x,y in product(range(1,P+1),repeat=2):
        if x%p==0 and y%p==0:continue
        z=inv((x,y),T,N,m);w=(1,0)
        for j in range(jmax):
            w=mul(w,z,T,N,m);H[j]=add(H[j],w,m)
    return H
def rectangle_unit(p,T,N,m,A,B,C,D):
    # Literal factor product, strip simultaneous rational p factors individually.
    def factors(xs,ys):
        P=(1,0);v=0
        for x,y in product(xs,ys):
            while x%p==0 and y%p==0:x//=p;y//=p;v+=1
            P=mul(P,(x,y),T,N,m)
        return P,v
    n,nv=factors(range(A-C+1,A+1),range(B-D+1,B+1))
    d,dv=factors(range(1,C+1),range(1,D+1))
    return mul(n,inv(d,T,N,m),T,N,m),nv-dv
def actual_Q(p,k,T,N,m,A,B,C,D):
    P=p**k;L=P//p
    r,v=rectangle_unit(p,T,N,m,P*A,P*B,P*C,P*D)
    s,w=rectangle_unit(p,T,N,m,L*A,L*B,L*C,L*D)
    assert v==w
    return mul(r,inv(s,T,N,m),T,N,m)
def expected_leading(p,k,T,N,m,A,B,C,D,H):
    P=p**k
    h=(A-C,B-D);g=add(h,(C-1,D-1))
    f=add(scale(H[0],P,m),scale(mul(H[1],g,T,N,m),-P*P*pow(2,-1,m),m),m)
    return scale(mul(h,f,T,N,m),C*D,m)
def moment_lift(p,k,T,N):
    P=p**k;m=p**(2*k+2)
    H=moments(p,k,T,N,m,4);base=moments(p,1,T,N,m,4)
    assert vpair(H[0],p)>=2*k and vpair(H[1],p)>=2*k-1
    if k>1:
        n=p**(k-1)
        e2=scale(base[1],n*n,m)
        e1=add(scale(base[0],n*n,m),scale(mul((1,1),base[1],T,N,m),-p*n*n*(n-1)//2,m),m)
        assert vpair(add(H[0],neg(e1,m),m),p)>=2*k+1
        assert vpair(add(H[1],neg(e2,m),m),p)>=2*k
        c2=(base[1][0]//p%p,base[1][1]//p%p)
        xi=add((base[0][0]//p**2%p,base[0][1]//p**2%p),scale(mul((1,1),c2,T,N,p),pow(2,-1,p),p),p)
        assert (H[0][0]//p**(2*k)%p,H[0][1]//p**(2*k)%p)==xi
    return H
def finite_log(p,k,T,N,m,A,B,C,D,Jmax):
    P=p**k
    H=moments(p,k,T,N,m,Jmax)
    h=(A-C,B-D)
    L=(0,0)
    for j in range(1,Jmax+1):
        v=vp(j,p);e=k*j-v
        if pow(p,e)>=m:continue
        dm=(0,0)
        for x,y in product(range(C),range(D)):
            dm=add(dm,add(ppow(add((x,y),h),j,T,N,m),neg(ppow((x,y),j,T,N,m),m),m),m)
        coeff=(-1 if j%2==0 else 1)*p**e*pow(j//p**v,-1,m)
        L=add(L,scale(mul(H[j-1],dm,T,N,m),coeff,m),m)
    return L
def ceil_log(p,m):
    e=0;q=1
    while q<m:q*=p;e+=1
    return e
def bound(p,k,T,N,A,B,C,D):
    P=p**k
    return 2+C*D*(P*P-(P//p)**2)*ceil_log(p,P*(A+B*(N+1)))
def exact_units(p,k,T,N,A,B,C,D):
    P=p**k
    def ep(xs,ys):
        q=(1,0)
        for x,y in product(xs,ys):
            if x%p==0 and y%p==0:continue
            q=mul(q,(x,y),T,N)
        return q
    return ep(range(P*(A-C)+1,P*A+1),range(P*(B-D)+1,P*B+1)),ep(range(1,P*C+1),range(1,P*D+1))
# Distinct quadratic orders / bases and inert primes, exact modular integer arithmetic.
momchecks=0;quotchecks=0;sharp=0;cancel=0
for p in [7,11,13]:
    for T,N in [(0,1),(1,1),(1,2),(1,3),(2,2),(-2,2),(3,5)]:
        if T*T-4*N>=0 or pow((T*T-4*N)%p,(p-1)//2,p)!=p-1:continue
        for k in ([1,2] if p==7 else [1]):
            moment_lift(p,k,T,N);momchecks+=1
            m=p**(4*k);H=moments(p,k,T,N,m,2)
            for A,B,C,D in [(1,1,1,1),(2,1,1,1),(3,2,2,1),(2,3,1,2),(p+1,1,1,1)]:
                if k==2 and A>3:continue
                Q=actual_Q(p,k,T,N,m,A,B,C,D);dQ=add(Q,(-1,0),m)
                pred=expected_leading(p,k,T,N,m,A,B,C,D,H)
                assert dQ==pred,(p,k,T,N,A,B,C,D,dQ,pred)
                quotchecks+=1
                v=vpair(dQ,p)
                if v==3*k:sharp+=1
                if v>3*k and (A>C or B>D):cancel+=1
print(dict(moment_lifts=momchecks,quotient_controls=quotchecks,sharp_leading=sharp,cancel_controls=cancel))
# Fully bounded cancellation algorithm; independently exact products and unreduced integer norm bound.
exact=0
for p,k,T,N,A,B,C,D in [(7,1,0,1,1,1,1,1),(7,1,0,1,2,1,1,1),(7,1,0,1,8,1,1,1),(7,1,2,2,2,1,1,1),(7,1,1,3,2,1,1,1)]:
    Bnd=bound(p,k,T,N,A,B,C,D);m=p**Bnd
    num,den=exact_units(p,k,T,N,A,B,C,D)
    diff=add(num,neg(den))
    exact_val=vpair(diff,p)
    Q=actual_Q(p,k,T,N,m,A,B,C,D)
    dQ=add(Q,(-1,0),m)
    L=finite_log(p,k,T,N,m,A,B,C,D,2*Bnd-1)
    if diff==(0,0):
        assert L==(0,0) and dQ==(0,0)
    else:
        assert exact_val<Bnd and vpair(dQ,p)==exact_val and vpair(L,p)==exact_val
        assert add(L,neg(dQ),p**(exact_val+1))==(0,0)
    exact+=1;print(dict(p=p,k=k,T=T,N=N,A=A,B=B,C=C,D=D,bound=Bnd,valuation=None if diff==(0,0) else exact_val))
# CM-lattice basis obstruction and generic sharp witness.
for T,N,expected in [(0,1,(1,6)),(2,2,(3,3))]:
    p=7;k=2;m=p**(3*k+1);H=moments(p,k,T,N,m,2)
    Q=actual_Q(p,k,T,N,m,2,1,1,1)
    dq=add(Q,(-1,0),m)
    assert vpair(dq,p)==3*k
    coeff=(dq[0]//p**(3*k)%p,dq[1]//p**(3*k)%p)
    assert coeff==expected
    print(dict(T=T,N=N,leading=coeff,physical=((coeff[0]+T//2*coeff[1])%7,coeff[1])))
print("RESULT PASS",exact)
