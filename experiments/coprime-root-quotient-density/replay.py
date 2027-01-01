from fractions import Fraction as F
from math import gcd,lcm
def val(a,p):
    a=F(a)
    if not a:return 10**12
    n=abs(a.numerator);d=a.denominator;k=0
    while n%p==0:n//=p;k+=1
    while d%p==0:d//=p;k-=1
    return k
def imod(a,N):
    a=F(a);return a.numerator*pow(a.denominator,-1,N)%N
def one(p,a,n,m,T,R=6):
    # P(x)=x^n (x-1)^m, denominator root 0, numerator root 1.
    P=lambda x:x**n*(x-1)**m
    c=(-1)**m;D0=1
    sn=val(n,p)
    C=F(T)*c/F(a)**D0
    delta=C**pow(m,-1,n)
    while val(delta,p)<2*sn+2:delta*=p**n
    M=val(delta,p)+2*sn+2
    MP=p**M
    residue=(1+imod(delta,MP))%MP
    D=residue
    while D%n!=D0%n:D+=MP
    if D<=1:D+=lcm(MP,n)
    assert D%n==D0%n and val(F(D-1)/delta-1,p)>2*sn
    while True:
        alpha=F(a)**D*P(D)/(c*T)
        assert val(alpha,p)%n==0
        h=val(alpha,p)//n
        if h>2*sn+val(P(D),p)+4:break
        D+=lcm(MP,n)
    B=alpha/F(p)**(h*n)
    # z = (unit part of u); U_0(u)=(1-u)^m.
    def G(z):
        u=p**h*z
        return z**n*(1-u)**m-B*F(P(D+u),P(D))
    z0=next(z for z in range(1,p**(2*sn+1)) if z%p and val(G(z),p)>2*sn)
    def H(w):return G(z0+p**(sn+1)*w)/p**(2*sn+1)
    K=R+abs(val(T,p))+5
    w=0;pp=1
    for i in range(K):
        hits=[w+j*pp for j in range(p) if val(H(w+j*pp),p)>=i+1]
        assert len(hits)==1
        w=hits[0];pp*=p
    z=z0+p**(sn+1)*w
    u=p**h*z
    assert u>1 and P(u)!=0 and P(u+D)!=0
    ratio=F(a)**D*F(P(u+D),P(u))
    assert val(ratio-T,p)>=R
    return D,K
rows=digits=0;largest=0
for p,a,n,m in [(2,2,2,3),(2,-4,3,2),(3,3,3,2),(3,-3,2,3),(5,5,2,3)]:
    for T in [F(1),F(-1),F(2),F(1,p),F(p),F(3,7)]:
        D,K=one(p,a,n,m,T)
        rows+=1;digits+=K;largest=max(largest,D)
print('multiple-root exact shifts',rows,'Hensel digits',digits,'max D',largest)
