from fractions import Fraction as F
from math import gcd
def val(a,p):
    a=F(a)
    if a==0:return 10**12
    t=0
    n=abs(a.numerator);d=a.denominator
    while n%p==0:n//=p;t+=1
    while d%p==0:d//=p;t-=1
    return t
def poly(c,x):
    out=0
    for u in reversed(c):out=out*x+u
    return out
def der(c):return [i*c[i] for i in range(1,len(c))]
def hensel_shift(p,a,e,c,r,D0,b,M):
    # t = a^D0 * b^e. Select a shift D with D=D0 mod e.
    target=F(a)**D0*b**e
    s=val(poly(der(c),r),p)
    assert poly(c,r)==0 and s<10**12 and s>=0
    h0=val(poly(c,r+D0),p)
    assert h0<10**12
    N=max(1,h0+1)
    step=e*p**N
    D=D0+step
    while val(F(a)**((D-D0)//e)/b,p) < 2*s+M+3: D+=step
    y=F(a)**((D-D0)//e)/b
    assert val(y,p)>2*s
    assert val(poly(c,r+D),p)==h0
    # Hensel on z, where n = r + p^(s+1)*z, normalized to a unit derivative.
    def g(z):
        n=r+p**(s+1)*z
        return F(poly(c,n)-y*poly(c,n+D),p**(2*s+1))
    h=val(y,p)+h0
    K=h+M+abs(val(target,p))+5
    z=0
    pp=1
    for j in range(K):
        hits=[z+pp*i for i in range(p) if val(g(z+pp*i),p)>=j+1]
        assert len(hits)==1
        z=hits[0];pp*=p
    n=r+p**(s+1)*z
    if n<1:n+=p**(s+1)*pp
    assert poly(c,n)!=0 and poly(c,n+D)!=0
    ratio=F(a)**D*F(poly(c,n+D),poly(c,n))**e
    assert val(ratio-target,p)>=M
    return K
cases=[(2,2,1,[0,1],0),(3,-3,2,[0,-1,1],0),(5,25,3,[0,5,1],0),(2,-4,3,[0,4,1],0),(7,7,2,[-2,1],2),(3,3,4,[0,9,3,1],0)]
rows=digits=0
for p,a,e,c,r in cases:
    for D0 in [3,5]:
        for b in [F(1),F(-2),F(1,p),F(p)]:
            digits+=hensel_shift(p,a,e,c,r,D0,b,6)
            rows+=1
# p-unit a and e=1 ratio approximation, using CRT on coprime p-1.
for p,a,c,r in [(2,3,[0,2,1],0),(3,-2,[0,3,1],0),(5,2,[-2,1],2)]:
    for t in [F(7),F(-2),F(1,p),F(p**2)]:
        j=12
        M=25
        mod=p**M
        m=(r+p**j)%mod
        n=(r+int(t*p**j))%mod
        d=p-1
        m+=mod*((-m)*pow(mod,-1,d)%d) if d>1 else 0
        n+=mod*((-n)*pow(mod,-1,d)%d) if d>1 else 0
        # Avoid huge exponent expansion: compare a^(n-m) modulo a sufficient p-power.
        assert poly(c,m)!=0
        e0=val(F(poly(c,n),poly(c,m)),p)
        rr=F(poly(c,n),poly(c,m))/p**e0 if e0>=0 else F(poly(c,n),poly(c,m))*p**(-e0)
        assert val(rr,p)==0
        aa=pow(a,n-m,p**20)
        approx=F(aa)*rr*(F(p)**e0)
        assert val(approx-t,p)>=6
        rows+=1
print('exact rational approximation rows',rows,'Hensel digits',digits)
# Exhaust finite unit quotient Q_p^*/(Q_p^*)^e using sufficient unit moduli.
classes=0
for p in [2,3,5,7]:
    for e in range(1,9):
        K=val(e,p)+(2 if p==2 else 1)
        N=p**K
        U=[u for u in range(1,N) if gcd(u,p)==1]
        E={pow(u,e,N) for u in U}
        for d in range(1,6):
            for u in U[:12]:
                generated=set()
                v=1
                for j in range(e*len(U)):
                    generated.update(((j*d)%e,v*h%N) for h in E)
                    v=v*u%N
                assert (len(generated)==e*len(U))==(gcd(e,p*(p-1))==1 and gcd(e,d)==1)
                classes+=1
print('finite quotient controls',classes)
