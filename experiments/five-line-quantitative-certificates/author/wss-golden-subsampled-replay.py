from collections import Counter
from math import gcd
def mul(x,y,m):
    u,v=x; a,b=y
    return ((u*a+5*v*b)%m,(u*b+v*a)%m)
def pw(x,n,m):
    y=(1,0)
    while n:
        if n&1:y=mul(y,x,m)
        x=mul(x,x,m); n//=2
    return y
def fib(n):
    a,b=0,1
    for _ in range(n):a,b=b,a+b
    return a
def val(x,p):
    assert x
    k=0
    while x%p==0:x//=p;k+=1
    return k
def prime(p):return p>1 and all(p%i for i in range(2,int(p**.5)+1))
panels=powers=tests=critical=regular=0
for p,extra in [(p,j) for p in (3,7,11,13,17,19) for j in (1,2)]:
    # Determine rank from the scalar Fibonacci recurrence, independently
    a,b=1,1; rank=1
    while a%p:
        a,b=b,(a+b)%p;rank+=1
    r=rank//gcd(rank,2);d=val(fib(rank),p)+extra; step=p**extra
    for s in range(1,7):
        m=p**s;D=min(s,d);h=s-D;M=p**h
        if r*M>150000 or m>3000000:break
        g=pw((pow(2,-1,m),pow(2,-1,m)),4*step,m)
        f=fib(2*step-1)%m;u=fib(2*step)%m;v=(f+u)%m
        # Literal independent recurrence-based trace values and actual group powers
        actual=Counter();actualbranches=Counter();point=(1,0);F0,F1=0,1
        for k in range(r*M):
            t=(2*point[0]-2)%m
            assert t==5*F0*F0%m;tests+=1
            actual[t]+=1; actualbranches[t%p]+=1
            point=mul(point,g,m)
            assert point!=(1,0) or k==r*M-1;tests+=1
            F0,F1=(f*F0+u*F1)%m,(u*F0+v*F1)%m
            powers+=1
        assert point==(1,0);tests+=1
        exp=Counter();seen=set();j=M*pow(M,-1,r)% (M*r) if r>1 else 0
        if r==1:j=0
        # Compute unique order-dividing-r branch centers by exact powering.
        for k in range(r):
            z=pw(g,k,p)
            zinv=(z[0],-z[1]%p)
            if z in seen:continue
            seen|={z,zinv}
            if z==zinv:
                critical+=1;eps=1 if z==(1,0) else -1
                assert z==(eps%p,0);tests+=1
                n=max(0,s-2*D);center=(2*eps-2)%m
                exp[center]=p**(h-(n+1)//2)
                if n:
                    qr={i*i%p for i in range(1,p)}
                    # W-to-t via enumerating scalar sign neighbourhood,
                    # rather than iterating actual norm-one orbit or square inputs.
                    for t in range(center%p,m,p):
                        if t==center:continue
                        w=((t+2)**2-4)*pow(20,-1,m)%m
                        if not w:continue
                        v=val(w,p)
                        if v<2*D or (v-2*D)%2 or w//p**v%p not in qr:continue
                        b=(v-2*D)//2
                        exp[t]=2*p**(h-n+b)
            else:
                regular+=1;zeta=pw(g,j*k,m)
                assert pw(zeta,r,m)==(1,0);tests+=1
                center=(2*zeta[0]-2)%p**D
                for t in range(center,m,p**D):exp[t]=2
        assert actual==exp,(p,s,rank,d,actual,exp);tests+=1
        assert len(actualbranches)==(r+1+(r%2==0))//2;tests+=1
        assert sum(exp.values())==r*M;tests+=1
        panels+=1
print(dict(panels=panels,actual_powers=powers,exact_assertions=tests,critical_classes=critical,regular_pairs=regular))
