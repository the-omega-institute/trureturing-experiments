from math import gcd,isqrt
def prime(n): return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def terms(P,n):
    a,b=0,1; out=[a]
    for _ in range(n):
        a,b=b,P*b+a;out.append(a)
    return out
def rank(P,p):
    a,b=0,1
    for n in range(1,p*p+1):
        a,b=b,(P*b+a)%p
        if a==0:return n
    raise AssertionError
def period(P,q):
    a,b=0,1
    for n in range(1,q*q+1):
        a,b=b,(P*b+a)%q
        if (a,b)==(0,1):return n
    raise AssertionError
for P,q,p,r,t in [(8,31,311,8,64),(5,11,727,8,24)]:
    D=P*P+4
    assert prime(q) and prime(p) and (p-1)%q==0 and p!=2*q+1 and isqrt(D)**2!=D
    assert gcd(q,2*D)==1 and gcd(p,2*D)==1 and 2*q+1>P
    assert rank(P,p)==r and period(P,q)==t and t%r==0
    u=terms(P,3*t+r)
    assert u[r]%p==0 and all(u[i]%p!=0 for i in range(1,r))
    assert (u[t]%q,u[t+1]%q)==(0,1)
    assert all((u[i]%q,u[i+1]%q)!=(0,1) for i in range(1,t))
    assert all(u[i]%p==0 for i in range(r,3*t+r+1,t))
    print(P,q,p,r,t,u[r],u[r]//p)
assert not prime(63) and prime(23) and rank(5,23)==22 and 24%22!=0
# Sample instances of infinite CRT construction, without using samples to prove infinitude.
rows=0
for p in range(249,25001,248):
    if not prime(p):continue
    roots=[x for x in range(1,p) if (x*x+2)%p==0]
    assert len(roots)==2
    for x in roots:
        P=x+p*((8-x)*pow(p,-1,31)%31)
        if P<2:P+=31*p
        D=P*P+4
        assert P%31==8 and gcd(31,2*D)==1 and gcd(p,2*D)==1 and isqrt(D)**2!=D
        assert rank(P,p)==4 and period(P,31)==64
        rows+=1
print('CRT roots checked',rows)
