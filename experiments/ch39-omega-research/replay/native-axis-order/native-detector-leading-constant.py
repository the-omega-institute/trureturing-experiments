"""Exact finite three-square counts and the convergent ball-density product."""
from math import gcd, isqrt, log, pi, sqrt


def primes_through(limit):
    flags=bytearray([1])*(limit+1)
    flags[:2]=bytes(2)
    for p in range(2,isqrt(limit)+1):
        if flags[p]:
            flags[p*p::p]=bytes((limit-p*p)//p+1)
    return [p for p in range(2,limit+1) if flags[p]]


def masks(bound,primes):
    allowed=bytearray([1])*(bound+1)
    for p in primes:
        if p>bound:
            break
        if p%4==3:
            allowed[p::p]=bytes(bound//p)
    return allowed


def radial_counts(bound):
    counts=[0]*(bound+1)
    for a in range(isqrt(bound//3)+1):
        for b in range(a,isqrt((bound-a*a)//2)+1):
            for c in range(b,isqrt(bound-a*a-b*b)+1):
                if gcd(a,b,c)!=1:
                    continue
                perm=1 if a==c else 3 if a==b or b==c else 6
                counts[a*a+b*b+c*c]+=perm*2**sum(x!=0 for x in (a,b,c))
    return counts


def jacobi(n,p):
    if n%p==0:
        return 0
    return 1 if pow(n%p,(p-1)//2,p)==1 else -1


def verify(radius=120):
    bound=radius*radius
    primes=primes_through(max(bound,100000))
    allowed=masks(bound,primes)
    counts=radial_counts(bound)
    for d in range(1,bound+1):
        if not allowed[d] or d%4==0 or any(d%(p*p)==0 for p in primes if p<=isqrt(d)):
            continue
        for m in range(1,isqrt(bound//d)+1,2):
            if not allowed[m]:
                continue
            numerator=counts[d]*m
            denominator=1
            for p in primes:
                if p>m:
                    break
                if m%p==0:
                    numerator*=p-jacobi(-4*d,p)
                    denominator*=p
            assert numerator==denominator*counts[d*m*m]
    constant=6/pi
    for p in primes:
        if p%4==1:
            constant*=1+1/(p*(p+1))
        if p%4==3:
            constant/=sqrt(1-1/(p*p))
    print("Euler product through",primes[-1],constant)
    for b in (10,25,50,100,radius):
        n=sum(k for q,k in enumerate(counts[:b*b+1]) if allowed[q])
        print("radius, ambiguous primitive signed normals, scaled count",b,n,n*sqrt(log(b))/b**3)


if __name__=="__main__":
    verify()
