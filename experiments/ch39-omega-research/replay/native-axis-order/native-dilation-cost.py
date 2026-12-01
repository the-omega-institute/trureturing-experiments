"""Exact bounded-scale words made of primitive signed i- or j-legs, from a coordinate unit."""
from functools import cache
from itertools import product
from math import gcd, isqrt


def mul(p,q):
    a,b,c,d=p
    e,f,g,h=q
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)


def norm(q):
    return sum(x*x for x in q)


@cache
def legs_at(n):
    result=[]
    for a in range(1,isqrt(n-1)+1):
        t=isqrt(n-a*a)
        if not t or a*a+t*t!=n or gcd(a,t)!=1:
            continue
        for b in (t,-t):
            result.extend(((a,b,0,0),(a,0,b,0)))
    return result


@cache
def divisors(n):
    small=[k for k in range(1,isqrt(n)+1) if n%k==0]
    return [k for k in small if k>1]+[n//k for k in reversed(small) if n//k>max(small)]


@cache
def reconstruct(q):
    n=norm(q)
    if n==1:
        return (q,)
    for d in divisors(n):
        for leg in legs_at(d):
            a,b,c,h=leg
            raw=mul(q,(a,-b,-c,-h))
            if all(x%d==0 for x in raw):
                prefix=reconstruct(tuple(x//d for x in raw))
                if prefix:
                    return prefix+(leg,)
    return None


def minimum(q,cap):
    for scale in range(1,cap+1):
        target=tuple(scale*x for x in q)
        word=reconstruct(target)
        if word:
            value=word[0]
            for leg in word[1:]:
                value=mul(value,leg)
            assert value==target
            return scale,word
    return None


def examples():
    q=(1,2,2,2)
    print("dense prime spin",q,minimum(q,30))
    for p in (5,13,17,29,37,41):
        data={}
        b=isqrt(p)
        for a in range(-b,b+1):
            for x in range(-b,b+1):
                for y in range(-b,b+1):
                    rem=p-a*a-x*x-y*y
                    if rem<0 or isqrt(rem)**2!=rem:
                        continue
                    for z in {isqrt(rem),-isqrt(rem)}:
                        q=(a,x,y,z)
                        ans=minimum(q,6)
                        key=ans[0] if ans else '>6'
                        data[key]=data.get(key,0)+1
        assert sum(data.values())==8*(p+1)
        print(p,data)


if __name__=='__main__':
    examples()
