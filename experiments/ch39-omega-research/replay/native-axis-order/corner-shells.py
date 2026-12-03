"""Exact replay of fixed-equator readings along the third octant corner."""
from fractions import Fraction
from math import gcd, isqrt, prod

e1, e2, e3 = (1, 0, 0), (0, 1, 0), (0, 0, 1)


def dot(a, b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def det(columns):
    a,b,c = columns
    return dot(a,cross(b,c))


def factors(n):
    assert n >= 1
    answer = {}
    for p in range(2,isqrt(n)+1):
        while n % p == 0:
            answer[p] = answer.get(p,0)+1
            n //= p
    if n > 1:
        answer[n] = 1
    return answer


def shell_readings(frames):
    columns = (e1,e2,e3)
    shells = []
    for _ in range(frames):
        for _ in range(3):
            a,b,c = columns
            for epsilon in (0,1):
                v = tuple(x+y+epsilon*z for x,y,z in zip(a,b,c,strict=True))
                n = det((e1,e2,v))
                assert n == len(shells) and v == (1,1,n) and gcd(*v)==1
                defect = 1-Fraction(det((e1,e2,v))**2, dot(e1,e1)*dot(e2,e2)*dot(v,v))
                assert defect == Fraction(2,2+n*n)
                shells.append((v,defect))
            columns = tuple(x+y for x,y in zip(a,c,strict=True)), tuple(x+y for x,y in zip(b,c,strict=True)), c
            assert det(columns)==1
    return shells


if __name__ == '__main__':
    shells = shell_readings(683)
    shell_labels = {}
    for n in range(1,len(shells)):
        local = factors(n)
        assert prod(p**v for p,v in local.items())==n
        if len(local)==1:
            shell_labels[n] = next(iter(local))
    limit = len(shells)-1
    prime = [n>=2 for n in range(limit+1)]
    for p in range(2,isqrt(limit)+1):
        if prime[p]:
            for i in range(p*p,limit+1,p):
                prime[i] = False
    sieve_labels = {}
    for p in range(2,limit+1):
        if prime[p]:
            n=p
            while n <= limit:
                sieve_labels[n] = p
                n *= p
    assert shell_labels == sieve_labels
    for n in range(1,257):
        v, wn=shells[n]
        for m in range(1,n):
            z, wm=shells[m]
            crossprod=cross(v,z)
            sine_sq = Fraction(dot(crossprod,crossprod),dot(v,v)*dot(z,z))
            assert sine_sq == Fraction((n-m)**2,2)*wn*wm
            assert (n-m)%gcd(n,m)==0
    print('frames',683,'integer heights',len(shells),'prime powers',len(sieve_labels),
          'pairs',256*255//2)
