"""Enumerate the primitive radial heights for fixed rational total half-angles."""
from math import gcd, isqrt


def support_through(limit, allow_two):
    support = bytearray([1]) * (limit + 1)
    support[0] = 0
    support[0::(4 if allow_two else 2)] = bytes(limit // (4 if allow_two else 2) + 1)
    prime = bytearray([1]) * (limit + 1)
    prime[:2] = bytes(2)
    for p in range(2,limit+1):
        if not prime[p]:
            continue
        if p % 4 == 3:
            support[::p] = bytes(limit//p+1)
        if p*p <= limit:
            prime[p*p::p] = bytes((limit-p*p)//p+1)
    return support


def heights(a,b,limit):
    assert a > 0 and b > 0 and gcd(a,b) == 1
    total_norm = a*a+b*b
    by_height = set()
    from_primitive_norm = set()
    for m in range(1, isqrt(total_norm*limit)+1):
        for n in range(1, min((b*m-1)//a,isqrt(total_norm*limit-m*m))+1):
            if gcd(m,n) != 1:
                continue
            r = a*m+b*n
            s = b*m-a*n
            g = gcd(r,s)
            norm_a = m*m+n*n
            assert total_norm%g == 0 and norm_a%g == 0
            d=norm_a//g
            if d<=limit:
                assert (r//g)**2+(s//g)**2 == total_norm*d//g
                by_height.add(d)
                if g==1:
                    from_primitive_norm.add(d)
    return by_height, from_primitive_norm


if __name__=="__main__":
    limit=10000
    for a,b in [(1,1),(2,1),(3,1),(3,2),(1,2)]:
        found, simple=heights(a,b,limit)
        possible=support_through(limit,(a*a+b*b)%2==1)
        allowed={d for d in range(2,limit+1) if possible[d]}
        assert (found-{1})<=allowed
        if (a,b)==(2,1):
            assert 13 in allowed and 13 not in found
        if (a,b)==(1,1):
            assert found==allowed
        print(a,b,len(found-{1}),len(allowed),len(allowed-simple),len(allowed-found))
