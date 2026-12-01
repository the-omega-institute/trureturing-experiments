"""Count exact perpendicular native half-turn axes for a finite rational detector shell."""
from math import gcd, isqrt


def native_norm(n):
    p=3
    while p*p<=n:
        if n%p==0:
            if p%4==3:
                return False
            while n%p==0:
                n//=p
        p+=2
    return n%4!=3


def primitive_vectors(radius, inner=0):
    sq=radius*radius
    for x in range(-radius,radius+1):
        for y in range(-isqrt(sq-x*x),isqrt(sq-x*x)+1):
            rem=sq-x*x-y*y
            for z in range(-isqrt(rem),isqrt(rem)+1):
                if x*x+y*y+z*z>inner*inner and gcd(x,y,z)==1:
                    yield (x,y,z)


def signed_permutation_class(w):
    return tuple(sorted(abs(x) for x in w))


def candidates(radius):
    out=[]
    for w in primitive_vectors(radius):
        n=sum(t*t for t in w)
        while n%2==0:
            n//=2
        if next(i for i in w if i)>0 and native_norm(n):
            out.append(w)
    return out


def verify(radius, cut, inner):
    axes=candidates(cut)
    classes={}
    for w in primitive_vectors(radius,inner):
        k=signed_permutation_class(w)
        classes[k]=classes.get(k,0)+1
    cameras=sum(classes.values())
    pairs=collisions=maximum=0
    for (a,b,c),mult in classes.items():
        count=sum(a*x+b*y+c*z==0 for x,y,z in axes)
        pairs+=count*mult
        collisions+=(count>0)*mult
        maximum=max(count,maximum)
    if cut*cut<=inner:
        assert pairs==collisions and maximum<=1
    return cameras,pairs,collisions,maximum


if __name__=='__main__':
    for B,T,R in ((20,4,16),(32,4,16),(32,6,16),(32,8,0)):
        print((B,T,R),verify(B,T,R))
