"""Check dictionary covariance, a shortest native word for G squared, and the frame coset."""
from fractions import Fraction as Q
from itertools import product
from math import prod


def mul(p,q):
    a,b,c,d=p;e,f,g,h=q
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)


def conjugate(q):
    a,b,c,d=q
    return (a,-b,-c,-d)


def gate(address, q):
    def rotor(primes):
        return (Q(1,2),*(Q(1 if address%p==0 else -1,2) for p in primes))
    return mul(mul(rotor((2,3,5)), q),conjugate(rotor((7,11,13))))


def G(q):
    a,b,c,d=q
    return (d,b,c,-a)


def Ginverse(q):
    a,b,c,d=q
    return (-d,b,c,a)


def verify():
    primes=(2,3,5,7,11,13)
    addresses=sorted(prod(p for p,on in zip(primes,mask) if on)
                     for mask in product((0,1),repeat=6))
    basis=tuple(tuple(Q(i==j) for i in range(4)) for j in range(4))
    transforms={n:tuple(gate(n,q) for q in basis) for n in addresses}
    permutation={}
    for n in addresses:
        a,b,c,d,e,f=(n%p==0 for p in primes)
        m=prod(p for p,yes in zip(primes,(b,not a,c,not e,d,f)) if yes)
        assert tuple(G(gate(n,Ginverse(q))) for q in basis)==transforms[m]
        permutation[n]=m
    assert set(permutation.values())==set(addresses)
    for n in addresses:
        m=permutation[permutation[n]]
        assert m!=n and permutation[permutation[m]]==n
    target=tuple(G(G(q)) for q in basis)
    assert target not in transforms.values()
    pairs=[(a,b) for a in addresses for b in addresses
           if tuple(gate(b,v) for v in transforms[a])==target]
    assert len(pairs)==32 and min(pairs)==(5,105)
    print("64 relabelings; 16 length-four cycles; shortest chronological pair",min(pairs),len(pairs))


if __name__=="__main__":
    verify()
