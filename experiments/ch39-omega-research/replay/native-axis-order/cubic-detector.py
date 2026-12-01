"""Integer identities and finite-angle readings for the cubic Hopf detector."""
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, sqrt


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def cross(left, right):
    x, y, z = left
    a, b, c = right
    return (y*c-z*b, z*a-x*c, x*b-y*a)


def mul(left, right):
    a, *u = left
    b, *v = right
    return (a*b-dot(u,v), *(a*y+b*x+z for x,y,z in zip(u,v,cross(u,v))))


def conj(quaternion):
    a,*u = quaternion
    return (a,*(-x for x in u))


def check_arc():
    first = mul((3,0,2,0),(7,4,0,0))
    other = mul((0,0,0,1),mul((2,0,3,0),(8,1,0,0)))
    for q in (first,other):
        assert dot(q,q)==845
        reading = mul(mul(q,(0,1,0,0)),conj(q))
        assert tuple(Fraction(x,845) for x in reading)==(0,Fraction(5,13),0,Fraction(-12,13))
    undo=(7,-4,0,0)
    assert mul(first,undo)==(195,0,130,0)
    assert mul(other,undo)==(-75,-180,-50,120)


def readings(height):
    root = 2**(1/3)
    raw = (1,root,root*root)
    scale = sqrt(dot(raw,raw))
    vector = tuple(x/scale for x in raw)
    positive = projective = 2.
    count = 0
    directions = set()
    for u in product(range(-height,height+1),repeat=3):
        length2=dot(u,u)
        if not 0<length2<=height**2:
            continue
        x,y,z=u
        transformed = (y,z,2*x)
        twice = (z,2*x,2*y)
        assert dot(u,cross(transformed,twice))!=0
        field_norm = x**3+2*y**3+4*z**3-6*x*y*z
        assert field_norm!=0
        perp = cross(u,vector)
        first_nonzero = next(component for component in u if component)
        for a in range(isqrt(height*height-length2)+1):
            if gcd(a,*u)!=1 or (a==0 and first_nonzero<0):
                continue
            norm=a*a+length2
            q=(a,*u)
            # Each row records its three rational coefficients in the cubic basis.
            columns=[mul(mul(q,(0,*e)),conj(q))[1:] for e in ((1,0,0),(0,1,0),(0,0,1))]
            entries = tuple(Fraction(i,norm) for row in zip(*columns) for i in row)
            canonical=entries if next(i for i in entries if i)>0 else tuple(-i for i in entries)
            assert canonical not in directions
            directions.add(canonical)
            plus=2*sqrt(dot(perp,perp)/norm)
            minus=2*sqrt((a*a+dot(u,vector)**2)/norm)
            positive=min(positive,plus)
            projective=min(projective,plus,minus)
            count+=1
    return count,positive,projective


if __name__=="__main__":
    check_arc()
    for cutoff in (3,5,8):
        print(cutoff,*readings(cutoff))
