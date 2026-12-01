"""Exact neighboring-angle distances for hidden primitive splits on individual shortest shells."""
from fractions import Fraction
from math import gcd, isqrt, sqrt


def distances(height):
    slopes=[]
    for m in range(2,isqrt(2*height)+1):
        for n in range(1,min(m-1,isqrt(2*height-m*m))+1):
            if gcd(m,n)!=1:
                continue
            norm=m*m+n*n
            if norm//gcd(m+n,m-n)<=height:
                slopes.append((Fraction(n,m),m,n,norm))
    slopes.sort()
    reverse=None
    forward=None
    for (_,m,n,norm),(_,u,v,other) in zip(slopes,slopes[1:]):
        r=Fraction(4*(m*v-n*u)**2,norm*other)
        f=r*(1+Fraction((m*m-n*n)*(u*u-v*v),norm*other))
        reverse=min(r,reverse) if reverse is not None else r
        forward=min(f,forward) if forward is not None else f
    assert height*height*reverse>=2 and forward>=reverse
    return len(slopes),height*sqrt(reverse),height*sqrt(forward)


if __name__=='__main__':
    for H in [100,1000,10000,100000]:
        print(H,*distances(H))
