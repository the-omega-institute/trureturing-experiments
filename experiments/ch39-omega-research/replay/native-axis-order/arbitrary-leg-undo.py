"""Check the two exact dilation thresholds for arbitrary primitive perpendicular legs."""
from itertools import product
from math import gcd


def verify(limit=22, depth=9):
    pairs = [(w,x) for w in range(1,limit+1) for x in range(1,limit+1) if gcd(w,x)==1]
    count = 0
    for (m,n),(r,s) in product(pairs,repeat=2):
        norm = r*r+s*s
        odd = norm//gcd(2,norm)
        threshold = odd//gcd(odd,n)
        for sign in (-1,1):
            w,x,y,z=m*r,n*r,m*s,sign*n*s
            denominator = 1
            for k in range(1,depth+1):
                w,x,y,z=r*w+s*y,r*x+s*z,r*y-s*w,r*z-s*x
                denominator*=norm
                expected=odd**(k-1)
                if norm%2==0:
                    expected*=2**(k//2)
                if sign<0:
                    expected*=threshold
                assert denominator//gcd(denominator,w,x,y,z)==expected
                count+=1
    print("Primitive ordered leg pairs",len(pairs)**2,"exact guard prefixes",count)


if __name__=="__main__":
    verify()
