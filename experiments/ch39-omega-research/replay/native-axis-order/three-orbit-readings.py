"""Exact integer and rational checks for three quaternion orbit readings."""
from fractions import Fraction
from random import Random


def mul(l, r):
    a,b,c,d=l
    w,x,y,z=r
    return (a*w-b*x-c*y-d*z,a*x+b*w+c*z-d*y,a*y-b*z+c*w+d*x,a*z+b*y-c*x+d*w)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def direct(l,r,x):
    conjugate=(r[0],-r[1],-r[2],-r[3])
    g=lambda v:mul(mul(l,v),conjugate)
    y=g(x)
    z=g(y)
    h=dot(x,x)
    p=dot(x,y)
    q=dot(x,z)
    w=dot(x,g(z))
    k=dot(l,l)*dot(r,r)
    trace=4*l[0]*r[0]
    variance=k*h*h+q*h-2*p*p
    residual=tuple(h*(a+k*b)-2*p*c for a,b,c in zip(z,x,y,strict=True))
    assert w*h==trace*variance+p*(2*q-k*h)
    assert dot(residual,residual)==2*k*h*variance
    if h and k:assert variance>=0


def chebyshev(c,n):
    previous,current=Fraction(1),c
    for _ in range(n):
        previous,current=current,2*c*current-previous
    return previous


def observe(a,b,w,n):
    return (1-w)*chebyshev(a,n)+w*chebyshev(b,n)


def check_planes(a,b,w):
    h=[observe(a,b,w,n) for n in range(17)]
    variance=1+h[2]-2*h[1]**2
    assert variance==2*w*(1-w)*(a-b)**2
    if variance:
        trace=(h[3]+h[1]-2*h[1]*h[2])/variance
        middle=2*(trace*h[1]-h[2])
        assert trace==2*(a+b) and middle==2+4*a*b
        assert all(h[n+4]==trace*(h[n+3]+h[n+1])-middle*h[n+2]-h[n] for n in range(13))
    else:
        assert all(v==chebyshev(h[1],n) for n,v in enumerate(h))


if __name__=='__main__':
    random=Random(73021)
    for _ in range(4096):
        direct(*[tuple(random.randint(-2,2) for _ in range(4)) for _ in range(3)])
    grid=[Fraction(k,4) for k in range(-4,5)]
    for a in grid:
        for b in grid:
            for w in grid[4:]:
                check_planes(a,b,w)
    w=Fraction(1,128)
    for n in range(49):
        assert abs(observe(0,1,w,n)-observe(0,Fraction(1,2),w,n))<=2*w
    print(f'4096 integer quaternion triples and {len(grid)**2*len(grid[4:])} exact planar models.')
