"""Enclose the single-query Landau coefficient using only Arb and bisection."""
from fractions import Fraction as F
from itertools import product
from math import prod
from flint import arb,ctx
ctx.prec=180
pi=arb.pi()
signs=tuple(product((-1,1),repeat=3))
def ball(q):return arb(q.numerator)/q.denominator
def marginal(p,mask):
    r=1/arb(p).sqrt()
    f=[arb(0)]+[((1+r)/(1-r)*(pi*i/8).tan()).atan()/pi for i in (1,2,3)]+[arb(1)/2]
    signs_on_half=[prod(s[j] for j in range(3) if (mask>>j)&1) for s in signs[:4]]
    return -arb(p).log()/pi*sum(h*(v-u) for h,u,v in zip(signs_on_half,f,f[1:]))
def spectrum(p):
    a,b,c=[marginal(p,m) for m in (3,5,6)]
    def value(q):
        x=ball(q)
        return x**3-(a*a+b*b+c*c)*x-2*a*b*c
    def sign(q):
        v=value(q)
        assert v>0 or v<0
        return 1 if v>0 else -1
    roots=[arb(0)]
    for k in range(-100,100):
        low,high=F(k,100),F(k+1,100)
        if sign(low)==sign(high):continue
        for _ in range(72):
            mid=(low+high)/2
            if sign(mid)==sign(low):low=mid
            else:high=mid
        roots.append(ball(low).union(ball(high)))
    assert len(roots)==4
    print('spectrum',p,roots)
    return roots


if __name__ == "__main__":
    a,b=spectrum(2),spectrum(3)
    v=sum(abs(x+y) for x,y in product(a,b))/64
    print('N/H coefficient',v,'log-height coefficient',2*pi*v)
