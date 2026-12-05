from fractions import Fraction
from itertools import product
from math import prod
from flint import arb,ctx
ctx.prec=144
signs=tuple(product((-1,1),repeat=3))
pi=arb.pi()
def shutter(k,mask):
    # Real part of Fourier coefficient: integral of cos(2*pi*k*x) in each bin.
    return sum(prod(s[j] for j in range(3) if (mask>>j)&1)*
               (((i+1)*k*pi/4).sin()-(i*k*pi/4).sin()) for i,s in enumerate(signs))/(2*pi*k)
def bias(p,mask,order=64):
    r=1/arb(p).sqrt()
    return -arb(p).log()/pi*sum((1-arb(k)/(order+1))*r**k*shutter(k,mask) for k in range(1,order+1))
for p in (2,3):
    for m in range(1,8):
        b=bias(p,m,64)
        if m in (3,5,6):assert b < 0
        else:assert b.contains(0)
        print(p,m,float(b.mid()))
    r=1/arb(p).sqrt()
    print('ordered limits cos x and cos 2x',float(-2*arb(p).log()/pi**2*r.atan()),
          float(-2*arb(p).log()/pi**2*(r*r).atan()))
assert ((1/arb(3).sqrt()).atan()-pi/6).contains(0)
finite=arb(-1146)/arb('9877.782654004','0.000000003')
print('finite hard-bin count divided by last height',finite)
print('ordered base-3 smoothing limit',-arb(3).log()/(3*pi))
