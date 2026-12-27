from fractions import Fraction as F
from math import comb, isqrt

class I:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
    def __add__(a, b):
        b = as_interval(b)
        return I(a.lo+b.lo, a.hi+b.hi)
    __radd__ = __add__
    def __neg__(a):
        return I(-a.hi, -a.lo)
    def __sub__(a, b):
        return a + -as_interval(b)
    def __rsub__(a, b):
        return as_interval(b) + -a
    def __mul__(a, b):
        b = as_interval(b)
        products = [x*y for x in (a.lo, a.hi) for y in (b.lo, b.hi)]
        return I(min(products), max(products))
    __rmul__ = __mul__
    def __truediv__(a, b):
        b = as_interval(b)
        assert b.lo > 0
        return a * I(1/b.hi, 1/b.lo)
    def sq(a):
        return I(0 if a.lo <= 0 <= a.hi else min(a.lo**2, a.hi**2),
                 max(a.lo**2, a.hi**2))
    def root(a):
        assert a.lo >= 0
        grid = 10**18
        def floor_root(x):
            return isqrt(x.numerator * grid**2 // x.denominator)
        return I(F(floor_root(a.lo), grid), F(floor_root(a.hi)+1, grid))

def as_interval(x):
    return x if isinstance(x, I) else I(x)

def free_rate(x):
    u = x.sq()
    U = 1+u
    g = ((2+u)/3).root()
    Q = U*g+2*x
    P = 2-5*u-u.sq()
    return x*P/(3*U*Q), (u, U, g, Q, P)

def squared_slew(x):
    f, (u, U, g, Q, P) = free_rate(x)
    df = (P-10*u-4*u.sq())/(3*U*Q) - f*(2*x/U+(2*x*g+U*x/(3*g)+2)/Q)
    return (1-u)*df.sq()+16*u/((3+u)*U.sq().sq())

slew_hi = max(squared_slew(I(F(k,128),F(k+1,128))).hi for k in range(128))
assert slew_hi < F(7,10)
print("free pair squared-slew upper bound:", -((-slew_hi*10**6)//1), "/ 1000000")

def half_gap(x):
    # x = sin(s), r = x^2, T = asin(x)/x including its value at zero.
    r = x.sq()
    T = I(0)
    for n in reversed(range(8)):
        T = T*r + F(comb(2*n,n),4**n*(2*n+1))
    T = T + I(0,r.hi**8/(1-r.hi))
    U = 2-r
    C = r/U
    D3 = r*(4-r)/(12*U.sq())
    W = x*(T.sq()-(4-r)/(12*U.sq())).root()
    w, _ = free_rate((1-r).root())
    a = (F(1,4)-D3).root()
    A = (1-C.sq())/2-C*W
    d = 2*C*(-w-W)*(A+a)
    positive = I(max(0,d.lo),max(0,d.hi))
    base = F(673,4)-r*T.sq()
    return positive/(26*(base.root()+(base-positive).root()))

unit = 10**12
lo, hi = F(1060890,unit), F(1060901,unit)
witness = F(281,2500)
assert half_gap(I(witness)).lo > lo
cells = 0
pending = [(F(0),F(1,5),0)]
while pending:
    a,b,depth = pending.pop()
    if half_gap(I(a,b)).hi < hi:
        cells += 1
    else:
        assert depth < 24
        m = (a+b)/2
        pending.extend(((a,m,depth+1),(m,b,depth+1)))
print("endpoint-rest eta enclosure:", lo*unit, "< eta * 10^12 <", hi*unit)
print("asin-coordinate cover:", cells, "cells; lower witness sin(s) =", witness)
