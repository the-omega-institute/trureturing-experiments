"""Exact rational point in the prior nonbare-31 relaxation at the new endpoint."""
from fractions import Fraction as Q
import json

c = Q("0.819203862")
e = (1-c)/(1+c)
M = Q(3, 200)
cap = Q(2799, 1000)


def phi(y):
    return (e+y)/(1+e*y)


def radial(s):
    return 4*s/(1+s)**2


def pinch(state, sign):
    r, x, t, h = state
    b = (1+e*sign*h)**2
    w = (1-x)*(1-e)**2+x*b
    return r*w/(1+e*t)**2, x*b/w, phi(t), phi(sign*h)


def square(p, sign):
    r, x, j, g = p
    return radial(r), x, (j*j+r*g*g*x)/(1+r), sign*j*g


def above(p, level):
    r, x, j, g = p
    den = 1+j*j+(1+g*g*x)*r
    gap = level**2*den**2-16*r
    return gap < 0 or gap**2 < (32*r)**2*x*(1-x)


x, h, t = Q("0.34829124"), Q("-0.00002"), e**4/8
p = phi(M)**2
assert 0 < t < p**2 and abs(h) < p**2
a, b = (1-x)/(1-e)**2, x/(1+e*h)**2
eta = b/(a+b)
y = eta/(c*c+(1-c*c)*eta)
L = min(1, 1/((1-y)/(1-e)**2+y/(1+e*M)**2))
q = radial(L)/(1+(1/c**2-1)*eta)
r = radial(q)/((1+e*t)**2*(a+b))
assert 0 < eta < y < 1 and 0 < L <= 1 and 0 < q < 1 and 0 < r < 1
assert t*t >= h*h*radial(q)*eta
g0_sq = phi(-M)**2
T = (e*e+L*g0_sq*y)/(1+L)
new_t_floor = (T*T+q*e*e*g0_sq*eta)/(1+q)
assert t < new_t_floor
state = square((r,x,phi(t),phi(h)),1)
state = square(pinch(state,1),1)
state = square(pinch(state,-1),-1)
terminal = pinch(state,-1)
assert above(terminal,cap)
lo, hi = 0, 100000
while hi-lo > 1:
    mid = (lo+hi)//2
    if above(terminal,cap+Q(mid,10**13)):
        lo = mid
    else:
        hi = mid
assert not above(terminal,cap+Q(hi,10**13))
print(json.dumps({"retention": str(c), "x": str(x), "h": str(h),
                  "t": "e^4/8", "r": "prior upper radius",
                  "excess_enclosure": [str(Q(lo,10**13)), str(Q(hi,10**13))]},
                 indent=2))
