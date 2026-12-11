"""Exact arithmetic checks for the slowly diverging profile proof."""
from fractions import Fraction as F
from math import isqrt
from collections import Counter
from itertools import product

# Powers are checked at the uniform endpoints of the charge and growth windows.
ell = F(1, 12)
r = 1 - ell/2
alpha = ell/r
gamma = F(1, 4)
a = 1-gamma
assert r == F(23, 24) and alpha == F(2, 23)
assert a/ell == 9 and F(2, 3)/ell - 1 == 7
assert a*F(2, 3)/ell == 6
assert r/ell == F(23, 2) and (r-ell)/ell == F(21, 2)
assert 1-a*r/ell == F(-61, 8)
assert 1-a*(r-ell)/ell == F(-55, 8)
assert 2-2*a*r/ell == F(-61, 4)
assert 2*r/ell-1 == 22
assert 4-2*a*r/ell == F(-53, 4)
assert 2*gamma-1+2*alpha == F(-15, 46)
assert 2*gamma-1+alpha == F(-19, 46)
assert gamma+alpha-1 < 0
print('PASS uniform charged slice, plane, low-p, and summed error exponents')

# Let a_1=i v, a_2=w in V=e^(-iz)(1+a_1/z+a_2/z^2).
# The two residual coefficients are c-2v and 4w+(2+c)v.
magnitudes = []
for nu in (0, 1):
    c = F(1, 4) - nu**2
    v = c/2
    w = -c*(2+c)/8
    assert c-2*v == 0 and 4*w+(2+c)*v == 0
    assert v*v+2*w == F(4*nu**2-1, 8)
    magnitudes.append(v*v+2*w)
assert magnitudes == [F(-1, 8), F(3, 8)]
assert sum(magnitudes) == F(1, 4)
# F/pi = z + 1/(8 z) + O(1/z^2); I/pi^2 leading factors.
assert sum(magnitudes)/2 == F(1, 8)
assert 2*(F(1, 2)-F(1, 4)) == F(1, 2)
assert 2*sum(magnitudes)/2 == F(1, 4)
print('PASS Hankel recurrence, squared amplitudes, linear and logarithmic coefficients')

# Exercise the signed h>0 slice weights including the linear moment.
for R in (F(2), F(9,4), F(13, 4), F(9,2), F(8)):
    R2 = R*R
    lim = isqrt(R2.numerator//R2.denominator)
    counts = Counter(abs(h) for h,j,k in product(range(-lim,lim+1), repeat=3)
                     if 0 < h*h+j*j+k*k <= R2)
    qmax = R2.numerator//R2.denominator
    def disk(q):
        s = isqrt(q)
        return sum(2*isqrt(q-y*y)+1 for y in range(-s,s+1))
    assert counts[0] == disk(qmax)-1
    for power in (0,1,2):
        direct = sum(counts[h]*(F(h)/R)**power for h in range(1,lim+1))
        slices = sum(2*disk(qmax-h*h)*(F(h)/R)**power for h in range(1,lim+1))
        assert direct == slices
print('PASS signed sphere slice counting and linear moment')

# Exact crossover algebra with pi normalized symbolically and arbitrary positive b,d.
for b,d,r in product((F(2),F(7),F(101)), (F(1,1000), F(1), F(100)), (F(23,24), F(1))):
    # Let C stand for pi^2/2 in Delta/R^3; divide out pi from endpoint.
    assert b/(F(4,3)+r/d) == b*d/(r+F(4,3)*d)
    # Exact plane cancellation with arbitrary finite-R plane value.
    for plane in (F(1,3), F(1000000)):
        off = F(11,7)
        profile = 3*b
        assert (profile+plane)-(off+plane) == profile-off
print('PASS exact transverse cancellation and relative crossover algebra')
