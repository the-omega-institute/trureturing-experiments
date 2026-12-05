"""Verify the complete primitive-height staircase for the 64 bilateral gates."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

from rational_gate_height import chart_terms, coefficients


def isolate_optimizer(scale):
    root = isqrt(5 * scale**2)
    x = (Fraction(scale + 3*root, 22*scale), Fraction(scale + 3*(root+1), 22*scale))
    y = (Fraction(7*scale-root-1, 22*scale), Fraction(7*scale-root, 22*scale))
    t = (Fraction(18*scale+root, 22*scale), Fraction(18*scale+root+1, 22*scale))
    return x, y, t


def global_slope_cover():
    """Certify F >= t* + ||(x,y,z)-(x*,y*,0)||_infinity / 16."""
    scale = 2**24
    xb, yb, tb = isolate_optimizer(scale)
    xl, xh = int(xb[0]*scale), (xb[1]*scale).__ceil__()
    yl, yh = int(yb[0]*scale), (yb[1]*scale).__ceil__()
    top = (tb[1]*scale).__ceil__()
    counts = Counter()

    def cover(x, y, z, size):
        if y > x+size or z > y+size or x+y+z > scale or (scale+x)**2 > 2*scale**2:
            counts['outside'] += 1
            return
        X, Y, Z = x+size, y+size, z+size
        distance = max(xh-x, X-xl, yh-y, Y-yl, Z)
        if 1000*distance < scale:
            counts['local'] += 1
            return
        norm = scale**2 + X**2 + Y**2 + Z**2
        axis = scale**2 + x*x - Y*Y - Z*Z
        body = scale**2 + x*y + x*z + y*z
        other = scale**2 + max(0, x-Y)**2 + 2*scale*(x+y) - Z*Z
        if 16*scale*max(2*axis, 2*body, other) >= 2*norm*(16*top+distance):
            counts['bounded'] += 1
            return
        assert size > 1
        half = size//2
        for dx, dy, dz in product((0, half), repeat=3):
            cover(x+dx, y+dy, z+dz, half)

    cover(0, 0, 0, scale//2)
    assert counts == {'bounded':8144, 'outside':1199, 'local':59}
    # The inherited local directional margin is 1531/8000; N<2.
    assert (Fraction(1531,8000)-Fraction(6,1000))/2 > Fraction(1,16)
    return counts


def local_interval_check():
    lo, hi = Fraction(216,1000), Fraction(217,1000)
    axis, other = (2,-6,8), (1,1,-3)
    samples = [chart_terms(Fraction(i)) for i in range(3)]
    for values in zip(*samples):
        numerator = coefficients(*values)
        if numerator in (axis, other):
            continue
        for active in (axis, other):
            a,b,c = [s-t for s,t in zip(active,numerator)]
            # Bernstein coefficients enclose each quadratic on [lo,hi].
            at_lo = a+b*lo+c*lo**2
            middle = at_lo + (hi-lo)*(b+2*c*lo)/2
            at_hi = a+b*hi+c*hi**2
            assert min(at_lo,middle,at_hi) > 0
    norm_lo = 2-6*hi+10*lo**2
    norm_hi = 2-6*lo+10*hi**2
    # Absolute derivative numerators for U/N and (U-P)/N on this interval.
    derivatives = ((8*lo-12*hi**2, 8*hi-12*lo**2),
                   (8-32*hi+8*lo**2, 8-32*lo+8*hi**2))
    for lower, upper in derivatives:
        assert Fraction(3,4) < lower/norm_hi**2 <= upper/norm_lo**2 < Fraction(6,5)


def overlap(w, x, y, z):
    norm = w*w + x*x + y*y + z*z
    rotation = ((norm-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)),
                (2*(x*y+w*z), norm-2*(x*x+z*z), 2*(y*z-w*x)),
                (2*(x*z-w*y), 2*(y*z+w*x), norm-2*(x*x+y*y)))
    axis = 4*max(abs(c) for row in rotation for c in row)
    mixed = 2*max(sum(map(abs,row)) for row in (*rotation,*zip(*rotation)))
    body = max(norm+sum(abs(a+u*b+v*c) for a,b,c in rotation)
               for u,v in product((-1,1),repeat=2))
    return Fraction(max(2*norm,axis,mixed,body),4*norm)


def least_orbit_height(probe):
    norm = sum(a*a for a in probe)
    return norm // (norm & -norm)


def integer_coordinates(a, b, w):
    lower = max(0, -((-w*a.numerator)//a.denominator))
    upper = (w*b.numerator)//b.denominator
    return range(lower, upper+1)


def record_values(max_height, ceiling):
    xb,yb,tb = isolate_optimizer(10**20)
    radius = 16*(ceiling-tb[0])
    by_height = {}
    for w in range(1,isqrt(4*max_height)+1):
        for x in integer_coordinates(xb[0]-radius,xb[1]+radius,w):
            if (w+x)**2 > 2*w*w:
                continue
            for y in integer_coordinates(yb[0]-radius,yb[1]+radius,w):
                max_z = min(y,w-x-y,w*radius.numerator//radius.denominator)
                if y > x:
                    continue
                for z in range(max_z+1):
                    probe = (w,x,y,z)
                    if gcd(*probe) != 1:
                        continue
                    height = least_orbit_height(probe)
                    if height <= max_height:
                        value = overlap(*probe)
                        if value <= ceiling:
                            by_height[height] = min(by_height.get(height,value),value)
    return by_height


def finite_staircase():
    family = []
    q,p = 4,1
    while True:
        probe = (q,q-3*p,p,0)
        family.append((least_orbit_height(probe),overlap(*probe),q))
        if q >= 11933:
            break
        q,p = 4*q-11*p,q-3*p
    early = record_values(8,Fraction(1))
    assert early[1] == 1 and min(early.values()) == 1
    last = Fraction(1)
    for (height,value,_),(upper,_,_) in zip(family,family[1:]):
        seen = record_values(upper-1,value)
        assert seen[height] == value < last
        assert all(v >= value for h,v in seen.items() if h >= height)
        last = value
    return [(h,q) for h,_,q in family]


if __name__ == '__main__':
    print('Global slope cover:',dict(global_slope_cover()))
    local_interval_check()
    print('Strict improvement heights and denominators:',finite_staircase())
