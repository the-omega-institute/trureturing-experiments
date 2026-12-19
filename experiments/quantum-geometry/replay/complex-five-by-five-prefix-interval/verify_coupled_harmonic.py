"""Replay the two-dimensional coupled phase harmonic certificate."""

from collections import Counter
from fractions import Fraction as Q
from math import isqrt
import json

A = Q(167, 1250)
S_MARK = Q(5427, 20000)
k = Q(20, 621)
K = 2 + k
Y_MAX = 4*A
ETA = Q(1, 10000)
SCALE = 10**12


def budget(y):
    return Q(25, 24)*(Y_MAX**2-y**2)


def latitude(d, eta):
    return K*(1-d)*(d-eta)


def fixed_phase_margin(x, rho):
    return (31+15*x)*rho-1-60*x-Q(735, 13)*x*x


def sqrt_interval(value):
    i = isqrt(value.numerator*SCALE**2//value.denominator)
    lo, hi = Q(i, SCALE), Q(i+1, SCALE)
    assert lo**2 <= value < hi**2
    return lo, hi


def fourier_cover(rho, ceiling, trace_cap, lower, upper):
    eta = 3-trace_cap
    assert 0 < rho <= 1
    assert 0 <= eta < lower < upper < Q(2, 5)+eta < (1+eta)/2
    assert 3*upper/(1+upper) < 2*rho
    det_gap = fixed_phase_margin(lower, rho)
    lat_gap = latitude(upper, eta)-ceiling
    assert det_gap > 0 and lat_gap > 0
    phases = []
    for p in (Q(15, 16), Q(47, 50)):
        w = 1-p
        b = p*w
        root_lo, root_hi = sqrt_interval(2*b)
        correction = w*w*rho*root_hi/(4*(w-w*w*rho))
        phases.append((p, w, b, root_lo, correction))

    # The closed box covers 0 <= u <= v and lower <= u+v <= upper.
    stack = [(Q(0), upper/2, lower/2, upper, 0)]
    leaves, margins = Counter(), {}
    max_depth = 0

    def record(name, gap):
        assert gap > 0
        leaves[name] += 1
        margins[name] = min(margins.get(name, gap), gap)

    while stack:
        u0, u1, v0, v1, depth = stack.pop()
        max_depth = max(max_depth, depth)
        xl, xh = max(lower, u0+v0), min(upper, u1+v1)
        tl, th = max(Q(0), v0-u1), min(xh, v1-u0)
        vl, vh = max(v0, xl-u1, xl/2), min(v1, xh-u0)
        if xl > xh or tl > th or vl > vh:
            record('geometry', max(xl-xh, tl-th, vl-vh))
            continue
        product_hi = min(u1*v1, (xh*xh-tl*tl)/4)
        lat = latitude(xl, eta)+(2+k*(xl-eta))*u0*v0-ceiling
        if lat > 0:
            record('latitude', lat)
            continue
        z2_hi = 3*xh-(1+xh)*rho+th*vh
        if z2_hi < 0:
            record('Haar', -z2_hi)
            continue
        z_hi_lo = sqrt_interval(z2_hi)[0]
        ratio_lo = sqrt_interval(1+tl/(1-vl))[0]
        forcing_hi = th*sqrt_interval(vh/(1-vh))[1]
        for p, w, b, root_lo, correction in phases:
            constant = w*w+b*xh+p*p*product_hi-w*rho
            mean_hi = constant+b*z2_hi
            if mean_hi < 0:
                record('mean', -mean_hi)
                break
            if constant < 0:
                # Substitute the exact squared endpoints of the allowed z interval.
                # Lower-bound only the positive linear terms using the root enclosure.
                z_lo_lo = sqrt_interval(-constant/b)[0]
                factor = (w+p*vl)*ratio_lo
                at_lo = factor*z_lo_lo-forcing_hi+correction*constant/b
                at_hi = factor*z_hi_lo-forcing_hi-mean_hi/root_lo-correction*z2_hi
                if min(at_lo, at_hi) > 0:
                    record('harmonic '+str(p), min(at_lo, at_hi))
                    break
        else:
            assert depth < 34, 'a harmonic box remains unresolved at depth 34'
            if u1-u0 >= v1-v0:
                mid = (u0+u1)/2
                stack.extend(((u0, mid, v0, v1, depth+1), (mid, u1, v0, v1, depth+1)))
            else:
                mid = (v0+v1)/2
                stack.extend(((u0, u1, v0, mid, depth+1), (u0, u1, mid, v1, depth+1)))
    floors = {name: int(gap*SCALE) for name, gap in margins.items() if name != 'geometry'}
    assert min(floors.values()) > 0
    return dict(leaves=dict(leaves), floors_at_1e_minus_12=floors, depth=max_depth,
                bracket_gaps=list(map(str, (det_gap, lat_gap))))


def certificate():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    y, rho = Q(7, 20), Q(27, 100)
    x0 = (2+S_MARK+rho-3+A)/y
    trace_lo = Q('2.822004864313783')
    x1 = (trace_lo-3+A)/y
    assert x0 == -Q(6501, 7000) and 4*x1+x0 < 0
    assert (3-A-y*x0/4, y/4, 15*(1-x0*x0)) == (Q(235813, 80000), Q(7, 80), Q(20210997, 9800000))
    lower_gap = x0*x0+x1*x1+(x0+x1)**2/3-Q(5, 4)
    assert lower_gap == Q(36104483771089, 91875000000000000000000000000) > 0
    mark = fourier_cover(rho, budget(y), Q('2.9533'), Q('.11771'), Q('.147'))
    local = fourier_cover(Q('.26999'), budget(Q('.34995')), Q('2.9535'), Q('.11771'), Q('.147'))
    middle_left, middle_right, middle_cap = Q(7, 20), Q(71, 200), Q(1, 20)
    middle = fourier_cover(min(S_MARK, (1-A-S_MARK-middle_right)-middle_cap), budget(middle_left),
                           3-ETA, Q('.079361'), Q('.092182'))
    middle.update(y=list(map(str, (middle_left, middle_right))), f_cap=str(middle_cap))
    assert Q(2, 5)+ETA < (1+ETA)/2
    return dict(marked=mark, lower_variance_gap=str(lower_gap), local=local, middle=middle)


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2, sort_keys=True))

