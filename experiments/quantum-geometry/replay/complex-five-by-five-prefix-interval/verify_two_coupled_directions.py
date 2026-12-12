"""Check the common latitude bound for two orthogonal coupled slices."""

from fractions import Fraction as Q
from math import isqrt
import json

A = Q(167, 1250)
mark = Q(5427, 20000)
k = Q(100, 3033)
c = Q(12500, 21231)
K = 2 + k
J = 2 + k * (1 + 2 * mark)
Y0, Y1 = Q(3, 10), 4 * A
SCALE = 10**10

def residual(y):
    return 1 - A - mark - y

def budget(y):
    return Q(25, 24) * (Y1**2 - y**2)

def sqrt_lower(value):
    return Q(isqrt(value.numerator * SCALE**2 // value.denominator), SCALE)

def deficit(z):
    # Search near a phase ratio that maximizes the lower root bound.
    center = int(Q(9, 2) / z)
    gram_bound = z / (3 - z)
    best = gram_bound
    for n in range(max(3, center-4), max(4, center+2)):
        a = Q(n*n, 4) + Q(n, 4*(n-2))
        b = n * (4 - z)
        constant = 1 - (2*n + 1)*z
        if constant < 0:
            d = (-b + sqrt_lower(b*b - 4*a*constant)) / (2*a)
            d = Q(int(d*SCALE), SCALE)
            assert d >= 0 and a*d*d + b*d + constant <= 0
            best = max(best, d)
    assert 0 < best <= Q(1, 5)
    return best

def margin(ya, yb, ua, ub, slab, fmax):
    r = residual(yb)
    if fmax is None:
        fa = ua * (r/2 + slab)
        fb = ub * (r/2 + slab)
    else:
        fa, fb = ua*fmax, ub*fmax
    assert 0 <= fa <= fb < r
    rho = max(fa, min(mark, r-fb), min(mark, r/2))
    d = deficit(rho)
    p = min(fa*(r-fa), fb*(r-fb))
    var = 5*yb*slab
    loss = sqrt_lower(var) + Q(1, SCALE)
    assert (loss-Q(1, SCALE))**2 <= var < loss**2
    trace_excess = -2*A + ya/2 - slab - loss + 2*d
    return K*mark*r + J*p + c*(1-d)*max(0, trace_excess) - budget(ya)

def cover(ya, yb, slab, fmax, margin_floor):
    stack = [(ya, yb, Q(0), Q(1), 0)]
    total, depth, minimum = 0, 0, None
    area = Q(0)
    while stack:
        yl, yh, ul, uh, level = stack.pop()
        bound = margin(yl, yh, ul, uh, slab, fmax)
        if bound > margin_floor:
            total += 1
            area += (yh - yl) * (uh - ul)
            depth = max(depth, level)
            minimum = bound if minimum is None else min(minimum, bound)
            continue
        assert level < 40, (yl, yh, ul, uh, bound, slab, fmax)
        fspan = fmax if fmax is not None else residual(yl)/2 + slab
        if yh-yl >= fspan*(uh-ul):
            m = (yl+yh)/2
            stack.extend(((yl,m,ul,uh,level+1),(m,yh,ul,uh,level+1)))
        else:
            m = (ul+uh)/2
            stack.extend(((yl,yh,ul,m,level+1),(yl,yh,m,uh,level+1)))
    assert area == yb - ya
    return {
        "y": [str(ya), str(yb)],
        "f_upper": str(fmax) if fmax is not None else "every physical f",
        "L_upper": str(slab),
        "closed_leaves": total,
        "max_depth": depth,
        "margin_floor": str(margin_floor),
        "minimum_floor_in_1e12": int(minimum*10**12),
    }

def replay():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    assert Y0 < Y1 == Q(334, 625)
    v0 = Q(37, 200)
    reciprocal_sum = 2 + 3/v0
    reciprocal_minima = []
    for units in range(6):
        remaining = 5 - units
        if units < 2:
            # The unconstrained quadratic minimum is a valid lower bound.
            u = Q(2-units, remaining-1)
        else:
            u = remaining / (reciprocal_sum-units)
        reciprocal_minima.append(
            units*(units-1) - 4*units + 6
            + 2*remaining*(units-2)*u + remaining*(remaining-1)*u*u
        )
    assert min(reciprocal_minima) == 6*v0**2 > budget(Y0)
    assert k == 24 * Q(6) / (3+2*Q(37, 200)) * Q(1, 6)**4
    assert c == 24 * Q(6) / (3+2*Q(37, 200)) * Q(5, 6)**4 / 35
    assert residual(Y1)/2 > Q(1, 1000)
    assert residual(Y1) > Q(1, 100)
    assert residual(Y0)/2 < Q(1, 5)

    covers = [
        cover(Y0, Y1, Q(1, 1000), Q(1, 100), Q(1, 20000)),
        cover(Q(67, 200), Q(89, 250), Q(13, 10000), Q(11, 2000), Q(1, 100000)),
        cover(Y0, Y1, Q(1, 400000), None, Q(1, 20000)),
    ]
    y, d, n = Q(7, 20), Q(21, 200), 16
    r = residual(y)
    phase = 1+n*(4-r)*d+(Q(n*n,4)+Q(n,4*(n-2)))*d*d-(2*n+1)*r
    pair_upper = 6-2*d + (budget(y)-K*mark*r)/(c*(1-d))
    pair_trace = 6-2*A+y/2
    assert phase < 0 and pair_upper < Q(293, 50) < pair_trace
    return {
        "trial": "3583/250",
        "marked_square": str(mark),
        "physical_q": "0 <= q <= 1-f",
        "covers": covers,
        "example": {
            "y": str(y), "f": "0", "L": "0", "phase_polynomial": str(phase),
            "bottom_two_trace_eigenvalue_sum_upper": str(pair_upper),
            "bottom_two_trace_eigenvalue_sum_required": str(pair_trace),
            "trace_comparison_margin": str(pair_trace-pair_upper),
        },
        "reciprocal_minima": [str(q) for q in reciprocal_minima],
    }


if __name__ == "__main__":
    print(json.dumps(replay(), sort_keys=True, indent=2))
