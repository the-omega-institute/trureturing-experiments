"""Exact phase bound using the coefficient Gram inequalities for a pencil and its adjoint."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import isqrt

SCALE = 10**12
RATIOS = (Q(12), Q(49, 4))


def sqrt_floor(x):
    assert x >= 0
    lo = Q(isqrt(x.numerator * SCALE**2 // x.denominator), SCALE)
    assert lo**2 <= x < (lo + Q(1, SCALE))**2
    return lo


def sqrt_ceil(x):
    lo = sqrt_floor(x)
    return lo if lo**2 == x else lo + Q(1, SCALE)


def quadratic_max(a, b, c, lo, hi):
    values = [a*t*t+b*t+c for t in (lo, hi)]
    if a < 0 and lo < -b/(2*a) < hi:
        values.append(c-b*b/(4*a))
    maximum = max(values)

    # Independent evaluation in coordinates translated to the left edge.
    width = hi-lo
    value, slope = c+lo*(b+a*lo), b+2*a*lo
    if a < 0:
        vertex = max(Q(0), min(width, -slope/(2*a)))
        alternate = value+vertex*(slope+a*vertex)
    else:
        alternate = max(value, value+width*(slope+a*width))
    assert maximum == alternate
    return maximum


def tile(rho, n, box, dual):
    xl, xh, tl, th = box
    if tl > xh:
        return "outside", None, None, None
    th = min(th, xh)
    distance = max(Q(0), tl-xh/(n-2), xl/(n-2)-th)
    curvature = n*(n-2)/4
    mean = (1-(2*n+1)*rho+n*(4-rho)*xh
            +(n*n/4+n/(4*(n-2)))*xh*xh-curvature*distance**2)
    if mean < 0:
        return "mean", mean, None, None

    # Pi = sqrt((2-X)^2-t^2)/2. Retain both t endpoints.
    p_lo = sqrt_floor(((2-xh)**2-th**2)/4)
    p_hi = min(1-xl/2, sqrt_ceil(((2-xl)**2-tl**2)/4))
    assert 0 < p_lo <= p_hi
    J = 2*n*p_lo
    C = 1+n*(1-p_hi)
    norm_guard = rho-mean/J
    denominator = C-mean/J
    if min(norm_guard, denominator) <= 0:
        return None

    harmonic = sqrt_floor(2*n)
    beta = sqrt_floor(2-xh+2*p_lo)
    assert harmonic > 0 and beta > 0
    slope = (n+1)*sqrt_ceil(xh+sqrt_ceil(xh*xh-tl*tl))/beta
    if dual:
        offdiag = max(Q(0), (rho-xh)/(2-xh))
        slope *= sqrt_ceil(1-offdiag)
    base = 1+n*xh+n*n*xh*xh/4-(n+1)*rho
    ceilings = []
    for m in (Q(0), mean):
        weight = n/(C-m/J)**2
        first = m/harmonic
        ceilings.append(quadratic_max(weight*slope**2-n*n/4, 2*weight*slope*first,
                                      base+weight*first**2-m, tl, th))
    upper = max(ceilings)
    if upper < 0:
        return "signed", upper, denominator, norm_guard
    return None


def check_partition(leaves, D):
    breaks = sorted({x for xl, xh, _, _ in leaves for x in (xl, xh)})
    assert breaks[0] == 0 and breaks[-1] == D
    assert sum((xh-xl)*(th-tl) for xl,xh,tl,th in leaves) == D**2
    for a, b in zip(breaks, breaks[1:]):
        edge = Q(0)
        for tl, th in sorted((tl, th) for xl,xh,tl,th in leaves if xl <= a < b <= xh):
            assert edge == tl < th
            edge = th
        assert edge == D
    return len(breaks)-1


@cache
def certify(rho, D, ratios=RATIOS, depth_limit=28, dual=True):
    assert 0 < rho < 1 and 0 < D < Q(1, 5)
    assert ratios and all(n > 2 for n in ratios)
    pending = [((Q(0), D, Q(0), D), 0)]
    leaves = {}
    while pending:
        box, depth = pending.pop()
        for n in ratios:
            proof = tile(rho, n, box, dual)
            if proof is not None:
                assert box not in leaves
                leaves[box] = n, proof, depth
                break
        else:
            if depth == depth_limit:
                return None
            xl, xh, tl, th = box
            if xh-xl >= th-tl:
                x = (xl+xh)/2
                children = ((xl, x, tl, th), (x, xh, tl, th))
            else:
                t = (tl+th)/2
                children = ((xl, xh, tl, t), (xl, xh, t, th))
            pending.extend((child, depth+1) for child in reversed(children))

    slabs = check_partition(leaves, D)
    kinds = Counter(proof[0] for _, proof, _ in leaves.values())
    ratios_used = Counter(n for n, proof, _ in leaves.values() if proof[1] is not None)
    upper = max(proof[1] for _, proof, _ in leaves.values() if proof[1] is not None)
    assert upper < 0
    signed = [proof for _, proof, _ in leaves.values() if proof[0] == "signed"]
    return dict(ceiling=upper, ceiling_e12=-((-upper*SCALE)//1),
                tiles=len(leaves), kinds=dict(kinds),
                ratios={str(n): count for n, count in ratios_used.items()},
                max_depth=max(depth for _, _, depth in leaves.values()),
                checked_closed_x_slabs=slabs, checked_quadratic_maxima=2*len(signed),
                minimum_denominator=min(row[2] for row in signed),
                minimum_norm_guard=min(row[3] for row in signed))
