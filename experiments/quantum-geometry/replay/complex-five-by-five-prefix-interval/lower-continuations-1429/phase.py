"""Exact phase bound using the coefficient Gram inequalities for a pencil and its adjoint."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import isqrt

from canonical import root_floor

SCALE = 10**12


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


def signed_tile(rho, n, box, dual):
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


def reverse_phase_gap(rho, xh, th, p_hi, s, sqrt_floor):
    """Positive gap excludes the tile using the R401 diagonal in E's frame."""
    S = s*s
    root = sqrt_floor(rho)
    small = p_hi/root
    if small >= root:
        return Q(0)
    beta_min = sqrt_floor(1-xh)
    diff = th/(2*beta_min)
    c = root/(S-rho)
    return ((1-xh/2)/s - diff**2/(2*s) - diff**2/(4*s*s*c)
            - small/(S-small**2))*(S-1) - s + root


def orientation_radius(rho):
    return Q(round((1+root_floor(1-rho))/root_floor(rho)*1000),1000)

def tile(rho, n, box, phase_square=True, coupled=True):
    previous = signed_tile(rho, n, box, True)
    if previous is not None or not (phase_square or coupled):
        return previous
    xl, xh, tl, th = box
    th = min(th, xh)
    distance = max(Q(0), tl - xh / (n - 2), xl / (n - 2) - th)
    mean = (1 - (2*n+1)*rho + n*(4-rho)*xh
            + (n*n/4 + n/(4*(n-2)))*xh*xh - n*(n-2)*distance**2/4)
    assert mean >= 0
    p_lo = sqrt_floor(((2-xh)**2-th**2)/4)
    p_hi = min(1-xl/2, sqrt_ceil(((2-xl)**2-tl**2)/4))
    J = 2*n*p_lo
    C = 1+n*(1-p_hi)
    denominator, norm_guard = C-mean/J, rho-mean/J
    if min(denominator, norm_guard) <= 0:
        return None

    a_lo = sqrt_floor(max(Q(0), xl**2-th**2)/4)
    a_hi = sqrt_ceil((xh**2-tl**2)/4)
    coefficient = xh/2 - a_lo**2 - p_lo*a_lo
    base = 1+n*xh+n*n*xh*xh/4-(n+1)*rho
    harmonic = sqrt_floor(2*n)
    beta = sqrt_floor(2-xh+2*p_lo)
    old_credit = max(Q(0), (rho-xh)/(2-xh))
    B = (xh*xh-tl*tl)/4
    h = Q(1)
    cross_denominator = p_lo-mean/J
    use_coupling = coupled and cross_denominator > 0 and n-h > 2
    if use_coupling:
        cross_scale = (1+n+h)/(h*sqrt_floor(2*(n-h)))
    ceiling = None
    for count in (1, 4, 16):
        cuts = {j*mean/count for j in range(count+1)}
        if use_coupling:
            cuts.update(point for point in (Q(1,1000),Q(1,250),Q(2,125),Q(8,125)) if point < mean)
        edges = sorted(cuts)
        upper = []
        for ml, mh in zip(edges, edges[1:] or edges):
            if reverse_phase_gap(rho, xh, th, mh/J, orientation_radius(rho), sqrt_floor) > 0:
                continue
            numerator = (rho-xh)/2-p_hi*(a_hi+mh/J)
            credit = old_credit
            if phase_square and numerator > 0:
                if coefficient <= 0 or numerator > coefficient:
                    continue
                credit = max(credit, numerator/coefficient)
            slope = (n+1)*sqrt_ceil((xh+2*a_hi)*(1-credit))/beta
            bounds = []
            for m in (ml, mh):
                weight = n/(C-m/J)**2
                first = m/harmonic
                bounds.append(quadratic_max(weight*slope**2-n*n/4, 2*weight*slope*first,
                                            base+weight*first**2-m, tl, th))
            bound = max(bounds)
            if use_coupling:
                # q <= cross_scale*(m+B*h*h)/(p_lo-m/J).
                cross = max(base - n*n*tl*tl/4
                            + n*(cross_scale*(m+B*h*h)/(p_lo-m/J))**2 - m
                            for m in (ml, mh))
                bound = min(bound, cross)
            if bound >= 0:
                break
            upper.append(bound)
        else:
            if not upper:
                return "phase-square-credit", None, denominator, norm_guard
            ceiling = max(upper)
            break
    if ceiling is not None:
        return "refined signed", ceiling, denominator, norm_guard
    return None


@cache
def certify(rho, deficit, ratios=(Q(14),), depth_limit=28, phase_square=True, coupled=True):
    assert 0 < deficit < Q(1, 5) and 0 < rho < 1 and all(n > 2 for n in ratios)
    pending = [((Q(0), deficit, Q(0), deficit), 0)]
    leaves = {}
    while pending:
        box, depth = pending.pop()
        xl, xh, tl, th = box
        if tl <= xh:
            C = sqrt_floor(((2-xh)**2-min(th,xh)**2)/4)-xh/2
            gap = rho+C*C-1
            if C > Q(1,2) and gap > 0:
                leaves[box] = None, ('balanced Gram', -gap, None, None), depth
                continue
        for n in ratios:
            proof = tile(rho, n, box, phase_square, coupled)
            if proof is not None:
                assert box not in leaves
                leaves[box] = n, proof, depth
                break
        else:
            if depth == depth_limit:
                return dict(open_tile=box)
            xl, xh, tl, th = box
            if xh-xl >= th-tl:
                x = (xl+xh)/2
                children = ((xl, x, tl, th), (x, xh, tl, th))
            else:
                t = (tl+th)/2
                children = ((xl, xh, tl, t), (xl, xh, t, th))
            pending.extend((child, depth+1) for child in reversed(children))
    slabs = check_partition(leaves, deficit)
    bounds = [row[1] for _, row, _ in leaves.values() if row[1] is not None]
    guarded = [row for _, row, _ in leaves.values() if row[2] is not None]
    ceiling = max(bounds)
    assert ceiling < 0
    return dict(ceiling=ceiling, ceiling_e12=-((-ceiling*SCALE)//1),
                tiles=len(leaves), kinds=dict(Counter(row[0] for _, row, _ in leaves.values())),
                ratios=dict(Counter(str(n) for n, row, _ in leaves.values() if n is not None and row[0] != "outside")),
                max_depth=max(depth for _, _, depth in leaves.values()),
                closed_x_slabs=slabs, minimum_denominator=min((row[2] for row in guarded), default=Q(1)),
                minimum_norm_guard=min((row[3] for row in guarded), default=Q(1)))
