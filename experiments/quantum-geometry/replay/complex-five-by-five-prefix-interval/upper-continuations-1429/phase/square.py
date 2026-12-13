"""Directed rational continuum bounds for the retained 2-by-2 cap."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().with_name("gram.py")
prior = run_path(str(BASE))
sqrt_floor, sqrt_ceil = prior["sqrt_floor"], prior["sqrt_ceil"]
quadratic_max, check_partition = prior["quadratic_max"], prior["check_partition"]
SCALE = prior["SCALE"]


def tile(rho, n, box, phase_square=True, coupled=True):
    previous = prior["tile"](rho, n, box, True)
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
                ratios=dict(Counter(str(n) for n, row, _ in leaves.values() if row[0] != "outside")),
                max_depth=max(depth for _, _, depth in leaves.values()),
                closed_x_slabs=slabs, minimum_denominator=min(row[2] for row in guarded),
                minimum_norm_guard=min(row[3] for row in guarded))
