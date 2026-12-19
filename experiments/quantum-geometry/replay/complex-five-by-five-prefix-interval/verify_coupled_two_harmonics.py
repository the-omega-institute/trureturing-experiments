"""Exact uniform two-harmonic cap on a closed Chapter 39 parameter box."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt, prod
import json

A = (Q(133, 1000), Q(167, 1250))
Y = (Q(87, 250), Q(44, 125))
DELTA = (Q(0), Q(1, 1000))
TOP = (Q(997, 1000), Q(1))
MARK = Q(5427, 20000)
FOURTH = (Q(67, 250), Q(271, 1000))
FIFTH = (Q(0), Q(1, 1000))
CAP = Q(2953, 1000)
ETA = 3 - CAP
K = Q(20, 621)
RHO = FOURTH[0]
X_LO, X_HI = Q(29, 250), Q(31, 200)
SCALE = 10**12


def budget(a, y, delta):
    return Q(50, 3)*a*a - Q(25, 24)*y*y - Q(5, 6)*delta


CEILING = budget(A[1], Y[0], DELTA[0])


def sqrt_bounds(q):
    assert q >= 0
    i = isqrt(q.numerator*SCALE*SCALE // q.denominator)
    lo, hi = Q(i, SCALE), Q(i+1, SCALE)
    assert lo*lo <= q < hi*hi
    return lo, hi


def latitude(x):
    return (2+K)*(1-x)*(x-ETA)


def diagonal_bound(deficit, other):
    return min(deficit, deficit*(2-RHO+other)/(2-deficit))


def exclusion(box, phases):
    x0, x1, t0, t1 = box
    if t0 > x1:
        return 'geometry', t0-x1
    x0, t1 = max(x0, t0), min(t1, x1)
    u0, u1 = max(Q(0), (x0-t1)/2), (x1-t0)/2
    v0, v1 = (x0+t0)/2, (x1+t1)/2
    product_lo = max(Q(0), (x0*x0-t1*t1)/4)
    product_hi = (x1*x1-t0*t0)/4
    gap = latitude(x0)+(2+K*(x0-ETA))*product_lo-CEILING
    if gap > 0:
        return 'latitude', gap

    entry11 = diagonal_bound(u1, v1)
    entry22 = diagonal_bound(v1, u1)
    z2_hi = 3*x1-(1+x1)*RHO+t1*entry22
    if z2_hi < 0:
        return 'Haar', -z2_hi
    z_hi_lo = sqrt_bounds(z2_hi)[0]
    product_beta_lo = sqrt_bounds(1-x1+product_lo)[0]
    forward_ratio = sqrt_bounds(1+t0/(1-v0))[0]
    reverse_ratio = sqrt_bounds(1-t1/(1-u1))[0]
    forward_force = t1*sqrt_bounds(entry22/(1-v1))[1]
    reverse_force = t1*sqrt_bounds(entry11/(1-u1))[1]

    for p, w, b, root in phases:
        base = w*w+b*x1+p*p*product_hi-w*RHO
        j_hi = base+b*z2_hi
        if j_hi < 0:
            return 'phase mean', -j_hi
        if base > 0:
            continue
        z_lo_lo = sqrt_bounds(-base/b)[0]
        identities = (
            ('forward', (w+p*v0)*forward_ratio, forward_force),
            ('reverse', (w+p*u0)*reverse_ratio, reverse_force),
        )
        for direction, factor, force in identities:
            linear = factor-w*j_hi/(2*b*product_beta_lo)
            if linear <= 0:
                continue
            margin = min(factor*z_lo_lo-force, linear*z_hi_lo-j_hi/root-force)
            if margin > 0:
                return f'{direction} harmonic {p}', margin
    return None


def F(squares):
    e2 = sum(prod(items) for items in combinations(squares, 2))
    return 2*e2-4*sum(squares)+6


def marked_scalar_budget(squares):
    e4 = sum(prod(items) for items in combinations(squares, 4))
    return F(squares)+K*e4


def run():
    if not __debug__:
        raise RuntimeError('The exact checks require assertions.')
    assert 0 < A[0] < A[1] == Q(167, 1250)
    assert Q(3, 10) < Y[0] < Q(7, 20) < Y[1] < 4*A[0]
    assert DELTA[0] == 0 < DELTA[1]
    assert 0 == FIFTH[0] < FIFTH[1] < FOURTH[0] < Q(27, 100) < FOURTH[1]
    assert FOURTH[1] < MARK < TOP[0] < TOP[1] == 1
    trace_min = 2*TOP[0]+MARK+FOURTH[0]+FIFTH[0]
    trace_max = 2*TOP[1]+MARK+FOURTH[1]+FIFTH[1]
    assert trace_min > 3-A[0]-Y[0]
    assert trace_max < 3-A[1]-Q(3, 4)*Y[1]
    marked_corners = product(TOP, TOP, (MARK,), FOURTH, FIFTH)
    marked_slack = budget(A[0], Y[1], DELTA[1])-max(map(marked_scalar_budget, marked_corners))
    assert marked_slack > 0

    # Uniform proof of the middle gap on the marked orthogonal hyperplane.
    x0, x1 = -Q(3, 4), -Q(23, 50)
    assert x0*x0+x1*x1+(x0+x1)**2/3 > Q(5, 4)
    hyperplane_floor = 3-A[1]+x1*Y[1]
    gap_margins = tuple(
        2*z*(hyperplane_floor-2-z)-CEILING for z in (Q(1, 5), Q(1, 2))
    )
    assert hyperplane_floor > Q(13, 5) and hyperplane_floor > Q(5, 2)
    assert min(gap_margins) > 0 and CEILING < Q(1, 2)
    cube_corners = product((Q(0), Q(1)), repeat=4)
    assert min(map(F, cube_corners)) == 0
    four_large = product((Q(1, 2), Q(1)), repeat=4)
    assert min(F(top+(bottom,)) for top in four_large for bottom in (0, 1)) == Q(1, 2)

    assert 0 < ETA < X_LO < X_HI < Q(2, 5)+ETA < (1+ETA)/2
    assert 3*X_HI/(1+X_HI) < 2*RHO
    assert 60-15*RHO > 0
    bracket_gaps = (
        (31+15*X_LO)*RHO-1-60*X_LO-Q(735, 13)*X_LO*X_LO,
        latitude(X_HI)-CEILING,
    )
    assert min(bracket_gaps) > 0

    phases = []
    for p in (Q(15, 16), Q(47, 50)):
        w = 1-p
        b = p*w
        phases.append((p, w, b, sqrt_bounds(2*b)[0]))

    initial = (X_LO, X_HI, Q(0), X_HI)
    stack = [(initial, 0)]
    counts, margins = Counter(), {}
    area = Q(0)
    splits = max_depth = 0
    while stack:
        box, depth = stack.pop()
        x0, x1, t0, t1 = box
        max_depth = max(depth, max_depth)
        outcome = exclusion(box, phases)
        if outcome:
            reason, gap = outcome
            assert gap > 0
            counts[reason] += 1
            margins[reason] = min(gap, margins.get(reason, gap))
            area += (x1-x0)*(t1-t0)
            continue
        assert depth < 28, f'unresolved closed box {box}'
        splits += 1
        if x1-x0 >= t1-t0:
            mid = (x0+x1)/2
            children = ((x0, mid, t0, t1), (mid, x1, t0, t1))
        else:
            mid = (t0+t1)/2
            children = ((x0, x1, t0, mid), (x0, x1, mid, t1))
        stack.extend((child, depth+1) for child in children)

    assert area == (X_HI-X_LO)*X_HI
    assert sum(counts.values()) == splits+1
    floors = {reason: int(gap*SCALE) for reason, gap in margins.items()}
    assert min(floors.values()) > 0
    assert any(reason.startswith('forward harmonic') for reason in counts)
    assert any(reason.startswith('reverse harmonic') for reason in counts)
    return {
        'strict_trace_cap': str(CAP),
        'latitude_budget_upper': str(CEILING),
        'rho4_lower': str(RHO),
        'marked_scalar_budget_slack': str(marked_slack),
        'hyperplane_trace_floor': str(hyperplane_floor),
        'middle_gap_margins': list(map(str, gap_margins)),
        'x_bracket': list(map(str, (X_LO, X_HI))),
        'bracket_gaps': list(map(str, bracket_gaps)),
        'closed_cover_area': str(area),
        'leaf_counts': dict(counts),
        'maximum_depth': max_depth,
        'total_leaves': sum(counts.values()),
        'margin_floors_1e12': floors,
        'minimum_margin_floor_1e12': min(floors.values()),
    }


if __name__ == '__main__':
    print(json.dumps(run(), sort_keys=True, indent=2))
