"""Exact lower-tail comparisons at trial 14.29."""
from bisect import bisect_right
from fractions import Fraction as Q
from functools import cache, lru_cache
from hashlib import sha256
from math import isqrt
import json

if not __debug__:
    raise RuntimeError("Replay requires assertions.")

TRIAL = Q(1429, 100)
A = 3 - TRIAL / 5
MARGIN = Q(1, 100000)
SCALE, GRID, OFFSET = 10**12, 50000, Q(1, 10000)
TRACE_CUT = Q(39, 100)
ALPHA, GAMMA, OMEGA = Q(5, 2), Q(125, 16), Q(2125, 64)
HALF, EDGE, CUT = Q(1, 2), Q(249, 1000), Q(1, 50)
BASE_PRICES = tuple(map(Q, "3 7/2 29/8 15/4 13/4 27/8 4 5 9/2 11/4 5/2 2".split()))
NEW_PRICES = tuple(map(Q, "115/32 51/16 57/16 25/8 13/4".split()))
SHARP_PRICES = NEW_PRICES + tuple(price for price in BASE_PRICES if price not in NEW_PRICES)


# From the experiment verify_full_spread.py

def root_floor(x):
    return Q(isqrt(x.numerator*SCALE**2 // x.denominator), SCALE)


def root_ceiling(x):
    r = root_floor(x)
    return r if r*r == x else r+Q(1, SCALE)


def extreme(a, b, c, left, right, maximum=False):
    values = [a*left*left+b*left+c, a*right*right+b*right+c]
    if a != 0 and left < -b/(2*a) < right:
        values.append(c-b*b/(4*a))
    return (max if maximum else min)(values)


def minimum(fun, left, right):
    low, high = fun(left), fun(right)
    mid = fun((left+right)/2)
    # Translate and scale the quadratic to the unit interval.
    a = 2*(low+high-2*mid)
    return extreme(a, high-low-a, low, Q(0), Q(1))


def split(lo, hi):
    mid = (lo+hi)/2
    return (lo, mid), (mid, hi)


def closed_partition(faces, lo, hi):
    assert faces and faces[0][0] == lo and faces[-1][1] == hi
    assert all(left < right for left, right in faces)
    assert all(a[1] == b[0] for a, b in zip(faces, faces[1:]))


def reciprocal_value(v, units):
    remaining = 5-units
    minimum_square = Q(remaining)/(2+3/v-units)
    if remaining > 1 and units < 2:
        minimum_square = max(minimum_square, Q(2-units, remaining-1))
    r = remaining
    x = minimum_square
    return units*(units-1)-4*units+6 + 2*r*(units-2)*x + r*(r-1)*x*x


@cache
def phase_with_ratio(rho, D, n):
    """Bound the determinant via both harmonics on closed (X,t) rectangles."""
    curvature = Q(n*(n-2), 4)
    penalty = (n+1)/rho-1
    harmonic_scale = root_floor(Q(2*n))

    def envelope(x):
        return 1-(2*n+1)*rho + n*(4-rho)*x + (Q(n*n, 4)+Q(n, 4*(n-2)))*x*x

    assert n > 2 and 0 < rho < 1 and envelope(Q(0)) < 0
    left, right = Q(0), D
    for _ in range(14):
        mid = (left+right)/2
        if envelope(mid) < 0:
            left = mid
        else:
            right = mid
    ceiling, tiles = envelope(left), 1
    assert ceiling < 0
    x_faces = [(Q(0), left)] if left > 0 else []
    for i in range(48):
        xl, xh = (left+(D-left)*j/48 for j in (i, i+1))
        x_faces.append((xl, xh))
        cap = envelope(xh)
        if cap < 0:
            ceiling, tiles = max(ceiling, cap), tiles+1
            continue
        # m >= 0 forces t into this outward interval.
        radius = root_ceiling(cap/curvature)
        tl = max(Q(0), xl/(n-2)-radius)
        th = min(xh, xh/(n-2)+radius)
        if tl > th:
            continue
        base = 1+n*xh+Q(n*n, 4)*xh*xh-(1+n)*rho
        C = 1+n*xl/2
        pmin = root_floor(1-xh)
        beta_min = root_floor(2-xh+2*pmin)
        intervals = [(tl, th, 0)]
        t_faces = []
        while intervals:
            lo, hi, depth = intervals.pop()
            distance = max(Q(0), lo-xh/(n-2), xl/(n-2)-hi)
            mcap = cap-curvature*distance**2
            worst = mcap
            if mcap >= 0:
                emax = mcap/(2*n*pmin)
                if emax < min(C, rho):
                    slope = (n+1)*root_ceiling(xh+root_ceiling(xh*xh-lo*lo))/beta_min
                    qmax = (mcap/harmonic_scale+slope*hi)/(C-emax)
                    divisor = C*C-n*qmax*qmax/penalty
                    if divisor > 0:
                        weight = n/divisor
                        # Convexity in m permits the two endpoint checks.
                        worst = max(
                            extreme(weight*slope*slope-Q(n*n, 4),
                                    2*weight*slope*alpha,
                                    base+weight*alpha*alpha-m, lo, hi, maximum=True)
                            for m in (Q(0), mcap) for alpha in (m/harmonic_scale,)
                        )
            if worst < 0:
                ceiling, tiles = max(ceiling, worst), tiles+1
                t_faces.append((lo, hi))
            elif depth == 8:
                return None
            else:
                intervals.extend((a, b, depth+1) for a, b in split(lo, hi))
        if tl == th:
            assert t_faces == [(tl, th)]
        else:
            closed_partition(sorted(t_faces), tl, th)
    closed_partition(x_faces, Q(0), D)
    return ceiling, tiles


def budget(y):
    return Q(25, 24)*((4*A)**2-y*y)


# From the experiment full-spread-1432/replay_1432.py

def grid_floor(x, size=GRID):
    return Q(x*size//1, size)


def signed_pair(beta, slope, weight, upper, zl, zh):
    sign = min(beta+slope*zl, beta+slope*zh)
    if sign <= 0:
        return None
    radical = Q(5, 4)*weight**2
    gap = extreme(slope*slope+radical, 2*beta*slope-2*radical*upper,
                  beta*beta, zl, zh)
    return (sign, gap) if gap > 0 else None


# From the experiment full-spread-1431/west.py

def verify_moments():
    axes = [tuple(Q(i == j) for j in range(4)) for i in range(4)]
    equal = [(Q(1,20), row) for row in axes] + [(Q(4,5), (Q(1,4),)*4)]
    pair = [
        (Q(1,20), axes[0]), (Q(1,20), axes[1]),
        (Q(1,15), (Q(1,2), Q(1,2), Q(0), Q(0))),
        (Q(5,9), (Q(1,5), Q(1,5), Q(3,10), Q(3,10))),
        (Q(5,36), (Q(1,5), Q(1,5), Q(3,5), Q(0))),
        (Q(5,36), (Q(1,5), Q(1,5), Q(0), Q(3,5))),
    ]
    for rule, target in ((equal, (Q(17,320),)*4), (pair, (Q(111,2000),)*2)):
        assert sum(w for w, _ in rule) == 1
        assert all(w > 0 and sum(row) == 1 and min(row) >= 0 for w, row in rule)
        for i in range(4):
            assert sum(w*row[i] for w, row in rule) == Q(1,4)
            for j in range(4):
                assert sum(w*row[i]*row[j] for w, row in rule) == Q(1+(i==j),20)
        # Combine t=1 and t=1/6 and check all balanced quartic coordinate moments.
        assert Q(1,25)+Q(24,25)*Q(1,6)**2 == Q(1,15)
        assert Q(24,25)*Q(1,6)*Q(5,6)*Q(1,4) == Q(1,30)
        assert Q(24,25)*Q(5,6)**2*Q(1,10) == Q(1,15)
        assert Q(24,25)*Q(5,6)**2*Q(1,20) == Q(1,30)
        assert tuple(sum(w*row[i]**4 for w,row in rule) for i in range(len(target))) == target
    assert 625*Q(17,320) == Q(2125,64) and 625*Q(111,2000) == Q(555,16)
    for rule, cubic_weight in ((equal,Q(125,16)),(pair,Q(65,8))):
        assert all(125*sum(w*row[i]**3 for w,row in rule) == cubic_weight for i in (0,1))


# From the experiment full-spread-1430/low_comparisons.py

def perpendicular_first_order_gap(trace, edge, upper, k, budget, s_min, spread_lo):
    # A marked spectrum in this interval has R >= trace - 2 - t.
    # Verify uniform caps on each of three closed intervals of t.
    faces = [edge, Q(7,20), Q(17,40), upper]
    assert faces == sorted(set(faces))
    for a, b in zip(faces, faces[1:]):
        r = trace-2-b
        P = (2+k)*a
        Rmax = budget/P
        J = 2+k*(1+2*a)
        f_cap = next((Q(i,1000) for i in range(100,241)
                      if 2*P*Q(i,1000)+J*Q(i,1000)**2 > budget), None)
        if f_cap is None or not 0 < f_cap < min(a,r,Q(1,3)) or Rmax >= 1:
            return False
        if 2*(b+2*f_cap-1)+k*(f_cap**2*(1+b)+2*b*f_cap) >= 0:
            return False
        H_floor = 1+(s_min-f_cap)/2
        G_hi = 5*k*b
        if (2+b+Rmax+8*f_cap >= 8 or H_floor <= 0
                or J*(r-f_cap) < G_hi*H_floor or G_hi/(5*spread_lo) >= Q(5,6)):
            return False
        if any(((2+k)+5*k*H_floor)*t*(trace-2-t) <= budget for t in (a,b)):
            return False
    return True


def perpendicular_restart_gap(trace, edge, upper, base_k, budget, s_min, spread_lo, root_ceiling):
    # Restart the same Haar budget with this perpendicular slice as center.
    for left, right in zip((edge,Q(7,20),Q(17,40)), (Q(7,20),Q(17,40),upper)):
        assert left < right
        minimum_product = min(t*(trace-2-t) for t in (left,right))
        if minimum_product <= 0:
            return False
        residual = budget-2*minimum_product
        if residual < 0:
            continue
        v = root_ceiling(residual/3)
        k = max(base_k, 1/(9*(3+2*v)))
        r, P, J = trace-2-right, (2+k)*left, 2+k*(1+2*left)
        Rmax = budget/P
        fc = next((Q(i,1000) for i in range(100,241)
                   if 2*P*Q(i,1000)+J*Q(i,1000)**2 > budget), None)
        if fc is None or not 0 < fc < min(left,r,Q(1,3)) or Rmax >= 1:
            return False
        if 2*(right+2*fc-1)+k*(fc**2*(1+right)+2*right*fc) >= 0:
            return False
        H = 1+(s_min-fc)/2
        G = 5*k*right
        if 2+right+Rmax+8*fc >= 8 or H <= 0 or J*(r-fc) < G*H or G/(5*spread_lo) >= Q(5,6):
            return False
        if (2+k+5*k*H)*minimum_product <= budget:
            return False
    return True


def enhanced_gap(trace, edge, upper, base_k, budget, s_min, spread_lo, root_ceiling):
    # Tighten the forbidden-mark interval mechanically when one of its coarse
    # comparisons is insufficient. Every child interval is closed.
    def check(left, right, depth):
        r = trace - 2 - right
        product = min(t*(trace-2-t) for t in (left,right))
        if product <= 0:
            return False
        residual = budget - 2*product
        if residual < 0:
            return True
        v = root_ceiling(residual/3)
        k = max(base_k, 1/(9*(3+2*v)))
        P, J = (2+k)*left, 2+k*(1+2*left)
        Rmax = budget/P
        if r > Rmax:
            return True
        fc = next((Q(i,1000) for i in range(70,241)
                   if 2*P*Q(i,1000)+J*Q(i,1000)**2 > budget), None)
        if (fc is not None and 0 < fc < min(left,r,Q(1,3)) and Rmax < 1
                and 2*(right+2*fc-1)+k*(fc**2*(1+right)+2*right*fc) < 0):
            top = next((d for i in range(1,31) for d in (Q(i,200),)
                        if Rmax+2*d < 1 and P > 2*d
                        and P*r+2*d*(1-r-d) > budget), None)
            tcap = 2+right+Rmax+8*fc
            alpha = Q(0)
            if top is not None:
                alpha = min(1/right-1, 1/(Rmax+top)-1, 8/tcap-1)
            if tcap <= 8:
                for gain in (alpha, Q(0)):
                    H = 1+(1+gain)*(s_min-fc)/2
                    G = 5*k*right
                    if (H > 0 and J*(r-fc) >= G*H
                            and G*(1+gain)*Rmax/(5*spread_lo) <= Q(5,6)
                            and (2+k+5*k*H)*product > budget):
                        return True
        middle = (left+right)/2
        return depth > 0 and check(left,middle,depth-1) and check(middle,right,depth-1)

    return check(edge, upper, 5)


def scaled_completion_floor(rho, D, d_min, slope_fraction, b_cap, root_up):
    assert Q(0) < rho <= Q(1, 2)
    assert 0 <= d_min <= D and 0 < CUT < D < Q(1, 5)
    assert 0 < b_cap <= Q(3, 5) and b_cap <= slope_fraction <= 1-D
    g = OMEGA*slope_fraction
    beta = root_up(b_cap)
    assert beta >= 0 and beta*beta >= b_cap
    loss = 2/(1-CUT)+beta*(1/(1-CUT)**2+Q(3, 2)/(1-CUT))
    factor_loss = 1+3*ALPHA/(GAMMA*(1-CUT))
    assert factor_loss*CUT < 1
    remaining_slope = g-ALPHA*(2*rho*loss+factor_loss*rho*rho)
    assert remaining_slope >= 0
    return min(ALPHA*rho*rho+remaining_slope*d_min, g*CUT)


def witness_cubic(fl, top, hi, D, slope_fraction, b_cap, root_up):
    assert b_cap <= slope_fraction <= 1-D and 0 <= top < hi
    if fl == 0:
        return Q(0)
    g = OMEGA*slope_fraction
    overlap = root_up(Q(5, 8)*top*(2*hi-top))
    best = Q(0)
    for portion in (Q(1, 4), Q(1, 2), Q(3, 4)):
        d1 = D+portion*(1-slope_fraction-D)
        r = OMEGA*(1-d1)-g
        if r <= 0 or d1 <= D:
            continue
        assert D < d1 < 1
        c3 = GAMMA*(1-d1)
        correction = root_up(d1**3/(1-d1))
        far = g*(d1-D)
        for b0 in (Q(1, 100), Q(1, 25), Q(1, 10)):
            eta2 = min((root_up(b0*fl)+overlap+correction)**2, 3*d1/(1-d1))
            best = max(best, min(r*b0, r*c3*fl/(r+c3*eta2), far))
    return best


def verify_mixed_weights():
    flat = (Q(1, 4),)*4
    axes = [tuple(Q(i == j) for i in range(4)) for j in range(4)]
    rule = [(Q(1, 20), row) for row in axes] + [(Q(4, 5), flat)]
    assert sum(w for w, _ in rule) == 1
    for i in range(4):
        assert sum(w*x[i] for w, x in rule) == Q(1, 4)
        for j in range(4):
            assert sum(w*x[i]*x[j] for w, x in rule) == Q(1+(i == j), 20)
        expected = (Q(5, 2), Q(125, 16), Q(2125, 64))
        assert tuple(5**d*sum(w*x[i]**d for w, x in rule)
                     for d in (2, 3, 4)) == expected
    assert Q(3, 5) <= Q(4, 5)**2
    for n in range(5):
        for bottom in (0, 1):
            squares = [Q(1)]*n + [Q(1,2)]*(4-n) + [Q(bottom)]
            assert (sum(squares)-2)**2+2-sum(x*x for x in squares) >= Q(1, 2)
    for units, choose_four in enumerate((0, 0, 0, 0, 1, 5)):
        assert choose_four-units+3 >= 0


def verify_atom_moments():
    # Conditional squared coordinates in the side space C^4.
    atom = (Q(1), Q(0), Q(0), Q(0))
    rest_axes = [tuple([Q(1,5)] + [Q(4,5)*(j == i) for j in range(3)])
                 for i in range(3)]
    flat = (Q(1,5),) + (Q(4,15),)*3
    rule = [(Q(1,16), atom), (Q(45,64), flat)]
    rule += [(Q(5,64), row) for row in rest_axes]
    assert sum(p for p,_ in rule) == 1
    assert all(p > 0 and min(row) >= 0 and sum(row) == 1 for p,row in rule)
    for i in range(4):
        assert sum(p*row[i] for p,row in rule) == Q(1,4)
        for j in range(4):
            assert sum(p*row[i]*row[j] for p,row in rule) == Q(1+(i == j),20)
    # t=1/6 mixed latitude and t=1 center reproduce the full balanced moments.
    t, center, mixed = Q(1,6), Q(1,25), Q(24,25)
    assert center + mixed*t*t == Q(1,15)
    assert mixed*t*(1-t)/4 == Q(1,30)
    assert mixed*(1-t)**2/10 == Q(1,15)
    assert mixed*(1-t)**2/20 == Q(1,30)
    assert 3/(25*mixed*rule[0][0]) == 2


def base_deficit(rho):
    return grid_floor((Q(".501")+Q(".117")*rho)*rho, 100000)-OFFSET


@lru_cache(maxsize=None)
def base_phase(rho):
    D = base_deficit(rho)
    assert 0 < D < Q(1, 5)
    for n in range(8, 61):
        if (2*n+1)*rho > 1:
            result = phase_with_ratio(rho, D, n)
            if result is not None:
                ceiling, tiles = result
                assert ceiling < 0
                return n, ceiling, tiles
    raise AssertionError(("phase", str(rho), str(D)))


@lru_cache(maxsize=None)
def first_order_gap(*bounds):
    return (
        perpendicular_first_order_gap(*bounds)
        or perpendicular_restart_gap(*bounds, root_ceiling)
        or enhanced_gap(*bounds, root_ceiling)
    )


# R364 fixed edge and the R365 spectral dispatch.


def endpoint_reserves(edge, trace, k, budget):
    return tuple((2+k)*t*(trace-2-t)-budget for t in (edge, HALF))


@lru_cache(maxsize=8192)
def spectral_rank(trace, k, budget, side, lo, first_order):
    assert 0 < budget < HALF and k > 0
    if trace > 2 + 3*EDGE and min(endpoint_reserves(EDGE, trace, k, budget)) > 0:
        return 'fixed_endpoints', EDGE
    if trace <= Q(27,10):
        return None
    edge = min(Q(3,10), (trace-2)/3-MARGIN)
    assert 0 < edge <= Q(3,10) and trace > 2+3*edge
    if min(endpoint_reserves(edge, trace, k, budget)) > 0:
        return 'variable_endpoints', edge
    if first_order(trace, edge, HALF, k, budget, side, lo):
        return 'first_order_restart', edge
    return None


# R380 checks upward adjustments to the harmonic deficit at the same erasure.
@lru_cache(maxsize=None)
def sharp_phase_row(rho):
    original = base_deficit(rho)
    if rho >= Q(29, 100):
        for gain in (Q(1, 10000), Q(1, 20000), Q(1, 50000)):
            deficit = original + gain
            for ratio in (8, 9, 10, 11, 12):
                if (2*ratio+1)*rho > 1:
                    proof = phase_with_ratio(rho, deficit, ratio)
                    if proof is not None:
                        ceiling, tiles = proof
                        assert ceiling < 0 < tiles
                        return deficit, (ratio, ceiling, tiles)
    return original, None


def legacy_phase(rho):
    """Harmonic floor including the finer-grid adjustments."""
    original, proof = sharp_phase_row(rho)
    if Q(29, 100) <= rho <= Q(8, 25):
        for gain in (Q(1, 32000), Q(1, 64000)):
            for n in (10, 9, 11, 12, 8):
                verified = phase_with_ratio(rho, original+gain, n)
                if verified is not None:
                    return original+gain, (n, *verified)
    return original, proof or base_phase(rho)


# R370–R375 completion refinement and perpendicular witness floors.
CUTOFF = Q(1, 10)
STEPS = 160
EDGES = tuple(i * CUTOFF / STEPS for i in range(STEPS + 1))
STEP = Q(1, 25600)


@lru_cache(maxsize=65536)
def coefficient(rho, price, right):
    p = 1 - right
    m = ALPHA*p**2/(p+3*ALPHA*right/GAMMA)
    q = OMEGA*p-price
    e = right*(1/p**2+Q(3,2)/p)
    v = max(Q(0), rho-2*right/p)
    assert m > 0 and q > 0
    return m*q*v*v/(q+m*e*e)


@lru_cache(12288)
def completion_coefficients(rho, price):
    values = []
    for right in EDGES[1:]:
        h = 1 - right
        m = ALPHA*h*h/(h + 3*ALPHA*right/GAMMA)
        q = OMEGA*h-price
        e = right*(1/h**2 + Q(3,2)/h)
        v = max(Q(0),rho-2*right/h)
        assert m > 0 and q > 0
        values.append(m*q*v*v/(q+m*e*e))
    tail = [(price*CUTOFF, None)]
    for i in range(STEPS-1,-1,-1):
        tail.append(min((price*EDGES[i]+values[i],(EDGES[i],EDGES[i+1])), tail[-1], key=lambda t: t[0]))
    return values, tuple(reversed(tail))


def coarse_completion(rho, price, lower):
    if lower >= CUTOFF:
        return price*lower,None
    index = bisect_right(EDGES, lower)-1
    values, tail = completion_coefficients(rho,price)
    partial = price*lower+values[index],(lower,EDGES[index+1])
    return min(partial,tail[index+1],key=lambda row:row[0])


@lru_cache(maxsize=32768)
def completion(rho, price, lower):
    if lower >= CUTOFF:
        return price*lower, None
    coarse, _ = completion_coefficients(rho, price)
    start = bisect_right(EDGES, lower)-1
    best = price*CUTOFF, None
    # The tail and processed intervals store certified lower bounds. An
    # interval with a lower bound above their minimum can be dropped.
    tiles = sorted((price*max(lower, EDGES[i])+coarse[i],
                    max(lower, EDGES[i]), EDGES[i+1])
                   for i in range(start, STEPS))
    for floor, a, h in tiles:
        if floor >= best[0]:
            break
        pending = [(floor, a, h)]
        while pending:
            floor, a, h = pending.pop()
            if floor >= best[0]:
                continue
            if h-a <= STEP:
                best = floor, (a,h)
                continue
            mid = (a+h)/2
            pending.append((price*mid+coefficient(rho, price, h), mid, h))
            pending.append((price*a+coefficient(rho, price, mid), a, mid))
    assert best[0] >= coarse_completion(rho, price, lower)[0]
    return best


def checked_root_floor(x):
    root = Q(isqrt((x * SCALE**2).numerator // (x * SCALE**2).denominator), SCALE)
    assert root**2 <= x < (root + Q(1, SCALE))**2
    return root


# Closed roots independently reconstructed by R368.


# Marked, pair, cofactor and mixed comparisons from the effective 14.30 band,
# specialized with the R365 fixed guard and R370–R380 lower-tail changes.


def erased_floor(u, residual_trace, fifth_square):
    return min(u, residual_trace - fifth_square)


def factored_marked_affine(hi, u, k, P, J, G, B, top_cap, fl, fh, Rl, Rh, delta_floor,
                           *, cross_loss=2):
    """R411 marked floor at the left z endpoint and its slope.

    Rh is a bound on the directed R range of the chosen sign. The
    first-order weight uses max(u, R+d), even on the small sign.
    """
    if not 0 < delta_floor <= top_cap:
        return None
    Wl, Wh = Rl-fh, Rh-fl
    if not (0 < Wl <= Wh and 1-Wh-2*top_cap > 0 and max(u, Rh+top_cap) < 1):
        return None
    a = 1-Wh-top_cap
    q = max(u, Rh+delta_floor)
    H = 1+(1-A-hi-fh)/2
    chi = (Rh+top_cap-fl)/(u+Rh+top_cap)
    gain = 2*delta_floor*(1-Wh-delta_floor)
    e_gain = delta_floor*((u+fl)*(1-Wh-delta_floor)-u*fh+u*fl*(2-Wh-delta_floor))
    e_slope = (u+fl)*(1-Wh-2*top_cap)-u*fh+u*fl*(2-Wh-2*top_cap)
    drift = 2*(1-Wh-2*top_cap)+k*e_slope
    square = root_ceiling(fh*delta_floor)
    penalty = cross_loss*G*chi*square
    penalty_slope = penalty/(2*delta_floor)
    incidence_bounds = [(Q(2,3)*fl, 1+fh/3)]
    for t in map(Q, ('1/40', '7/200', '1/20', '3/40', '1/10', '3/20', '1/4')):
        incidence_bounds.append((root_floor(fl)-(1-fl)*t/2, root_ceiling(fh)/2+1/(4*t)))
    marked = P*Rl+J*min(fl*(Rl-fl), fh*(Rl-fh))+gain+k*e_gain
    candidates = []
    for m, gamma in incidence_bounds:
        incidence = max(Q(0), H-1+m)
        weight = H+(1/q-1)*max(Q(0), incidence-gamma*delta_floor)
        lipschitz = incidence/q**2+(1/q-1)*gamma
        if drift >= G*(Wh+a*delta_floor)*lipschitz+penalty_slope:
            cost = marked+G*(Wl+a*delta_floor)*weight-penalty-B-MARGIN
            rate = P+J*fl+G*weight
            candidates.append((cost, rate))
    return max(candidates, default=None)


def band(lo, hi, u, *, deficit, marked_deficit, accepted, factored_branches=(),
         r415=False):
    from directed import completion as directed_completion, monotone_witness

    prices = SHARP_PRICES
    assert 0 < lo <= hi < 4*A and 0 < u < Q(1, 2)
    counts = (1-A-A/u, 1+A-A/u)
    assert min(counts) > 0
    B = budget(lo)
    v = root_floor(B/6)+Q(1, SCALE)
    assert 0 < v < Q(1,4) and 6*v*v > B
    assert min(reciprocal_value(v, i) for i in range(6)) == 6*v*v
    k = 1/(9*(3+2*v))
    c0 = Q(2125,64)*k
    c_pair0 = Q(555,16)*k
    P, J, G = (2+k)*u, 2+k*(1+2*u), 5*k*u

    def s(y):
        return 1-A-y

    def r0(y):
        return s(y)-u

    bare = minimum(lambda y: P*r0(y)-budget(y), lo, hi)
    assert bare <= MARGIN
    r, Rmax = r0(hi), B/P
    coarse = next(Q(i, 1000) for i in range(100, 201)
                  if 2*P*Q(i,1000)+J*Q(i,1000)**2 > B+MARGIN)
    assert 0 < coarse < min(u,r,Q(1,3)) and r <= Rmax < 1
    assert 2*(u+2*coarse-1)+k*(coarse**2*(1+u)+2*u*coarse) < 0
    assert s(hi) > coarse
    top_cap = next(d for i in range(50, 101) for d in (Q(i,1000),)
                   if Rmax+2*d < 1 and P > 2*d and
                   minimum(lambda y: P*r0(y)+2*d*(1-r0(y)-d)-budget(y),lo,hi)>MARGIN)
    Xmax = Rmax+top_cap
    assert Rmax+2*top_cap < 1 and P > 2*top_cap
    assert Xmax+u < 2
    top_reserve = minimum(
        lambda y: P*r0(y)+2*top_cap*(1-r0(y)-top_cap)-budget(y), lo, hi)
    assert top_reserve > MARGIN
    young = Q(".18")
    cross_factor = Xmax/(u+Xmax)
    cross_penalty = G**2*cross_factor**2/young
    gamma = 1+coarse/3
    leverage = (2*G/3)*(1/max(u,Rmax)-1)
    assert leverage > 0
    debit = G*((s(lo)/2+coarse/6)/r+(1-r)*gamma)
    delta_credit = 2*(1-Xmax)-young-debit
    side_debit = G/(5*lo)
    cross_loss = 2
    if r415:
        assert top_cap <= Q(13,200) and u+Xmax <= 1-top_cap
        cross_loss = Q(3,2)
        assert 2/(1-top_cap) < cross_loss**2
        # Debit the two non-fifth incidences against the same spread budget.
        side_debit += 2*k*coarse*(u+Xmax)/lo
    assert delta_credit > 0 and side_debit < Q(5, 6)

    # For R >= u, retain the positive f-squared term with a directed R cap.
    large = P+G
    small = P+G*(1+s(hi)/(2*u))
    branches = [
        (large, J-G/(2*max(u,Rmax)),
         G*(Q(3,2)+s(lo)/(2*max(u,r)))+cross_penalty,
         MARGIN-minimum(lambda y: large*r0(y)+G*s(y)/2-budget(y), lo, hi),
         max(Q(0),u-r0(lo)), Rmax-r),
        (small, J-G/(2*u), G*(1+s(hi)/(2*u))+cross_penalty,
         MARGIN-minimum(lambda y: small*r0(y)-budget(y), lo, hi),
         Q(0), min(u-r,Rmax-r)),
    ]

    assert Q(4,5)**2+TRACE_CUT**2+(Q(4,5)+TRACE_CUT)**2/3 > Q(5,4)
    cut = min(Q(1,4), grid_floor((1-A-TRACE_CUT*hi)/3,1000)-Q(".001"))
    assert 0 < cut <= Q(1,4) and 3-A-TRACE_CUT*hi > 2+3*cut and B < Q(1,2)
    cut_reserve = min(minimum(lambda y: (2+k)*t*(1-A-t-TRACE_CUT*y)-budget(y),
                              lo, hi) for t in (cut, Q(1,2)))


    evaluated = {}

    def visit_branch(branch_index, branch_values):
        rate, curvature, penalty, slack, branch_lo, branch_hi = branch_values
        branch_name = ("R >= u", "R <= u")[branch_index]
        assert curvature > 0
        pack_slope = (J if rate == large else curvature)+leverage
        curvature += leverage
        # f times (pack_slope*(r+z) - penalty - curvature*f).
        def packing(f):
            return f*(pack_slope*r-penalty-curvature*f)

        assert packing(coarse) > 0
        branch_hi = min(branch_hi, slack/rate)
        assert 0 <= branch_lo <= branch_hi
        witness_guard = branch_hi < lo/5 and cut_reserve > 0
        def trace_floor(upper_z):
            if upper_z >= lo:
                return Q(0)
            return 3-A+(lo-upper_z)/4-root_ceiling(Q(15,16)*upper_z*(2*hi-upper_z))
        def local_guard(T_perp):
            return spectral_rank(T_perp, k, B, s(hi), lo, first_order_gap)
        def cubic_floor(f_lower, T_perp, pure_share, cubic_weight, top):
            # Lower bound for two witnesses using only pure cubic coefficients
            # and the allocated part of the pure fourth powers.
            w = 3-T_perp
            best = Q(0)
            for d0 in (Q(1,5),Q(3,10),Q(2,5)):
                q = 3*d0/(1-d0)
                if top <= lo:
                    witness_overlap = root_ceiling(Q(5,8)*top*(2*hi-top))
                    correction = root_ceiling(d0**3/(1-d0))
                    high = pure_share*min((1-d0)*(d0-w), Q(3,10)*(Q(7,10)-w), (Q(7,10)-w)/8)
                    joint = Q(0)
                    # Choose the first coefficient direction in the kernel of
                    # the overlap with the marked matrix. Restart in its
                    # coefficient orthogonal complement to choose the second.
                    for overlap in (Q(0), witness_overlap):
                        one = Q(0)
                        for beta in (Q(1,50), Q(1,20), Q(1,10), Q(1,4), Q(1,2)):
                            eta = root_ceiling(beta*f_lower)+overlap+correction
                            qb = min(q,eta**2)
                            low = (1-d0)*min(pure_share*beta,
                                cubic_weight*pure_share*f_lower/(pure_share+cubic_weight*qb))
                            one = max(one,min(low,high))
                        joint += one
                    best = max(best,joint)
                low = (1-d0)*cubic_weight*pure_share*f_lower/(pure_share+cubic_weight*q)
                high = pure_share*min((1-d0)*(d0-w), Q(3,10)*(Q(7,10)-w), (Q(7,10)-w)/8)
                best = max(best, 2*min(low,high))
            return best

        def cofactor(zl, zh, fl, fh, extra_side_debit=0, local_k=k):
            Wlo, Whi = r+zl-fh, min(Rmax,r0(lo)+zh)-fl
            if Wlo > Whi:
                return None
            x = 2-A-hi-fh
            assert 1 < x < 2 and Wlo > 0
            p_lo = u*Wlo
            signal = p_lo*(x*x+(x-1)**2)/20
            mu = 3+Q(3,4)*hi
            trace = 5+3*hi+2*fh
            g = Q(3,160)*(2+u+Whi+root_ceiling(2*(u+Whi+top_cap)))
            signal_amp = root_floor(signal)
            residual_amp = root_ceiling(g*fh*trace*(trace+mu))
            if signal_amp <= residual_amp:
                return Q(0)
            assert mu < trace
            debit = p_lo*(4*x-2)/(50*lo)+2*root_ceiling(signal)*root_ceiling(g*fh)*Q(6,5)/lo
            if side_debit+extra_side_debit+25*local_k*debit >= Q(5, 6):
                return Q(0)
            return 25*local_k*(signal_amp-residual_amp)**2

        def compare(zl, zh, fl, fh):
            if 2*fl > min(Rmax,r0(lo)+zh)+top_cap:
                return "empty", None, None, None
            # The secant lower bound uses z >= zl on the change in f.
            left = packing(fl)
            secant = pack_slope*(r+zl)-penalty-curvature*(fl+fh)
            left += min(Q(0),secant)*(fh-fl)
            z_rate = rate+pack_slope*fl
            delta_floor = max(Q(0), 2*fl-r0(lo)-zh,
                              marked_deficit(lo, hi, zl, zh, fl, fh, u, top_cap))
            Rl, Rh = r+zl, min(Rmax,r0(lo)+zh)
            if Rl > Rh:
                return "empty", None, None, None
            q_hi = max(u,Rh)
            Wlo = Rl-fh
            assert Wlo > 0 and q_hi < 1
            credit = delta_credit*delta_floor
            gain = Q(2,3)*fl
            cap_baseline = G*Wlo*(1/q_hi-1)*gain
            h = 1+(s(hi)-fh)/(2*q_hi)
            direct = P*Rl+J*min(fl*(Rl-fl),fh*(Rl-fh))+G*h*Wlo
            direct += credit+cap_baseline-cross_penalty*fh-B-MARGIN
            assert J > G/(2*q_hi)
            joint = min(minimum(
                lambda y: P*(r0(y)+zl) + J*f*(r0(y)+zl-f)
                + G*(1+(s(y)-f)/(2*q_hi))*(r0(y)+zl-f)-budget(y), lo, hi)
                for f in (fl, fh))
            joint += credit+cap_baseline-cross_penalty*fh-MARGIN
            direct = max(direct, joint)
            direct_rate = P+J*fl+G*h
            local_base = G*Wlo*(1/q_hi-1/max(u,Rmax))*gain
            left += credit+local_base-slack
            if direct > left+z_rate*zl:
                left, z_rate = direct-direct_rate*zl, direct_rate
            extra = Q(0)
            for t in (Q(1,40), Q(7,200), Q(1,20), Q(3,40), Q(1,10), Q(3,20), Q(1,4)):
                gain_lo = min(root_floor(f)-(1-f)*t/2-2*f/3 for f in (fl,fh))
                if gain_lo <= 0:
                    continue
                gain_hi = root_ceiling(fh)-(1-fh)*t/2-2*fl/3
                gamma_joint = root_ceiling(fh)/2+1/(4*t)
                debit_extra = G*(gain_hi/r+(1-r)*max(Q(0),gamma_joint-gamma))
                if debit_extra <= delta_credit:
                    extra = max(extra, G*Wlo*(1/q_hi-1)*gain_lo-debit_extra*delta_floor)
            left += extra
            if branch_name in factored_branches:
                directed_upper = min(u, Rh) if branch_name == "R <= u" else Rh
                affine = factored_marked_affine(
                    hi, u, k, P, J, G, B, top_cap, fl, fh, Rl, directed_upper,
                    delta_floor, cross_loss=cross_loss)
                if affine is not None and affine[0] > left+z_rate*zl:
                    value, z_rate = affine
                    left = value-z_rate*zl
            if r415:
                incidence_rate = 5*k*(1-top_cap)*fl*2*s(hi)
                left += incidence_rate*(u+r-fh)
                z_rate += incidence_rate
            # The packed marked cost spends part of the common Haar budget.
            R_lower = r+zl
            pack_floor = min(f*(R_lower-f) for f in (fl,fh))
            mark_floor = 2*u*R_lower + 2*pack_floor
            gain_defect = max(Q(0), B-mark_floor)
            mean_v = root_ceiling(gain_defect/48)
            if mean_v < v:
                left += (1/(9*(3+2*mean_v))-k)*(u*R_lower+(1+2*u)*pack_floor)
            k_aug = k
            c, c_pair = c0, c_pair0
            extra_side_debit = Q(0)
            # On this latitude, every direction can be made a cubature
            # atom of mass 1/16 before the circle phase average.
            atom_v = root_ceiling(gain_defect/3)
            k_aug = max(k, 1/(9*(3+2*atom_v)))
            c = c0*k_aug/k
            c_pair = c_pair0*k_aug/k
            assert 2+u+Rmax+8*coarse < 8
            R_upper = min(Rmax,r0(lo)+zh)
            alpha = min(1/max(u,R_upper+top_cap)-1, 8/(2+u+R_upper+8*fh)-1)
            assert alpha >= 0
            H_lower = 1+(1+alpha)*(s(hi)-fh)/2
            extra_side_debit = (k_aug-k)*u*(1+alpha)*R_upper/lo
            assert side_debit+extra_side_debit < Q(5,6)
            G_extra = 5*(k_aug-k)*u*H_lower
            left += G_extra*(r-fh)
            z_rate += G_extra
            mark_sign = left+z_rate*zl
            if mark_sign > 0:
                return "marked", mark_sign, None, None
            # A comparison may retain the orthogonal degree-two coefficient.
            for j2 in (Q(0), None):
                if j2 is None:
                    j2 = cofactor(zl, zh, fl, fh, extra_side_debit, k_aug)
                    if j2 is None:
                        return "empty", None, None, None
                    if not j2:
                        break
                if mark_sign+j2 > 0:
                    return "cofactor", mark_sign+j2, None, None
                erased = erased_floor(u, r+zl, fh)
                rho = grid_floor(erased)
                if rho <= 0:
                    continue
                assert rho <= erased < rho+Q(1,GRID)
                D = max(deficit(rho), min(Q(19999,100000),(rho+fl)/(2*(1-fl)+rho)))
                assert 0 < D < Q(1,5)
                completion_deficit = min(D, fl/(2-fl))
                weight = c*(1-D)
                # Only the part with insufficient marked cost needs a witness.
                top = min(zh, -(left+j2)/z_rate)
                assert zl <= top <= zh
                T_perp = trace_floor(top)
                local_rank = local_guard(T_perp)
                if not witness_guard and local_rank is None:
                    continue
                route, edge = local_rank or ('branch_trace', cut)
                sign4 = min(left+j2+weight*(-4*A+lo+2*D+2*completion_deficit)+(z_rate-weight)*z
                            for z in (zl,top))
                if not j2 and local_rank is not None and edge >= Q(1,8):
                    charge = cofactor(zl, zh, fl, fh, extra_side_debit, k_aug)
                    if charge is None:
                        return "empty", None, None, None
                    for price in prices:
                        if price >= OMEGA*edge:
                            continue
                        c_floor, interval = directed_completion(rho,price,completion_deficit)
                        assert OMEGA*edge - price >= 0
                        w_floor = monotone_witness(fl,top,hi,D,edge,price,root_ceiling)
                        g = k_aug*price
                        mixed = min(left+2*k_aug*(c_floor+w_floor)+g*(-4*A+lo+2*D)+(z_rate-g)*z
                                    for z in (zl,top))
                        reserve = mixed+charge/3
                        if reserve > 0:
                            accepted[branch_name,(zl,zh,fl,fh)] = (price,c_floor,w_floor,charge,mixed,completion_deficit,k_aug,interval,rho,D,edge,top,left,z_rate,T_perp)
                            return "mixed_exchange", reserve, None, rho
                if not j2 and local_rank is not None:
                    b_cap = 2*edge
                    for slope_fraction in (1-D, b_cap, Q(11,20), Q(3,5), Q(13,20), Q(7,10), Q(3,4), Q(4,5)):
                        if not b_cap <= slope_fraction <= 1-D:
                            continue
                        completion_charge = scaled_completion_floor(rho, D, completion_deficit, slope_fraction, b_cap, root_ceiling)
                        witness_charge = witness_cubic(fl, top, hi, D, slope_fraction, b_cap, root_ceiling)
                        g = c*slope_fraction
                        sign_mixed = min(left+2*k_aug*(completion_charge+witness_charge)+g*(-4*A+lo+2*D)+(z_rate-g)*z
                                         for z in (zl,top))
                        if sign4 <= 0 < sign_mixed:
                            return "four_completion", sign_mixed, None, rho
                if sign4 > 0:
                    return ("four_cofactor" if j2 else "four"), sign4, None, rho
                weight = c_pair*(1-D)
                pair = signed_pair(left+j2+weight*(-2*A+lo/2+2*D),
                                   z_rate-weight/2, weight, hi, zl, top)
                if pair is not None:
                    return ("pair_cofactor" if j2 else "pair"), *pair, rho
                if fl == 0 or T_perp <= Q(11,4):
                    continue
                for share in (Q(1), Q(1,2), Q(1,4)):
                    cub = cubic_floor(fl,T_perp,share*c,Q(125,16)*k_aug,top)
                    if mark_sign+j2+cub > 0:
                        return "cubic_cofactor" if j2 else "cubic", mark_sign+j2+cub, None, None
                    weight = (1-share)*c*(1-D)
                    sign4 = min(left+j2+cub+weight*(-4*A+lo+2*D+2*completion_deficit)+(z_rate-weight)*z
                                for z in (zl,top))
                    if sign4 > 0:
                        return "four_cubic_cofactor" if j2 else "four_cubic", sign4, None, rho
                    cub = cubic_floor(fl,T_perp,share*c_pair,Q(65,8)*k_aug,top)
                    weight = (1-share)*c_pair*(1-D)
                    pair = signed_pair(left+j2+cub+weight*(-2*A+lo/2+2*D),
                                       z_rate-weight/2,weight,hi,zl,top)
                    if pair is not None:
                        return ("pair_cubic_cofactor" if j2 else "pair_cubic"), *pair, rho
            return None

        evaluated[branch_name] = ((branch_lo,branch_hi,Q(0),coarse), compare)
    for branch_index, branch_values in enumerate(branches):
        visit_branch(branch_index, branch_values)
    return evaluated


def encode(value):
    return (json.dumps(value, default=str, sort_keys=True, separators=(",", ":"),
                       allow_nan=False) + "\n").encode()


def digest(value):
    return sha256(encode(value)).hexdigest()


def bisect_box(box):
    zl, zh, fl, fh = box
    if 2*(zh-zl) >= fh-fl:
        mid = (zl+zh)/2
        return (zl, mid, fl, fh), (mid, zh, fl, fh)
    mid = (fl+fh)/2
    return (zl, zh, fl, mid), (zl, zh, mid, fh)


def mixed_terms(saved, box, reserve, lo, rho, deficit):
    from directed import completion as directed_completion

    price, c, w, charge, mixed, dc, k, tile, r, d, edge, top, left, rate, trace = saved
    zl, zh, fl, fh = box
    assert r == rho and zl <= top <= zh and trace > 2+3*edge
    assert 0 < price < OMEGA*edge and k > 0 and charge >= 0
    assert d == max(deficit(rho), min(Q(19999,100000),(rho+fl)/(2*(1-fl)+rho)))
    assert dc == min(d, fl/(2-fl)) and c > 0 and (w > 0) == (fl > 0)
    assert (c, tile) == directed_completion(rho, price, dc)
    ends = [left+rate*z+2*k*(c+w)+k*price*(-4*A+lo+2*d-z)+charge/3 for z in (zl, top)]
    assert min(ends) == mixed+charge/3 == reserve > 0
    return dict(price=price, completion=c, witness=w, cofactor=charge, completion_deficit=dc,
                completion_tile=tile, D=d, edge=edge, T=trace, active_z=(zl,top), left=left,
                rate=rate, k_aug=k, reserves=ends)
