"""Exact Chapter 39 central replay at trial 1429/100."""
from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache, lru_cache
from hashlib import sha256
from heapq import heappop, heappush
from itertools import combinations, permutations, product
import json
from math import comb, isqrt, prod
from pathlib import Path
from runpy import run_path


PREFIX = Path("experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval")
DONOR = Path("lower-panel-1429/canonical.py")
DONOR_HASH = "eed12220da1082e9931a3f96042567f4017276985f27316ad4c586b8cf0d1886"

A = Q(71, 500)
Y, Z = Q(3, 10), Q(59671, 10**6)
F, U = (Q(799, 200000), Q(9, 1000)), (Q(14499, 50000), Q(73, 250))
MID_F = Q(1, 250)
M = Q(1429, 500)
T = M - Y + Z
ELL, FLOOR = Q(13721, 5000), M - Y
SCALE = 10**12
ACCURACY = Q(1, 10**8)


class Comparison:
    """Repository arithmetic shared by all central exchange tiles."""


def load_comparison(root):
    """Load code pinned by the landed lower replay and bind the directed floors."""
    path = root / PREFIX / DONOR
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != DONOR_HASH:
        raise ValueError(f"Unexpected Chapter 39 donor bytes at {path}")
    scope = run_path(str(path))
    assert scope["TRIAL"] == Q(1429, 100) and scope["A"] == A
    assert scope["SCALE"] == SCALE and scope["MARGIN"] == Q(1, 100000)
    comparison = Comparison()
    vars(comparison).update(scope)
    comparison.verify_moments()
    comparison.verify_atom_moments()
    comparison.verify_mixed_weights()
    return comparison


# Directed completion and witness pricing from the central exchange.
def polynomial_product(*polynomials):
    out = (Q(1),)
    for polynomial in polynomials:
        coefficients = [Q(0)] * (len(out) + len(polynomial) - 1)
        for i, a in enumerate(out):
            for j, b in enumerate(polynomial):
                coefficients[i+j] += a*b
        out = tuple(coefficients)
    return out


def add(a, b):
    return tuple(x+y for x, y in zip(a+(0,)*len(b), b+(0,)*len(a)))[:max(len(a), len(b))]


def bernstein(power, left, right, degree):
    assert len(power) <= degree+1
    local = [sum(power[j]*comb(j, i)*left**(j-i) for j in range(i, len(power)))
             * (right-left)**i for i in range(degree+1)]
    return tuple(sum(local[i]*Q(comb(j, i), comb(degree, i)) for i in range(j+1))
                 for j in range(degree+1))


def halves(coefficients):
    left, right = [], []
    while coefficients:
        left.append(coefficients[0])
        right.append(coefficients[-1])
        coefficients = tuple((a+b)/2 for a, b in zip(coefficients, coefficients[1:]))
    return tuple(left), tuple(reversed(right))


@lru_cache(maxsize=32768)
def completion_certificate(c, rho, price, lower):
    cutoff = c.CUTOFF
    if lower >= cutoff:
        return price*lower, None, 0, price*lower
    if rho*(1-cutoff) <= 2*cutoff:
        return None
    assert 0 <= lower < cutoff and 0 < price < c.OMEGA*(1-cutoff)
    p = (1, -1)
    d = (0, 1)
    q = (c.OMEGA-price, -c.OMEGA)
    m = c.ALPHA*c.GAMMA
    denominator = add(polynomial_product((c.GAMMA, 3*c.ALPHA-c.GAMMA), q, p, p),
                      polynomial_product((m,), d, d, (Q(5,2), -Q(3,2)), (Q(5,2), -Q(3,2))))
    v = (rho, -rho-2)
    numerator = add(polynomial_product((m,), q, p, p, v, v), polynomial_product((price,), d, denominator))
    n = bernstein(numerator, lower, cutoff, 6)
    den = bernstein(denominator, lower, cutoff, 6)
    assert min(den) > 0
    tail = price*cutoff
    assert n[0]/den[0] == price*lower+c.coefficient(rho, price, lower)
    assert n[-1]/den[-1] == tail+c.coefficient(rho, price, cutoff)
    best = min(tail, n[0]/den[0], n[-1]/den[-1])
    queue = []

    def push(a, b, top, bottom):
        floor = min(x/y for x, y in zip(top, bottom))
        heappush(queue, (floor, a, b, top, bottom))

    push(lower, cutoff, n, den)
    cuts = 0
    while queue[0][0] < best - ACCURACY:
        _, a, b, top, bottom = heappop(queue)
        mid = (a+b)/2
        nl, nr = halves(top)
        dl, dr = halves(bottom)
        best = min(best, nl[-1]/dl[-1])
        push(a, mid, nl, dl)
        push(mid, b, nr, dr)
        cuts += 1
    floor, a, b, *_ = queue[0]
    if floor >= tail:
        return tail, None, cuts, best
    assert 0 < floor <= best <= floor+ACCURACY
    return floor, (a,b), cuts, best


@lru_cache(maxsize=32768)
def directed_completion(c, rho, price, lower):
    result = completion_certificate(c, rho, price, lower)
    if result is None:
        return c.completion(rho, price, lower)
    floor, interval, _, _ = result
    # Round downward so the mixed ledgers retain moderate denominators.
    return Q(floor*c.SCALE//1, c.SCALE), interval


def witness_quadratic(q, m, s, error):
    # Use the derivative sign to choose a rational supporting slope.
    # The quadratic certificate requires only t >= 0 and q > 2*m*t*s.
    lo, hi = Q(0), Q(1)
    for _ in range(14):
        beta = (lo+hi)/2
        amplitude = max(Q(0), s*(1-beta**2)-error*beta)
        if q*beta < m*(2*s*beta+error)*amplitude:
            lo = beta
        else:
            hi = beta
    t = min(max(Q(0), s*(1-hi**2)-error*hi), q/(4*m*s))
    quadratic = q-2*m*t*s
    assert quadratic > 0
    return max(Q(0), m*(2*t*s-t*t)-(m*t*error)**2/quadratic)


@lru_cache(maxsize=32768)
def adaptive_witness_direction(c, fl, D, price, overlap):
    s = c.checked_root_floor(fl)
    assert s > 0
    tail = Q(2,5)
    step = Q(1,5120)
    best = price*(tail-D)
    pending = [(D,tail)]
    while pending:
        left, right = pending.pop()
        base = price*(left-D)
        if base >= best:
            continue
        p = 1-right
        q, m = c.OMEGA*p-price, c.GAMMA*p
        assert q > 0 and m > 0
        error = overlap+c.root_ceiling(right**3/p)
        assert (error-overlap)**2 >= right**3/p
        floor = base+witness_quadratic(q,m,s,error)
        if floor >= best:
            continue
        if right-left <= step:
            best = floor
        else:
            middle = (left+right)/2
            pending.extend([(middle,right),(left,middle)])
    return Q(best*c.SCALE//1, c.SCALE)


@lru_cache(maxsize=32768)
def monotone_witness_direction(c, fl, D, price, overlap):
    s = c.checked_root_floor(fl)
    assert 0 < s <= 1 and 0 <= D < Q(2,5)
    p = 1-D
    q, m = c.OMEGA*p-price, c.GAMMA*p
    error = overlap+c.root_ceiling(D**3/p)
    # Select a feasible supporting slope. The derivative certificate below
    # works with any such slope.
    beta = m*error*s/(q+m*error**2+2*m*s**2)
    t = min(max(Q(0), s*(1-beta**2)-error*beta), q/(4*m*s))
    t = Q(t*c.SCALE//1,c.SCALE)
    linear = c.OMEGA-2*c.GAMMA*t*s
    denominator_min = linear*Q(3,5)-price
    upper_K = overlap+c.root_ceiling(Q(2,5)**3*Q(3,5))
    upper_K_prime = Q(5,4)
    assert upper_K_prime**2 >= Q(9,4)*Q(2,3)
    if denominator_min <= 0:
        return adaptive_witness_direction(c, fl,D,price,overlap)
    derivative_floor = (price-c.GAMMA*(2*t*s-t*t)
        -(c.GAMMA*t)**2*(2*upper_K*upper_K_prime/denominator_min
                        +upper_K**2*linear/denominator_min**2))
    if derivative_floor < 0:
        return adaptive_witness_direction(c, fl,D,price,overlap)
    floor = m*(2*t*s-t*t)-(m*t*error)**2/(q-2*m*t*s)
    return Q(max(Q(0),min(floor,price*(Q(2,5)-D)))*c.SCALE//1,c.SCALE)


@lru_cache(maxsize=32768)
def monotone_witness(c, fl, top, hi, D, edge, price, root_up):
    if fl == 0:
        return Q(0)
    assert 0 < price < c.OMEGA*edge and 0 < D < Q(1,5)
    assert 0 < fl < 1 and 0 <= top <= 2*hi
    overlap = root_up(Q(5,8)*top*(2*hi-top))
    assert overlap >= 0 and overlap**2 >= Q(5,8)*top*(2*hi-top)
    return (monotone_witness_direction(c, fl,D,price,Q(0))
            +monotone_witness_direction(c, fl,D,price,overlap))/2


# Directed phase cover for the two-by-two witness compression.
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


def gram_tile(rho, n, box, dual):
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


def phase_tile(rho, n, box, phase_square=True, coupled=True):
    previous = gram_tile(rho, n, box, True)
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
        for n in ratios:
            proof = phase_tile(rho, n, box, phase_square, coupled)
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


def orientation_radius(rho):
    return Q(round((1+sqrt_floor(1-rho))/sqrt_floor(rho)*1000),1000)


@cache
def witness_phase(rho):
    n = round(4/rho-2)
    base = (Q('.501')+Q('.117')*rho)*rho
    assert Q('.22') < rho < Q('.34') and n-1 > 2
    for gain in map(Q, ('.004','.0035','.003','.0025','.002','.0015','.001','.0005','0')):
        D = base+gain
        proof = certify(rho, D, (Q(n), Q(n-1), Q(n+1)), depth_limit=16)
        if 'ceiling' in proof:
            assert proof['ceiling'] <= Q(proof['ceiling_e12'], 10**12) < 0
            assert min(proof['minimum_denominator'], proof['minimum_norm_guard']) > 0
            return D, proof
    return None


# Closed interval arithmetic and the inherited mixed exchange.
@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __post_init__(self):
        assert self.lo <= self.hi

    def __add__(self, other):
        other = interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -interval(other)

    def __rsub__(self, other):
        return interval(other) + -self

    def __mul__(self, other):
        other = interval(other)
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        assert other.hi < 0 or 0 < other.lo
        return self * Interval(1/other.hi, 1/other.lo)

    def __rtruediv__(self, other):
        return interval(other) / self


def interval(value):
    return value if isinstance(value, Interval) else Interval(Q(value), Q(value))


def maximum(*values):
    bounds = [interval(value) for value in values]
    return Interval(max(t.lo for t in bounds), max(t.hi for t in bounds))


def minimum(*values):
    return -maximum(*(-interval(value) for value in values))


def rational_box(record):
    return [Interval(*map(Q, record['box'][key])) for key in ('y', 'z', 'f')]


def uniform_certificate(comp, record, u):
    root_lo, root_hi = comp.root_floor, comp.root_ceiling
    y, z, f = rational_box(record)
    lo, hi, zl, zh, fl, fh = y.lo, y.hi, z.lo, z.hi, f.lo, f.hi
    A, margin = comp.A, comp.MARGIN
    B = comp.budget(lo)
    v = root_lo(B/6)+Q(1, comp.SCALE)
    assert 0 < v < Q(1,4) and 6*v*v > B
    assert min(comp.reciprocal_value(v, i) for i in range(6)) == 6*v*v
    k = 1/(9*(3+2*v))
    s_lo, s_hi = 1-A-lo, 1-A-hi
    P, J, G = (2+k)*u, 2+k*(1+2*u), 5*k*u
    r, Rmax = s_hi-u, B/P
    coarse, cap = Q(161,1000), Q(8,125)
    assert 0 < coarse < min(u.lo, r.lo, Q(1,3))
    assert r.hi < Rmax.lo and Rmax.hi+2*cap < 1
    assert (2*P*coarse+J*coarse*coarse).lo > B+margin
    assert (2*(u+2*coarse-1)+k*(coarse**2*(1+u)+2*u*coarse)).hi < 0
    assert s_hi > coarse and P.lo > 2*cap
    assert (P*r + 2*cap*(1-(s_lo-u)-cap)-B).lo > margin
    Xmax = Rmax+cap
    assert (Xmax+u).hi < 2
    assert (2+u+Rmax+8*coarse).hi < 8
    R = 1-A-y-u+z
    assert u.hi < R.lo-fh and R.lo-2*fh > 0 and R.hi < Rmax.lo
    assert f.hi < u.lo <= u.hi < min(Q(1,2), 1-cap)
    assert (1-A-A/u).lo > 0

    # R403 block/Schur incidence floor, with shared endpoints for low, high and q.
    m = Q(1429,500)
    tlo, thi = m-hi+zl, m-lo+zh
    assert 2 < tlo <= thi < 3 and Q(2,5)*(thi-2) < 10-3*m
    assert 54-60+3*tlo > 0
    haar_lower = m-1+(2+(thi-2)**2/5-Q(5,8)*hi**2
                     -7*m*m+40*m-60+(10-3*m)*(m-thi))/4
    lower = (u.lo, tlo-2-u.hi-fh, fl)
    upper = (u.hi, thi-2-u.lo-fl+cap, fh)
    assert all(0 <= x <= h <= 1 for x,h in zip(lower,upper))
    phase_radius, tangent_radius = Q(127,125), Q(1,25)
    S = phase_radius**2
    q = lower[1]
    assert q <= 1-cap < S
    d = 1/(1+root_lo(1-cap))
    block = [root_hi((1-x)/2)/(2*tangent_radius) for x in lower]
    intercepts = [1-root_lo(x)+a*tangent_radius**2 for x,a in zip(lower,block)]
    slopes = [a+root_hi(x)*d/2 for x,a in zip(upper,block)]
    weights = [max(Q(0),(q-x)/(S-x)) for x in lower]
    intercept = 4*(S-q)/(phase_radius*(phase_radius+1))
    intercept += sum(w*min(Q(1),x) for w,x in zip(weights,intercepts))
    slope = 2*(S-q)*d/(phase_radius*(S-1)) + sum(w*x for w,x in zip(weights,slopes))
    delta = (haar_lower-intercept)/slope
    assert delta > 0

    # Retain the direct affine branch of the inherited marked inequality.
    # Its quadratic correction is evaluated at the minimizing y endpoint.
    young = Q('.18')
    cross_factor = Xmax/(u+Xmax)
    cross_penalty = G*G*cross_factor*cross_factor/young
    gamma = 1+coarse/3
    debit = G*((s_lo/2+coarse/6)/r+(1-r)*gamma)
    credit = 2*(1-Xmax)-young-debit
    side_debit = G/(5*lo)
    assert credit.lo > 0
    Rl, Rh = r+zl, minimum(Rmax,s_lo-u+zh)
    q_hi = maximum(u,Rh)
    Wlo = Rl-fh
    assert Wlo.lo > 0 and q_hi.hi < 1
    assert (J-G/(2*q_hi)).lo > 0
    h = 1+(s_hi-fh)/(2*q_hi)
    cap_baseline = G*Wlo*(1/q_hi-1)*Q(2,3)*fl

    def joint_at_f(f0):
        derivative = -P-J*f0-G*(1+(2*(1-A-y)-f0-u+zl-f0)/(2*q_hi))+Q(25,12)*y
        yy = hi if derivative.hi <= 0 else lo if derivative.lo >= 0 else None
        assert yy is not None, derivative
        ss = 1-A-yy
        rr = ss-u+zl
        return P*rr+J*f0*(rr-f0)+G*(1+(ss-f0)/(2*q_hi))*(rr-f0)-comp.budget(yy)

    baseline = minimum(joint_at_f(fl),joint_at_f(fh))
    baseline += credit*delta+cap_baseline-cross_penalty*fh-margin
    rate = P+J*fl+G*h
    left = baseline-rate*zl
    for t in map(Q, ('1/40','7/200','1/20','3/40','1/10','3/20','1/4')):
        gain_lo = min(root_lo(x)-(1-x)*t/2-2*x/3 for x in (fl,fh))
        if gain_lo <= 0:
            continue
        gain_hi = root_hi(fh)-(1-fh)*t/2-2*fl/3
        gamma_joint = root_hi(fh)/2+1/(4*t)
        debit_extra = G*(gain_hi/r+(1-r)*max(Q(0),gamma_joint-gamma))
        if debit_extra.hi <= credit.lo:
            # Same gain, charged against the same verified deficit credit.
            certified = credit - debit_extra
            benefit = G*Wlo*(1/q_hi-1)*gain_lo
            candidate = benefit.lo + (certified.lo-credit.lo)*delta
            if candidate > 0:
                extra = candidate
                break
    else:
        extra = Q(0)
    left += extra
    pack_floor = minimum(fl*(Rl-fl),fh*(Rl-fh))
    gain_defect = maximum(0,B-2*u*Rl-2*pack_floor)
    mean_v = root_hi(gain_defect.hi/48)
    assert mean_v < v
    left += (1/(9*(3+2*mean_v))-k)*(u*Rl+(1+2*u)*pack_floor)
    k_aug = max(k, 1/(9*(3+2*root_hi(gain_defect.hi/3))))
    alpha = minimum(1/maximum(u,Rh+cap)-1,8/(2+u+Rh+8*fh)-1)
    assert alpha.lo >= 0
    H_lower = 1+(1+alpha)*(s_hi-fh)/2
    extra_side = (k_aug-k)*u*(1+alpha)*Rh/lo
    assert (side_debit+extra_side).hi < Q(5,6)
    G_extra = 5*(k_aug-k)*u*H_lower
    left += G_extra*(r-fh)
    rate += G_extra

    # Uniform perpendicular guard and the same mixed exchange with zero cofactor.
    assert 0 < zh < lo
    perp_trace = 3-A+(lo-zh)/4-root_hi(Q(15,16)*zh*(2*hi-zh))
    rank = comp.spectral_rank(perp_trace,k,B,s_hi,lo,comp.first_order_gap)
    assert rank is not None
    route, edge = rank
    assert perp_trace > 2+3*edge and edge >= Q(1,8)
    rho = u.lo
    assert rho <= min(u.lo,Rl.lo-fh)
    phase_proof = witness_phase(rho)
    assert phase_proof is not None
    D, phase = phase_proof
    assert 0 < D < Q(1,5) and phase['ceiling'] < 0
    assert min(phase['minimum_denominator'],phase['minimum_norm_guard']) > 0
    price = Q(51,16)
    assert price < comp.OMEGA*edge
    dc = min(D,fl/(2-fl))
    completion, _ = directed_completion(comp,rho,price,dc)
    witness = monotone_witness(comp,fl,zh,hi,D,edge,price,root_hi)
    g = k_aug*price
    reserves = [left+2*k_aug*(completion+witness)+g*(-4*A+lo+2*D)+(rate-g)*zz
                for zz in (zl,zh)]
    return {'mark': (u.lo,u.hi),'delta_floor': delta,'extra':extra,'rank_route':route,
            'perpendicular_trace':perp_trace,'edge':edge,'rho':rho,'paired_deficit':D,
            'phase_ceiling_e12':phase['ceiling_e12'],'phase_tiles':phase['tiles'],
            'completion':completion,'witness':witness,'k_aug':k_aug,
            'left_floor':left.lo,'rate_floor':rate.lo,
            'endpoint_reserve_e12':[int(t.lo*10**12//1) for t in reserves],
            'R': (R.lo,R.hi), 'marked_index':4}


def frame_checks(record):
    y, _, _ = rational_box(record)
    A = Q(71,500)
    m0 = 3-A
    B = Q(25,24)*((4*A)**2-y.lo**2)
    ell, high = Q(7,25), Q(3,10)
    anchor = Q(29,10)
    assert 3-y.lo/2 < anchor < m0+y.lo/4
    defect_upper = A-A*A/3-y.lo*y.lo/12
    assert defect_upper < min(Q(3,25)*(1+y.lo/4),(1-Q(5,6))*(1-A))
    anchor_third_cost = (anchor-2)**2-3*high**2
    anchor_fourth_cost = 2*ell*(anchor-2-ell)
    assert min(anchor_third_cost,anchor_fourth_cost) > B
    trace_ceiling = max(2+u+B/(2*u) for u in (ell,high))
    low_eigenvalue_ceiling = 2+Q(7,20)+B/(2*Q(7,20))
    assert trace_ceiling < Q(2713,1000) and low_eigenvalue_ceiling < Q(27,10)
    delta_ceiling = Q(21,25)*(low_eigenvalue_ceiling-(m0-y.hi))
    assert delta_ceiling < Q(117,1000)
    return {'B_at_y_lower':B, 'defect_upper':defect_upper,
            'guaranteed_mark_interval':(Q(3,25),Q(5,6)),
            'two_path_interval':(ell,high),'anchor_trace':anchor,
            'anchor_third_cost':anchor_third_cost,'anchor_fourth_cost':anchor_fourth_cost,
            'trace_ceiling_for_marks_on_two_paths':trace_ceiling,
            'least_trace_eigenvalue_ceiling':low_eigenvalue_ceiling,
            'negative_centered_eigenvalue_floor':m0-low_eigenvalue_ceiling,
            'side_spread_difference_ceiling':delta_ceiling}


def check_geometry(frame):
    alpha = Y-Z
    gap = M+alpha/4-ELL
    assert gap > 0 and Q(15,16)*(Y*Y-alpha*alpha) < gap*gap
    B = Q(25,24)*((4*Q(71,500))**2-Y*Y)
    beta = max(2+u+B/(2*u) for u in (Q(7,25),Q(3,10)))
    assert FLOOR < T < beta < ELL
    assert (ELL-T)/(ELL-FLOOR) > Q(2,3)
    assert (ELL-beta)/(ELL-FLOOR) > Q(1,6)
    return {
        'trace': T, 'second_eigenvalue_strict_floor': ELL,
        'quadratic_gap': gap**2-Q(15,16)*(Y*Y-alpha*alpha),
        'global_mark_trace_ceiling_for_7_25_to_3_10': beta,
        'minimum_eigenline_overlap_at_trace': (ELL-T)/(ELL-FLOOR),
        'minimum_eigenline_overlap_at_global_mark': (ELL-beta)/(ELL-FLOOR),
        'inherited_rank_counts': frame['guaranteed_mark_interval'],
    }


def check_cap_control():
    # B consists of one constant column, the three orthonormal Hadamard columns
    # on the first four rows, and the last coordinate column.
    first, variation, last = Q(3,4), Q(1,16), Q(1,4)
    assert first+Q(3,4)*variation == Q(51,64) < 1
    minimum_p = (T-last)/(4*first-last)
    assert minimum_p > Q(43,50)
    assert first*Q(43,50) > Q(4,5)**2
    assert Q(3,4)*variation*Q(7,50) < Q(1,10)**2
    assert Q(49,100) > U[1] and last*Q(7,50) < Q(49,100)
    r = MID_F/last
    p = (T-variation*(1-r)-last*r)/(4*first-variation)
    q = 1-p-r
    assert min(p,q,r)>0 and 4*first*p+variation*q+last*r == T
    assert Q(0) < U[0] < U[1] < first
    tau = 4*first+3*variation+last
    mean = tau/5
    row = (Q(51,64),)*4+(last,)
    coefficient = (4*first,)+(variation,)*3+(last,)
    row_h = sum((x-mean)**2 for x in row)
    coefficient_h = sum((x-mean)**2 for x in coefficient)
    assert row_h < coefficient_h and Q(4,5)*row_h == Q(7,16)**2
    return {
        'trace_level_mass_p_q_r': (p,q,r),
        'gram_trace': tau, 'rank': 5, 'product_cap_upper': Q(51,64),
        'least_spread_y': Q(7,16), 'selected_slot_is_least_spread': False,
        'trace_level_fourth_square_strict_floor': Q(49,100),
    }


def central_exchange(comp):
    box = {'box': {'y': (Y,Y), 'z': (Z,Z), 'f': F}}
    assert U[0] < Q(579997,2000000) < Q(580003,2000000) < U[1]
    assert T-2-U[1]-F[1] > U[1] > U[0] > F[1]

    frame = frame_checks(box)

    def certify(ulo,uhi,flo,fhi,depth):
        assert depth <= 22
        box['box']['f'] = (flo,fhi)
        try:
            check = uniform_certificate(comp, box, Interval(ulo, uhi))
        except AssertionError:
            check = None
        if check is not None and min(check['endpoint_reserve_e12']) > 0:
            assert check['marked_index'] == 4 and check['phase_ceiling_e12'] < 0
            assert check['delta_floor'] > 0 and check['phase_tiles'] > 0
            return [{
                'u':(ulo,uhi), 'f':(flo,fhi), 'depth':depth,
                'reserve_e12':min(check['endpoint_reserve_e12']),
                'phase_ceiling_e12':check['phase_ceiling_e12'],
                'phase_tiles':check['phase_tiles'], 'rank_route':check['rank_route'],
            }]
        if uhi-ulo >= fhi-flo:
            mid=(ulo+uhi)/2
            return certify(ulo,mid,flo,fhi,depth+1)+certify(mid,uhi,flo,fhi,depth+1)
        mid=(flo+fhi)/2
        return certify(ulo,uhi,flo,mid,depth+1)+certify(ulo,uhi,mid,fhi,depth+1)

    tiles=certify(*U,*F,0)
    # Verify exact geometry of the closed cover by checking each open cell in the
    # common refinement; closure includes the panel boundary and every seam.
    u_edges=sorted({u for row in tiles for u in row['u']})
    f_edges=sorted({f for row in tiles for f in row['f']})
    assert (u_edges[0],u_edges[-1]) == U and (f_edges[0],f_edges[-1]) == F
    for ulo,uhi in zip(u_edges,u_edges[1:]):
        for flo,fhi in zip(f_edges,f_edges[1:]):
            count=sum(l<=ulo<=uhi<=h and a<=flo<=fhi<=b
                      for row in tiles for (l,h),(a,b) in [(row['u'],row['f'])])
            assert count==1
    output={
        'triple': (Y,Z,MID_F), 'mark_panel':U, 'f_panel':F,
        'minimum_exchange_reserve_e12': min(row['reserve_e12'] for row in tiles),
        'maximum_phase_ceiling_e12': max(row['phase_ceiling_e12'] for row in tiles),
        'rank_routes': dict(Counter(row['rank_route'] for row in tiles)),
        'tiles': tiles,
        'geometry': check_geometry(frame), 'cap_only_control': check_cap_control(),
    }
    assert len(tiles) == 62 and max(row["depth"] for row in tiles) == 21
    assert output["rank_routes"] == {"variable_endpoints": 62}
    assert output["minimum_exchange_reserve_e12"] == 238268
    assert output["maximum_phase_ceiling_e12"] == -7271527
    return output


# Scalar arithmetic for the exterior-power bounds and controls.
def elementary_four(squares):
    return sum(prod(group) for group in combinations(squares, 4))


def defect(squares):
    trace = sum(squares)
    return trace**2 - 4 * trace + 6 - sum(x**2 for x in squares)


def majorizing_spectrum(trace, fourth, fifth):
    spectrum = (Q(1), trace - fifth - 1 - 2 * fourth, fourth, fourth, fifth)
    assert sum(spectrum) == trace
    assert 1 >= spectrum[1] >= fourth >= fifth >= 0
    return spectrum


def haar_fixed():
    # F and e4 are multi-affine. Check their comparison at all vertex ranks.
    bernstein_slacks = [
        Q((rank - 2) * (rank - 3)) - Q(6, 5) * comb(rank, 4)
        for rank in range(6)
    ]
    assert min(bernstein_slacks) == 0

    latitude = Q(1, 6)
    haar_moments = (Q(1), Q(1, 5), Q(1, 15))
    assert all(
        (1 + 24 * latitude**degree) / 25 == moment
        for degree, moment in enumerate(haar_moments)
    )
    exterior_coefficient = 24 * Q(6, 5) * latitude**4
    assert exterior_coefficient == Q(1, 45)

    spread, shift, trial_deficit = Q(3, 10), Q(59671, 10**6), Q(71, 500)
    trace = 3 - trial_deficit - spread + shift
    budget = Q(25, 24) * ((4 * trial_deficit)**2 - spread**2)
    bound = Q(811, 2500)
    fifth_floor, fifth_exact, fifth_ceiling = Q(799, 200000), Q(1, 250), Q(9, 1000)
    at_floor = majorizing_spectrum(trace, bound, fifth_floor)
    at_exact = majorizing_spectrum(trace, bound, fifth_exact)
    at_ceiling = majorizing_spectrum(trace, bound, fifth_ceiling)
    # Increasing f transfers mass from coordinate 2 to coordinate 5.
    assert at_ceiling[1] >= at_ceiling[4] and at_floor[4] <= at_ceiling[4]
    floor_margin = defect(at_floor) + exterior_coefficient * elementary_four(at_floor) - budget
    exact_margin = defect(at_exact) + exterior_coefficient * elementary_four(at_exact) - budget
    assert exact_margin >= floor_margin > 0
    baseline_control = majorizing_spectrum(trace, Q(13, 40), fifth_exact)
    assert defect(baseline_control) < budget

    ledger = {
        'trace': trace,
        'spread': spread,
        'shift': shift,
        'fifth_square_band': [fifth_floor, fifth_ceiling],
        'strict_fourth_square_ceiling': bound,
        'haar_budget': budget,
        'exterior_coefficient': exterior_coefficient,
        'vertex_slacks': bernstein_slacks,
        'floor_majorizer': at_floor,
        'floor_margin': floor_margin,
        'exact_fifth_square': fifth_exact,
        'exact_fifth_margin': exact_margin,
        'raw_haar_control_spectrum': baseline_control,
        'raw_haar_control_defect_minus_budget': defect(baseline_control) - budget,
    }
    return ledger


def elementary(spectrum, degree):
    return sum(prod(subset) for subset in combinations(spectrum, degree))


def score(spectrum):
    return defect(spectrum) + elementary(spectrum, 4) / Q(45)


fourth_ceiling = Q(811, 2500)
fifth_floor = Q(799, 200000)


def trace_at(y, z):
    return 3 - A - y + z


def majorizer(trace):
    c, d = fourth_ceiling, fifth_floor
    return (Q(1), trace - 1 - 2*c - d, c, c, d)


def budget(y):
    return Q(25, 24) * ((4*A)**2 - y**2)


def check_spectrum(spectrum, trace):
    assert spectrum == tuple(sorted(spectrum, reverse=True))
    assert all(0 <= x <= 1 for x in spectrum)
    assert sum(spectrum) == trace
    assert spectrum[3:] == (fourth_ceiling, fifth_floor)


def haar_rectangle():
    vertex_slacks = []
    for rank in range(6):
        vertex = (1,) * rank + (0,) * (5 - rank)
        vertex_slacks.append(defect(vertex) - Q(6, 5) * elementary(vertex, 4))
    assert vertex_slacks == [6, 2, 0, 0, Q(4, 5), 0]

    latitude = Q(1, 6)
    for degree, moment in enumerate((Q(1), Q(1, 5), Q(1, 15))):
        assert 25 * moment == 1 + 24 * latitude**degree
    assert 24 * Q(6, 5) * latitude**4 == Q(1, 45)

    c, d = fourth_ceiling, fifth_floor
    branch = (1 + 3*c + d, 2 + 2*c + d)
    for endpoint in branch:
        check_spectrum(majorizer(endpoint), endpoint)
    slope = 4 - 2 * (1 + 2*c + d) - elementary((Q(1), c, c, d), 3) / 45
    assert slope == Q(38925252835921, 56250000000000)
    assert score(majorizer(branch[0])) - score(majorizer(branch[1])) == slope * (branch[1] - branch[0])

    central_trace = trace_at(Y, Z)
    central_margin = score(majorizer(central_trace)) - budget(Y)
    assert central_margin == Q(275526147240767, 4687500000000000000)

    radius = Q(29, 10**6)
    y_min, y_max = Y - radius, 4*A
    z_min, z_max = Q(0), Z + radius
    assert y_max >= Y + radius
    assert z_min <= Z - radius
    assert 0 <= y_min <= y_max and 0 <= z_min <= z_max <= A
    trace_min, trace_max = trace_at(y_max, z_min), trace_at(y_min, z_max)
    assert (trace_min, trace_max) == (Q(229, 100), Q(2617729, 10**6))
    assert branch[0] <= trace_min <= trace_max <= branch[1]
    corner_margin = score(majorizer(trace_max)) - budget(y_min)
    assert corner_margin == Q(911472804673, 1757812500000000000) > 0

    boundary_trace = central_trace + central_margin / slope
    boundary_z = boundary_trace - trace_at(Y, Q(0))
    assert branch[0] < boundary_trace < branch[1]
    assert z_max < boundary_z < A
    boundary_spectrum = majorizer(boundary_trace)
    check_spectrum(boundary_spectrum, boundary_trace)
    assert score(boundary_spectrum) == budget(Y)
    outside_trace = trace_at(Y, Z + Q(1, 10000))
    check_spectrum(majorizer(outside_trace), outside_trace)
    outside_margin = score(majorizer(outside_trace)) - budget(Y)
    assert outside_margin < 0

    data = {
        "rectangle": {"y": [y_min, y_max], "z": [z_min, z_max]},
        "trace_range": [trace_min, trace_max],
        "majorization_trace_branch": list(branch),
        "vertex_slacks": vertex_slacks,
        "negative_trace_slope_magnitude": slope,
        "central_margin": central_margin,
        "corner_margin": corner_margin,
        "central_y_trace_threshold": boundary_trace,
        "central_y_z_threshold": boundary_z,
        "central_y_boundary_spectrum": list(boundary_spectrum),
        "central_y_margin_at_z_plus_1_over_10000": outside_margin,
    }
    return data


def ordered_unit(spectrum):
    return Q(1) >= spectrum[0] >= spectrum[1] >= spectrum[2] >= spectrum[3] >= spectrum[4] >= 0


def scalar_box(c, f_low):
    f_high = Q(9, 1000)
    y_low, y_high = Q(1499, 5000), Q(1501, 5000)
    t_low, t_high = Q(2617471, 10**6), Q(2617871, 10**6)
    m = Q(1429, 500)
    r = Q(24, 25)

    def guard_spectrum(t, f):
        return (Q(1), r, t - 1 - r - c - f, c, f)

    def packing(t, f):
        return (Q(1), t - 1 - 2 * c - f, c, c, f)

    for trace, fifth in product((t_low, t_high), (f_low, f_high)):
        assert ordered_unit(guard_spectrum(trace, fifth))
        assert ordered_unit(packing(trace, fifth))

    guard_trace_slope = 2 * (1 + r + c + f_low) - 4
    guard_fifth_slope = 2 * (t_low - 1 - r - c - 2 * f_high)
    assert min(guard_trace_slope, guard_fifth_slope) > 0
    budget = Q(25, 24) * (Q(71, 125)**2 - y_low**2)
    guard_margin = defect(guard_spectrum(t_low, f_low)) - budget
    assert guard_margin > 0

    upper_third = t_high - 2 * r - c
    assert r >= 2 * upper_third
    error = (2 * (1 + 2 * upper_third) * (2 * (1 - r) + 1 - c)
             + 2 * (2 * upper_third + upper_third**2) * (1 - r + 2 * (1 - c)))
    assert Q(5, 6) - 1 / (60 * y_low) > 0
    assert 3 * (m - f_high - y_high) - 2 > 0
    assert 4 * c + 2 * f_high - 2 < 0
    assert t_low - 1 - 2 * c - 2 * f_high > 0

    fifth_slope = 2 * (t_high - 1 - 2 * c - 2 * f_high) - (3 * r * c**2 + error) / 36
    assert fifth_slope > 0
    derivative_floor = r * c**2 * (3 * (m - f_low - y_high) - 2) - f_low * error
    strict_margin = (defect(packing(t_high, f_low)) + elementary_four(packing(t_low, f_low)) / 45
                     + derivative_floor / 36 - budget)
    assert strict_margin > 0

    t_mid, y_mid = Q(2617671, 10**6), Q(3, 10)
    raw_margin = (defect(packing(t_mid, f_low)) + elementary_four(packing(t_mid, f_low)) / 45
                  - Q(25, 24) * (Q(71, 125)**2 - y_mid**2))
    assert raw_margin < 0
    return {
        'fourth_strict_ceiling': str(c),
        'closed_fifth': [str(f_low), str(f_high)],
        'guard_margin': str(guard_margin),
        'minimum_fifth_slope': str(fifth_slope),
        'strict_margin': str(strict_margin),
        'previous_haar_margin_at_center_packed_spectrum': str(raw_margin),
    }


def skew_tensor():
    y_low, y_high = Q(123, 500), Q(14408983, 40000000)
    uniform_weight = Q(1, 2)
    colors = {k: [] for k in range(5)}
    for s, t in combinations(range(5), 2):
        if (s, t) != (2, 3):
            colors[(s + t) % 5].append((s, t))

    assert colors[0] == [(1, 4)] and colors[2] == [(0, 2), (3, 4)]
    for edges in colors.values():
        vertices = [vertex for edge in edges for vertex in edge]
        assert len(set(vertices)) == len(vertices)

    a_min = 1 - 5 * y_high / 8
    assert 0 < a_min <= 1 - 5 * y_low / 8 < 1
    assert 2 * a_min**2 / 5 > y_high**2
    ledger = {}
    for y in (y_low, Q(3, 10), y_high):
        a = 1 - 5 * y / 8
        weights = {edge: a if edge == (1, 4) else uniform_weight
                   for edges in colors.values() for edge in edges}
        coefficient = [2 * sum(weights[edge] for edge in colors[k]) for k in range(5)]
        physical = [sum(weight for edge, weight in weights.items() if v in edge)
                    for v in range(5)]
        assert coefficient == [2 * a, 2, 2, 2, 2]
        assert physical == [2, a + Q(3, 2), Q(3, 2), Q(3, 2), a + Q(3, 2)]
        trace = sum(coefficient)
        assert trace == sum(physical) == 10 - 5 * y / 4 < Q(1429, 100)
        mean = trace / 5
        assert Q(4, 5) * sum((x - mean)**2 for x in coefficient) == y**2
        assert Q(4, 5) * sum((x - mean)**2 for x in physical) > y**2

        support_top = {1, 4}
        top_weights = [weight for edge, weight in weights.items()
                       if edge != (1, 4) and len(support_top.intersection(edge)) == 1]
        bottom_weights = [weight for edge, weight in weights.items() if not support_top.intersection(edge)]
        assert sum(top_weights) == 3 and 2 * sum(bottom_weights) == 2

        incidences = {}
        for mark in (Q(0), Q(26137, 100000), Q(65441, 200000), Q(1, 2)):
            t = 1 - 2 * mark
            star_square = a * t + (1 - t) / 2
            edge_square = (1 - t) / 2
            assert 0 <= t <= 1 and 0 <= edge_square <= star_square <= 1
            assert edge_square == mark
            incidences[str(mark)] = {
                't': str(t), 'squares': list(map(str, (star_square, star_square, edge_square, edge_square, 0))),
                'trace': str(2 * (star_square + edge_square)),
                'rank': 2 if mark == 0 else 4,
            }
        ledger[str(y)] = {
            'trace': str(trace), 'coefficient_marginal': list(map(str, coefficient)),
            'each_matrix_marginal': list(map(str, physical)), 'line_incidences': incidences,
        }
    return ledger


def verify_minor_derivative():
    indices = tuple(range(5))
    masks = list(combinations(indices, 4))
    checked = []

    for last in (Q(0), Q(1, 5)):
        d = [Q(1), Q(4, 5), Q(3, 5), Q(2, 5), last]
        for shift in (1, 7):
            matrix = [[Q((shift + 3 * i + 7 * j + 5 * i * j) % 13 - 6, 13)
                       for j in indices] for i in indices]
            for rows, cols in product(masks, repeat=2):
                actual = Q(0)
                for perm in permutations(range(4)):
                    inversions = sum(perm[a] > perm[b] for a, b in combinations(range(4), 2))
                    for selected in range(4):
                        entries = []
                        for step, column in enumerate(perm):
                            i, j = rows[step], cols[column]
                            entries.append(matrix[i][j] if step == selected else d[i] if i == j else Q(0))
                        actual += (-1)**inversions * prod(entries)

                common = set(rows).intersection(cols)
                if rows == cols:
                    expected = sum(matrix[i][i] * prod(d[j] for j in rows if j != i) for i in rows)
                    assert actual == expected
                else:
                    i, = set(rows).difference(common)
                    j, = set(cols).difference(common)
                    expected = matrix[i][j] * prod(d[k] for k in common)
                    assert actual**2 == expected**2
                checked.append(last)
    return {'minor_derivatives_checked': len(checked), 'on_f_zero': checked.count(Q(0))}


def localized_bound():
    assert Q(6, 5) * 24 * Q(1, 6)**3 * Q(5, 6) / 4 == Q(1, 36)
    return {
        'boxes': [scalar_box(Q(319, 1000), F[0]), scalar_box(Q(161, 500), Q(0))],
        'skew_tensor': skew_tensor(),
        'exterior_derivative_fixture': verify_minor_derivative(),
    }


# Fixed-slice block mass and incidence bounds.
TRIAL = Q(1429, 100)
M0 = TRIAL / 5
INCIDENCE_F = (F[0], Q(3, 100))
DELTA_CUTOFF = Q(3, 1000)
PACKING_CUTOFF = Q(41, 1000)
RADIUS = Q(128, 125)
MASS_RADIUS = Q(111, 100)
GRID = 10**12


def root_bounds(value):
    assert value >= 0
    scaled = value * GRID * GRID
    lower = Q(isqrt(scaled.numerator // scaled.denominator), GRID)
    upper = lower if lower * lower == value else lower + Q(1, GRID)
    assert lower * lower <= value <= upper * upper
    return lower, upper


def mass_ceiling(deficit):
    root, _ = root_bounds(1 - deficit)
    return 2 * (deficit + 1 - root)


def incidence_floor():
    # The same-pencil Haar floor with the least-spread slot fixed.
    polynomial = -7 * M0**2 + 40 * M0 - 60 + (10 - 3 * M0) * (M0 - T)
    return M0 - 1 + (2 + (T - 2)**2 / 5 - 5 * Y**2 / 8 + polynomial) / 4


def packing_and_global_leakage():
    ulo, uhi = U
    flo, fhi = INCIDENCE_F
    d = PACKING_CUTOFF
    smallest_third = T - 2 - uhi - fhi
    largest_third = T - 2 - ulo - flo + d
    assert smallest_third > uhi > ulo > fhi > flo > 0
    assert largest_third < 1 - d
    haar_ceiling = Q(25, 24) * ((4 * (3 - M0))**2 - Y**2)
    packed_defect_lower = (T - 2)**2 + 1 - (1 - d)**2 - largest_third**2 - uhi**2 - fhi**2
    assert packed_defect_lower > haar_ceiling
    sqrt10, _ = root_bounds(Q(10))
    m_upper = (20 - 2 * sqrt10) / 3
    cross_upper = 2 * m_upper
    leakage_lower = TRIAL - T - cross_upper
    top_upper = mass_ceiling(d)
    assert leakage_lower > Q(511, 200)
    assert top_upper < Q(31, 250)
    assert leakage_lower - top_upper > Q(243, 100)
    return {
        'Haar_ceiling': haar_ceiling,
        'packing_cutoff': d,
        'packed_defect_gap': packed_defect_lower - haar_ceiling,
        'N_ceiling': cross_upper,
        'L_floor': leakage_lower,
        'L_U_ceiling': top_upper,
        'L_V_floor': leakage_lower - top_upper,
    }


def phase_cover(d, s):
    S = s * s
    root, _ = root_bounds(1 - d)
    theta_upper = 2 * (2 * s - 1 - root) / (s * (S - 1))
    top_upper = mass_ceiling(d)
    floor = incidence_floor()

    def projected_column_upper(x_lower):
        sqrt_x_lower, _ = root_bounds(x_lower)
        _, deficit_upper = root_bounds((1 - x_lower) * d / 2)
        return min(Q(1), 1 - (1 + root) * sqrt_x_lower / 2 + deficit_upper)

    num_tiles = 96
    f0, f1 = INCIDENCE_F
    edges = [f0 + (f1 - f0) * j / num_tiles for j in range(num_tiles + 1)]
    assert edges[0] == f0 and edges[-1] == f1
    tiles = []
    for flo, fhi in zip(edges, edges[1:]):
        assert flo < fhi
        q = T - 2 - U[1] - fhi
        assert S > q > U[1] > fhi
        sqrt_f_lower, _ = root_bounds(flo)
        twice_weight_lower = 2 * sqrt_f_lower / s
        debit_lower = twice_weight_lower / (4 * (1 + twice_weight_lower))
        cross_over_four_upper = (S - q) * (1 - debit_lower) * theta_upper
        for xlo in (U[0], flo):
            cross_over_four_upper += (q - xlo) / (S - xlo) * projected_column_upper(xlo)
        incidence_upper = cross_over_four_upper + top_upper / 2
        reserve = floor - incidence_upper
        tiles.append({
            'f': (flo, fhi),
            'q_lower': q,
            'N_over_four_ceiling': cross_over_four_upper,
            'M_ceiling': incidence_upper,
            'reserve': reserve,
        })

    return tiles


def central_phase_results():
    deficit_tiles = phase_cover(DELTA_CUTOFF, RADIUS)
    reserve = min(tile['reserve'] for tile in deficit_tiles)
    assert reserve > Q(52, 10000)
    mass_tiles = phase_cover(PACKING_CUTOFF, MASS_RADIUS)
    cross_upper = 4 * max(tile['N_over_four_ceiling'] for tile in mass_tiles)
    assert cross_upper < Q(31, 4)
    assert TRIAL - T - cross_upper > Q(98, 25)
    assert TRIAL - T - cross_upper - mass_ceiling(PACKING_CUTOFF) > Q(19, 5)

    # A marked scalar at the same trace and outside the R405 fifth-square band.
    d = DELTA_CUTOFF
    outside_squares = (Q(1), 1 - d, T - 2 - Q(29, 100) - Q(3, 200) + d,
                       Q(29, 100), Q(3, 200))
    assert tuple(sorted(outside_squares, reverse=True)) == outside_squares
    assert sum(outside_squares) == T and outside_squares[4] > Q(9, 1000)
    outside_defect = (T - 2)**2 + 2 - sum(x*x for x in outside_squares)
    assert outside_defect < Q(25, 24) * ((4 * (3 - M0))**2 - Y**2)
    return {
        'incidence_floor': incidence_floor(),
        'delta_cutoff': d,
        'deficit_test_radius': RADIUS,
        'min_reserve': reserve,
        'max_M_ceiling': max(tile['M_ceiling'] for tile in deficit_tiles),
        'outside_R405_scalar': outside_squares,
        'outside_R405_scalar_defect': outside_defect,
        'mass_bound_radius': MASS_RADIUS,
        'N_ceiling': cross_upper,
        'L_floor': TRIAL - T - cross_upper,
        'L_V_floor': TRIAL - T - cross_upper - mass_ceiling(PACKING_CUTOFF),
        'deficit_tiles': deficit_tiles,
        'mass_tiles': mass_tiles,
    }


def full_cap_controls():
    x = (Q(1), Q(499, 500), Q(325671, 10**6), Q(29, 100), Q(1, 250))
    assert tuple(sorted(x, reverse=True)) == x
    assert sum(x) == T and U[0] < x[3] < U[1] and INCIDENCE_F[0] < x[4] < INCIDENCE_F[1]
    blend = Q(99, 100)
    cross = (1 - blend)**2 * (1 - x[1])
    output = []
    for scale in (Q(1, 2), Q(1)):
        top = (blend * scale)**2 * (1 - x[1])
        tail = (blend * scale)**2 * 6 * (1 - x[2])
        assert x[1] + scale**2 * (1 - x[1]) <= 1
        assert x[2] + scale**2 * (1 - x[2]) <= 1
        total = top + tail
        assert T + cross + total < TRIAL
        output.append({
            'scale': scale, 'N': cross, 'L_U': top, 'L_V': tail,
            'L': total, 'rank': 5, 'trace': T + cross + total,
        })

    sqrt10_lower, sqrt10_upper = root_bounds(Q(10))
    threshold_lower = TRIAL - T - 2 * (20 - 2 * sqrt10_lower) / 3
    threshold_upper = TRIAL - T - 2 * (20 - 2 * sqrt10_upper) / 3
    assert output[0]['L'] < threshold_lower < threshold_upper < output[1]['L']
    assert output[1]['L'] > Q(79, 20)
    return {'squares': x, 'controls': output,
            'pointwise_R405_threshold_enclosure': (threshold_lower, threshold_upper)}


def incidence():
    result = {
        'trial': TRIAL, 'y': Y, 'z': Z, 'T': T, 'u_panel': U, 'f_panel': INCIDENCE_F,
        'mass_bounds': packing_and_global_leakage(), 'phase_cover': central_phase_results(),
        'full_cap_controls': full_cap_controls(),
    }
    assert result['phase_cover']['L_floor'] < result['full_cap_controls']['controls'][1]['L']
    return result


def main():
    if not __debug__:
        raise RuntimeError("Run the exact checks with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("repository", type=Path, help="root of the experiments repository")
    args = parser.parse_args()
    comparison = load_comparison(args.repository.resolve())
    result = {
        "central_exchange": central_exchange(comparison),
        "r406_haar": haar_fixed(),
        "r406_incidence": incidence(),
        "r407_exterior_rectangle": haar_rectangle(),
        "r407_localized": localized_bound(),
    }
    print(json.dumps(result, default=str, allow_nan=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
