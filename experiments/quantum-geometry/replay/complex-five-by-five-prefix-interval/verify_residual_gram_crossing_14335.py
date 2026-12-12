"""Exact global cover at 2867/200. See residual-gram-crossing-14335.md.

Run with Python 3 and assertions enabled. The standard library is sufficient.
The crossing, scalar, exterior, restricted and rank-one formulas are adapted
from the landed PR #3437 replay at PUBLIC_FORMULAS_COMMIT.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import comb, isqrt
import json

if not __debug__:
    raise RuntimeError("Run the verifier with Python assertions enabled")

TRIAL = F(2867, 200)
CROSSING = F(5427, 20000)
MARGIN = F(0)
SCALE = 10**12
DEFICIT_PARTS = 8
SPREAD_CUT = F(1, 50)

LOW_REFERENCE, HIGH_REFERENCE = F(3349, 10000), F(53, 250)
GAMMA = F(25, 24)
Y_LO, Y_HI = F(121, 1000), F(221, 500)
F_JOIN = F(301, 10000)
D, R_CAP, F_CAP, SPREAD = F(1, 20), F(13, 25), F(9, 100), F(6, 125)
RESIDUAL_BOX = F(1, 4), F(2, 5), F(0), F(1, 100)
Q_EDGES = F(0), F(9, 25), F(9, 20), F(7, 10), F(1)
PUBLIC_FORMULAS_COMMIT = "5d026e0cd788388b4a101a2229cf5d1024ff18d8"
PUBLIC_FORMULAS_SHA256 = "860a4c7516a387429f5a7825f75383f9e2a862779477af5bbe8524adbe0004ab"
ROOT_GRID = 10**10
ENDPOINT_SLOPE = F(13, 50)


def sqrt_lower(value):
    assert value >= 0
    return F(isqrt(value.numerator * ROOT_GRID**2 // value.denominator), ROOT_GRID)


def sqrt_upper(value):
    lower = sqrt_lower(value)
    return lower if lower**2 == value else lower + F(1, ROOT_GRID)


SIGMA = sqrt_upper(F(3, 5))
ENDPOINT_ROOT = sqrt_upper(2 * ENDPOINT_SLOPE)


def overlap(trace):
    return (trace**2 + (trace - 1)**2) / 12


def complement(trace):
    return ((3 - trace)**2 + 1 + (2 - trace)**2) / 12


def constant_reciprocal_crossing_weight(s):
    return s * (2 + 1 / (9 * (3 + F(9, 20))))


def check_crossing(a, s):
    assert 0 < s < F(1, 2)
    assert 0 < a and 2 < 3 - a - a / s and 3 + a * (1 / s - 1) < 4
    assert 1 - 5 * a - s > 0


class Certificate:
    def __init__(self, trial, s):
        self.s = s
        self.c_pre = constant_reciprocal_crossing_weight(s)
        n0, young = F(1, 8) + 2 * s, F(19, 20)
        self.eta = 25 * young * s / 8 - n0
        self.lam = s / (2 * n0)
        self.j1_delta = s / 2 + self.lam + young / (1 - young) * 9 * s * F_CAP / (32 * (1 - D))
        self.e4_extra = (1 + (2 - D) * s) / 5
        self.top_trace = sqrt_upper(F(2)) * (1 / s - 1)
        a = 3 - trial / 5
        self.a = a
        self.h = h = 1 - a - s
        self.b = b = 50 * a**2 / 3
        defect = b - self.c_pre * h + self.c_pre**2 / (4 * GAMMA)
        check_crossing(a, s)
        assert b == GAMMA * (4 * a)**2
        assert 0 < F(9, 40) < F(1, 4) and 6 * F(9, 40)**2 > b
        assert 0 < F(7, 80) + b / F(21, 10) < F(1, 4)

        assert 0 < defect and F(6, 5) * defect < SPREAD
        r_upper = (b - GAMMA * Y_LO**2) / self.c_pre
        self.preliminary = {
            "a_max": str(a),
            "budget_max": str(b),
            "h": str(h),
            "eta": str(self.eta),
            "defect_upper": str(defect),
            "R_upper": str(r_upper),
        }
        assert r_upper < R_CAP
        assert R_CAP + 2 * D < 1 and 2 * D * (1 - D - R_CAP) > defect
        assert 2 * (1 - R_CAP - D) > D / 2
        assert s + R_CAP + D < 1 and 1 - D > max(s, R_CAP + D)
        assert 0 < F_CAP < s
        assert h - Y_HI > D
        assert h - Y_HI - F_CAP > 0 and 1 - a - Y_HI - F_CAP - 5 * SPREAD > 0
        assert self.rho(Y_HI) / 2 < 2
        assert F(5, 12)**2 > F(1, 6)
        assert 1 / (2 * (1 + sqrt_lower(1 - D))) <= ENDPOINT_SLOPE
        assert (1 + 4 * F_CAP) / 9 < 1
        self.spread_credit = F(5, 6) - self.rho(Y_HI) * 5 * s / 2
        assert self.spread_credit > 0
        assert 2 * (1 - R_CAP - D) - self.rho(Y_HI) * self.j1_delta > 0

    def rho(self, y):
        return F(5, 9) / (3 + F(7, 40) + (self.b - GAMMA * y**2) / F(21, 20))

    def cap(self, yl, yu):
        s = self.s
        r = self.h - yu
        vertex = min(max((s + F_CAP) / GAMMA, yl), yu)
        rho_lo, rho_hi = self.rho(yl), self.rho(yu)
        assert 2 * (1 - R_CAP - D) - D / 2 > rho_hi * s * (2 - self.a - yl) / 4
        assert F(5, 6) > rho_hi * 5 * s * (self.h - yl) / 4
        return (
            GAMMA * vertex**2 + 2 * (s + F_CAP) * (self.h - vertex)
            - self.b - 2 * F_CAP**2 + rho_lo * s * r / 5
            + rho_lo * s * r * (2 - self.a - yu) / 4
        )


# Common constants for the scalar, three-plane and residual estimates.
cert = Certificate(TRIAL, CROSSING)
gamma, d = GAMMA, D
s, A, B, h = cert.s, cert.a, cert.b, cert.h
f_cap, r_cap, spread = F_CAP, R_CAP, SPREAD
lo, hi = sqrt_lower, sqrt_upper
assert 0 < F_JOIN < f_cap
assert F(9, 4) * F_JOIN < cert.eta
assert 1 <= 2 - A - Y_HI - F_JOIN - F(2, 5) * spread / Y_LO
assert 2 - A - Y_LO <= 2

# A positive denominator after clearing rho=5/(9 D_y).
D0 = 3 + F(7, 40) + B / F(21, 20)
a2 = gamma / F(21, 20)

def denominator(y):
    return D0 - a2 * y**2


assert denominator(Y_HI) > 0

# Uniform convexity of each numerator branch in y for the scalar floor.
# P'' = 2 gamma D_y - 4 a2 y T' - 2 a2 T + (5/9)L''.
assert (
    2 * gamma * denominator(Y_HI)
    - 4 * a2 * Y_HI * max(0, 2 * gamma * Y_HI - 2 * s)
    - 2 * a2 * max(0, gamma * Y_HI**2 + 2 * (s + f_cap) * (h - Y_LO) - B)
) > 5

def numerator(y, f, low_w):
    """Return D_y times the scalar floor and its y derivative."""
    w = h - y - f
    T = gamma * y**2 + 2 * s * (h - y) - B + 2 * f * w
    T_prime = 2 * gamma * y - 2 * (s + f)
    g, g_prime = (w * (w + s) / 2, w + s / 2) if low_w else (s * (w + s) / 2, s / 2)
    L = (
        s * (h - y) / 5 + cert.e4_extra * f * w + s * w + g
        - cert.lam * max(0, F(9, 4) * f - cert.eta)
    )
    L_prime = -s / 5 - cert.e4_extra * f - s - g_prime
    value = denominator(y) * T + F(5, 9) * L
    derivative = denominator(y) * T_prime - 2 * a2 * y * T + F(5, 9) * L_prime
    return value, derivative

def branches(yl, yu, f):
    join = h - f - s
    if yl < join:
        yield yl, min(yu, join), False
    if yu >= join:
        yield max(yl, join), yu, True

def branch_floor(left, right, f, low_w):
    anchor = (left + right) / 2
    value, derivative = numerator(anchor, f, low_w)
    residual = min(5 * (end - anchor)**2 / 2 + derivative * (end - anchor) for end in (left, right))
    vertex = anchor - derivative / 5
    if left <= vertex <= right:
        residual = -derivative**2 / 10
    return value + residual

@lru_cache(maxsize=4096)
def scalar_floor(yl, yu, fl, fu):
    floor = min(
        branch_floor(left, right, f, low_w)
        for f in {fl, fu}
        for left, right, low_w in branches(yl, yu, f)
    )
    return floor / denominator(yl if floor >= 0 else yu)


def exterior_floor(yl, yu, fl, fu):
    """Three-plane supporting line with the uniform restriction factor 3/5."""
    base = scalar_floor(yl, yu, fl, fu)
    if base > 0:
        return base
    wl, wu = h - yu - fu, h - yl - fl
    rho_lo, rho_hi = cert.rho(yl), cert.rho(yu)
    r_hi = min(r_cap, (B - gamma * yl**2) / cert.c_pre)
    x = 2 - A - yu - fu
    spread_slope = F(2, 5) / yl
    x_min = x - spread_slope * spread
    assert 1 <= x_min <= x <= 2
    comp_hi = sqrt_upper(complement(x_min))
    k = sqrt_upper(fu)
    bottom_trace = sqrt_upper((1 - wl) / wl) / s
    theta = k * (sqrt_upper(1 / min(s, wl)) + SIGMA * bottom_trace * max(abs(s - wl), abs(s - wu)))
    if theta > 1 or theta**2 * overlap(x) > overlap(3 - x):
        return base
    q = max(0, sqrt_lower(overlap(x)) - theta * sqrt_upper(overlap(3 - x)))
    endpoint_weight = rho_lo * min(s * (1 - d - r_hi), (1 - s) * wl)
    assert endpoint_weight > 0
    endpoint = endpoint_weight * sqrt_lower(fl)

    weight = 3 * rho_lo * s * wl
    delta_base = 2 * (1 - r_hi + fl - d) - rho_hi * cert.j1_delta
    z_base = 2 * (s + fl)
    candidates = [base]
    for t in (q, F(9, 10) * q):
        tangent = 2 * weight * t
        trace_loss = tangent * comp_hi * k * SIGMA
        linear_loss = trace_loss * bottom_trace
        z_credit = z_base - linear_loss
        spread_credit = cert.spread_credit - tangent * F(5, 12) * (1 + theta) * spread_slope
        if min(z_credit, spread_credit) <= 0:
            continue
        z_root = trace_loss * sqrt_upper(F(5, 4) * yu) / s
        for gain in {F(0), endpoint}:
            delta_credit = delta_base - linear_loss - gain * ENDPOINT_SLOPE
            if delta_credit <= 0:
                continue
            delta_root = trace_loss * cert.top_trace
            if gain:
                delta_root += endpoint_weight * ENDPOINT_ROOT
            candidates.append(
                base + gain + weight * (2 * t * q - t**2)
                - delta_root**2 / (4 * delta_credit) - z_root**2 / (4 * z_credit)
            )
    return max(candidates)


# Shared first-order surplus and four-dimensional moments.
theta_young = F(99, 100)
N = F(1, 8) + 2 * s
Nplus = 25 * theta_young * s / 8

def full_overlap(x):
    return (x**2 + 2 * (x - 2)) / 20


def full_complement_upper(x):
    return ((4 - x)**2 + 1 + (3 - x)**2) / 20


def restricted_surplus_floor(cell):
    """Three-plane estimate with the first-order surplus."""
    yl, yu, fl, fu, ql, qu = cell
    base = scalar_floor(yl, yu, fl, fu)
    wl, wu = h - yu - fu, h - yl - fl
    rho_lo, rho_hi = cert.rho(yl), cert.rho(yu)
    r_hi = min(r_cap, (B - gamma * yl**2) / cert.c_pre)
    m = min(s, wl)
    assert m > s * d
    k = hi(fu)
    bottom_trace = hi((1 - wl) / wl) / s
    trace_intercept = bottom_trace * max(abs(s - wl), abs(s - wu))
    trace_slope = F(2, 5) / yl
    x = 2 - A - yu - fu
    inv = hi(1 / m)

    x_min = x - trace_slope * spread
    assert 1 <= x_min <= x <= 2
    theta = k * (inv + SIGMA * trace_intercept)
    H = overlap(x)
    C = overlap(3 - x)
    cap_c = hi(complement(x_min))
    spread_slope = F(5, 12) * (1 + theta) * trace_slope
    weight = 3 * rho_lo * s * wl

    assert theta <= 1 and theta**2 * H <= C
    intercept = max(0, lo(H) - theta * hi(C))
    trace_factor = k * SIGMA * cap_c
    first_gain = rho_lo * min(s * (1 - d - r_hi), (1 - s) * wl)
    assert first_gain > 0
    endpoint = first_gain * lo(fl)

    t = N + 9 * fu / 4
    surplus = Nplus / t - 1
    assert t + d < Nplus
    surplus_floor = m * surplus * ql / 2
    surplus_debit = (s * surplus + m * Nplus / t**2) * qu / 2
    young_debit = theta_young / (1 - theta_young) * 9 * s * fu / (32 * (1 - d))
    delta_base = 2 * (1 - r_hi + fl - d) - rho_hi * (s / 2 + young_debit + surplus_debit)
    z_base = 2 * (s + fl)
    assert delta_base > 0
    base += rho_lo * surplus_floor
    candidates = [base]
    for intercept_share in (F(1), F(9, 10), F(3, 4)):
        tangent_at = intercept_share * intercept
        tangent = 2 * weight * tangent_at
        trace_debit = tangent * trace_factor
        linear_debit = trace_debit * bottom_trace
        z_credit = z_base - linear_debit
        delta_credit = delta_base - linear_debit
        spread_credit = cert.spread_credit - tangent * spread_slope
        if min(z_credit, spread_credit, delta_credit) <= 0:
            continue
        z_root = trace_debit * hi(F(5, 4) * yu) / s
        delta_root = trace_debit * cert.top_trace
        signal = weight * (2 * tangent_at * intercept - tangent_at**2)
        core = base + signal - z_root**2 / (4 * z_credit)
        candidates.append(core - delta_root**2 / (4 * delta_credit))
        with_endpoint = delta_credit - endpoint * ENDPOINT_SLOPE
        if with_endpoint > 0:
            endpoint_root = delta_root + first_gain * ENDPOINT_ROOT
            candidates.append(core + endpoint - endpoint_root**2 / (4 * with_endpoint))
    return max(candidates)


def charge(base, weight, intercept, spread_loss, trace_factor, bottom_trace,
           delta_base, z_base, first_gain, fl, yu):
    """Support one squared positive part and pay for losses in the shared budget."""
    best = base
    endpoint = first_gain * lo(fl)
    for share in (F(1), F(9, 10), F(3, 4)):
        support_at = share * intercept
        tangent = 2 * weight * support_at
        debit = tangent * trace_factor
        linear_debit = debit * bottom_trace
        delta_credit = delta_base - linear_debit
        z_credit = z_base - linear_debit
        if min(delta_credit, z_credit, cert.spread_credit - tangent * spread_loss) <= 0:
            continue
        delta_root = debit * cert.top_trace
        z_root = debit * hi(F(5, 4) * yu) / s
        signal = weight * (2 * support_at * intercept - support_at**2)
        core = base + signal - z_root**2 / (4 * z_credit)
        best = max(best, core - delta_root**2 / (4 * delta_credit))
        endpoint_credit = delta_credit - endpoint * ENDPOINT_SLOPE
        if endpoint_credit > 0 and fl > 0:
            endpoint_root = delta_root + first_gain * ENDPOINT_ROOT
            best = max(best, core + endpoint - endpoint_root**2 / (4 * endpoint_credit))
    return best


def check_preliminary():
    assert 0 < Y_LO < Y_HI < 4 * A
    assert F(2, 5) / Y_LO <= 5
    assert F(9, 80) < F(7, 20)**2 and F(1, 20) < F(1, 4)**2
    assert N + d + 9 * RESIDUAL_BOX[3] / 4 < Nplus
    assert F(3, 5) == F(2, 20) / F(2, 12)
    assert 0 < 1 - F(1, 3) + F(1, 21) <= 1
    assert Q_EDGES[0] == 0 and Q_EDGES[-1] == 1
    assert all(lo_q < hi_q for lo_q, hi_q in zip(Q_EDGES, Q_EDGES[1:]))
    for k in range(6):
        defect = 2 * comb(k, 2) - 4 * k + 6
        assert defect >= 2 * comb(k, 4) - 4 * comb(k, 5) >= 0
        if k <= 4:
            assert defect >= 0 and comb(k, 3) >= k - 2
    node = F(1, 6)
    assert tuple((1 + 24 * node**j) / 25 for j in range(3)) == (1, F(1, 5), F(1, 15))
    for j, multiplier in enumerate((F(1, 5), F(1), F(5))):
        assert 24 * 6 * node**(4-j) * (1-node)**j == F(5, 9) * multiplier
    endpoints = []
    probes = ((LOW_REFERENCE, Y_LO, "lower"), (HIGH_REFERENCE, Y_HI, "upper"))
    for level, endpoint, side in probes:
        check_crossing(A, level)
        weight = constant_reciprocal_crossing_weight(level)
        vertex = weight / (2 * gamma)
        assert endpoint < vertex if side == "lower" else endpoint > vertex
        excess = gamma * endpoint**2 + weight * (1 - A - level - endpoint) - B
        assert excess > 0
        endpoints.append({"crossing": level, "side": side, "y": endpoint, "excess": excess})
    return {**cert.preliminary, "reference_checks": endpoints}


def residual_gram(cell):
    """Rank-one cancellation moment with the inherited scalar baseline."""
    yl, yu, fl, fu, ql, qu = cell
    baseline = scalar_floor(yl, yu, fl, fu)
    wl, wu = h - yu - fu, h - yl - fl
    m = min(s, wl)
    assert m > s * d and 0 <= fl <= fu < 1
    assert 0 <= ql <= qu <= 1
    trace_slope = F(2, 5) / yl
    trace_before_q = 3 - A - yu - fu
    x = trace_before_q - qu
    x_min = x - trace_slope * spread
    r = 4 - trace_before_q
    assert r > 0
    if (qu == 1 or not 2 <= x_min <= x <= trace_before_q - ql <= 3
            or r + 1 < 3 * qu or qu / (1 - fu)**2 >= x + 1):
        return baseline

    def signal(q, f):
        return full_overlap(trace_before_q - q) + (q / (1 - f))**2 / 20

    def complement(q, f):
        return ((r + q)**2 + (q / (1 - f))**2) / 20

    bracket_lo = r**2 + ql**2 * ((1 - fl)**-2 - 1) + 2 * (1 - qu) * (r + 1 - 2 * qu)
    bracket_hi = r**2 + qu**2 * ((1 - fu)**-2 - 1) + 2 * (1 - ql) * (r + 1 - 2 * ql)
    assert 0 < bracket_lo <= bracket_hi
    k = hi(fu)
    bottom_trace = hi((1 - wl) / wl) / s
    intercept_trace = bottom_trace * max(abs(s - wl), abs(s - wu)) + k * hi(qu) / s
    sigma, extra_trace = hi(F(1, 2)), hi(qu / 10)
    theta = k * (hi(1 / m) + sigma * intercept_trace)
    maximum_signal = signal(ql, fu)
    cancellation_derivative = max(qu / 6, F(10, 3) * qu * maximum_signal / bracket_lo)
    if hi(cancellation_derivative) + theta * hi(maximum_signal / complement(ql, fl)) > 1:
        return baseline

    cancellation = hi(qu * bracket_hi / 120)
    cancellation_slope = hi(qu / 120) * (1 + (1 - ql) / r)
    intercept = lo(signal(qu, fl)) - cancellation - theta * hi(complement(qu, fu))
    intercept -= k * intercept_trace * extra_trace
    spread_loss = (F(7, 20) + cancellation_slope + theta / 4) * trace_slope
    trace_factor = k * (sigma * hi(full_complement_upper(x_min)) + extra_trace)

    rho_lo, rho_hi = cert.rho(yl), cert.rho(yu)
    mu = 1 - ql / 3 + ql**2 / 21
    weight = 5 * rho_lo * s * wl / mu
    r_hi = min(r_cap, (B - gamma * yl**2) / cert.c_pre)
    first_gain = rho_lo * min(s * (1 - d - r_hi), (1 - s) * wl)
    assert first_gain > 0
    t = N + 9 * fu / 4
    assert t + d < Nplus
    surplus = Nplus / t - 1
    baseline += rho_lo * m * surplus * ql / 2
    delta_cost = s / 2 + theta_young / (1 - theta_young) * 9 * s * fu / (32 * (1 - d))
    delta_cost += (s * surplus + m * Nplus / t**2) * qu / 2
    delta_base = 2 * (1 - r_hi + fl - d) - rho_hi * delta_cost
    assert delta_base > 0
    return charge(baseline, weight, max(0, intercept), spread_loss, trace_factor, bottom_trace,
                  delta_base, 2 * (s + fl), first_gain, fl, yu)


def rational_bisection(cell, axes):
    widths = (cell[1] - cell[0], 2 * (hi(cell[3]) - lo(cell[2])), (cell[5] - cell[4]) / 4)
    axis = max(axes, key=widths.__getitem__)
    index = 2 * axis
    left, right = cell[index:index + 2]
    mid = ((lo(left) + lo(right)) / 2)**2 if axis == 1 else (left + right) / 2
    assert left < mid < right
    return (cell[:index + 1] + (mid,) + cell[index + 2:],
            cell[:index] + (mid,) + cell[index + 1:])


def cover(root, axes, methods, depth_limit):
    """Every split retains both closed children, including the shared face."""
    def measure(cell):
        product = F(1)
        for axis in axes:
            product *= cell[2 * axis + 1] - cell[2 * axis]
        return product

    pending = [(root, 0)]
    leaves = []
    while pending:
        cell, depth = pending.pop()
        for method, floor_at in methods:
            floor = floor_at(cell)
            if floor is None or floor > MARGIN:
                leaves.append((cell, method, floor, depth))
                break
        else:
            if depth >= depth_limit:
                raise RuntimeError((tuple(map(str, cell)), str(floor), depth))
            pending.extend((child, depth + 1) for child in rational_bisection(cell, axes))
    assert sum(measure(cell) for cell, _, _, _ in leaves) == measure(root)
    assert all(floor is None or floor > MARGIN for _, _, floor, _ in leaves)
    worst_cell, worst_method, worst_value, _ = min(
        (leaf for leaf in leaves if leaf[2] is not None), key=lambda leaf: leaf[2]
    )
    rows = [[*map(str, cell), method, None if floor is None else str(floor)]
            for cell, method, floor, _ in leaves]
    return {
        "root_y_f_q": root, "closed_leaves": len(leaves),
        "max_depth": max(depth for _, _, _, depth in leaves),
        "methods": dict(Counter(method for _, method, _, _ in leaves)),
        "minimum_floor_exact": worst_value,
        "minimum_floor_down_1e12": F(worst_value * SCALE // 1, SCALE),
        "minimum_cell": worst_cell, "minimum_method": worst_method,
        "exact_leaf_sha256": sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest(),
    }


def exterior_cover():
    yl, yu, fl, fu = RESIDUAL_BOX
    f_join = F_JOIN
    assert Y_LO < yl < yu < Y_HI and 0 == fl < fu < f_join < F_CAP
    roots = ((Y_LO, yl, fl, f_join), (yu, Y_HI, fl, f_join), (yl, yu, fu, f_join))
    exterior_checks = [
        cover((*root, F(0), F(1)), (0, 1),
              (("#3431 three-plane", lambda cell: exterior_floor(*cell[:4])),), 32)
        for root in roots
    ]
    endpoints = [
        cover((Y_LO, Y_HI, f, f, F(0), F(1)), (0,),
              (("#3431 scalar endpoint", lambda cell: scalar_floor(*cell[:4])),), 26)
        for f in (f_join, F_CAP)
    ]
    cap = cover((Y_LO, Y_HI, F_CAP, F(1), F(0), F(1)), (0,),
                (("#3431 high-f cap", lambda cell: cert.cap(*cell[:2])),), 26)
    return {"exterior": exterior_checks, "concavity_endpoints": endpoints, "high_f_cap": cap}


def coupled_cofactor_floor(box):
    """Charge both cancellation bounds on each closed shifted-deficit interval."""
    yl, yu, fl, fu, ql, qu = box
    assert Y_LO <= yl <= yu <= Y_HI
    assert 0 <= fl <= fu <= RESIDUAL_BOX[3] and 0 <= ql <= qu < 1 - fu
    wl, wu = h - yu - fu, h - yl - fl
    m = min(s, wl)
    assert m > s * d
    rho_lo, rho_hi = cert.rho(yl), cert.rho(yu)
    r_hi = min(r_cap, (B - gamma * yl**2) / cert.c_pre)
    t = N + 9 * fu / 4
    assert t + d < Nplus
    surplus = Nplus / t - 1
    scalar = scalar_floor(yl, yu, fl, fu) + rho_lo * m * surplus * ql / 2
    delta_cost = s / 2 + theta_young / (1 - theta_young) * 9 * s * fu / (32 * (1 - d))
    delta_cost += (s * surplus + m * Nplus / t**2) * qu / 2
    delta_credit = 2 * (1 - r_hi + fl - d) - rho_hi * delta_cost
    z_credit = 2 * (s + fl)
    assert min(delta_credit, z_credit, cert.spread_credit) > 0
    large_spread = scalar + cert.spread_credit * SPREAD_CUT

    trace_slope = F(2, 5) / yl
    x = 3 - A - yu - fu
    xi_min = x - qu - trace_slope * SPREAD_CUT
    assert F(3, 2) <= xi_min <= x - ql <= 3
    signal_slope = hi((xi_min + 1)**2 / (20 * ((xi_min + 1)**2 - 5)))
    r = 4 - x
    assert r > 0
    k = hi(fu)
    bottom_trace = hi((1 - wl) / wl) / s
    t0 = bottom_trace * max(abs(s - wl), abs(s - wu)) + k * hi(qu) / s
    sigma, extra_trace = hi(F(1, 2)), hi(qu / 10)
    theta = k * (hi(1 / m) + sigma * t0)
    trace_factor = k * (sigma * hi(full_complement_upper(xi_min)) + extra_trace)
    mu = 1 - ql / 3 + ql**2 / 21
    weight = 5 * rho_lo * s * wl / mu
    first_gain = rho_lo * min(s * (1 - d - r_hi), (1 - s) * wl)
    assert first_gain > 0

    b_lo, b_hi = ql / (1 - fl), qu / (1 - fu)
    d_lo, d_hi = fl * b_lo, fu * b_hi

    def deficit_floor(lower, upper):
        # S_f, the shifted deficit, is in [lower, upper].
        # The two endpoints for H and C are bounded term by term.
        gain_lo = b_lo**2 + b_lo * lower
        gain_hi = b_hi**2 + b_hi * lower
        h_lo = full_overlap(x - qu) + gain_lo / 20
        h_hi = full_overlap(x - ql) + gain_hi / 20
        c_lo = ((r + ql)**2 + gain_lo) / 20
        c_hi = ((r + qu)**2 + gain_hi) / 20
        assert 0 < h_lo <= h_hi and 0 < c_lo <= c_hi
        s_lo, s_hi = lower + 2 * d_lo, upper + 2 * d_hi
        shift_lo = d_lo * lower + d_lo**2
        shift_hi = d_hi * upper + d_hi**2

        def charge_cancellation(bracket_lo, bracket_hi, lambda_plus):
            assert 0 < bracket_lo <= bracket_hi
            factor = lambda_plus / 6
            guard = hi(max(qu * factor, 120 * factor**2 * qu * h_hi / bracket_lo))
            guard += theta * hi(max(1, h_hi / c_lo))
            if guard > 1:
                return scalar
            intercept = lo(h_lo) - hi(qu * bracket_hi / 120)
            intercept -= theta * hi(c_hi) + k * t0 * extra_trace
            cancellation_slope = hi(qu / 120) * (1 + s_hi / (2 * r))
            spread_loss = (signal_slope + cancellation_slope + theta / 4) * trace_slope
            return charge(scalar, weight, max(0, intercept), spread_loss, trace_factor,
                                 bottom_trace, delta_credit, z_credit, first_gain, fl, yu)

        candidates = [scalar]
        for lam in (F(1, 2), F(1), F(3, 2)):
            bracket_lo = r**2 + r * s_lo + s_lo**2 / (4 * lam) + (1 + lam) * shift_lo
            bracket_hi = r**2 + r * s_hi + s_hi**2 / (4 * lam) + (1 + lam) * shift_hi
            candidates.append(charge_cancellation(bracket_lo, bracket_hi, 1 + lam))

        # The correction is nonnegative on the physical deficit interval.
        # Keep the quadratic whole when it is increasing on this interval.
        extra_hi = (r + 1 - ql) * s_hi - ql * s_lo**2 / (2 * (1 - ql))
        if r + 1 - ql >= ql * s_hi / (1 - ql):
            extra_hi = (r + 1 - ql) * s_hi - ql * s_hi**2 / (2 * (1 - ql))
        assert r + 1 >= 2 * qu and extra_hi >= 0
        candidates.append(charge_cancellation(r**2 + shift_lo, r**2 + shift_hi + extra_hi, F(1)))
        return max(candidates)

    step = 2 * (1 - b_lo) / DEFICIT_PARTS
    return min(large_spread, *(deficit_floor(i * step, (i + 1) * step)
                               for i in range(DEFICIT_PARTS)))


def residual_cover():
    def coupled(cell):
        if cell[5] > Q_EDGES[-2] or cell[3] + cell[5] >= 1:
            return F(0)
        return coupled_cofactor_floor(cell)

    methods = (
        ("entry cap", lambda cell: None if cell[2] + cell[4] > 1 else F(0)),
        ("#3431 restricted with surplus", restricted_surplus_floor),
        ("R249 full-space", residual_gram),
        ("coupled cofactor", coupled),
    )
    return [
        cover((*RESIDUAL_BOX, ql, qu), (0, 1, 2), methods, 42)
        for ql, qu in zip(Q_EDGES, Q_EDGES[1:])
    ]


EXTERIOR_NAMES = ("left", "right", "above residual", "scalar band", "high-f cap")


def stratum_representatives(cuts):
    """One point in each open interval and every closed cut point."""
    return (*cuts, *((left + right) / 2 for left, right in zip(cuts, cuts[1:])))


def contained_owners(y, f, q):
    """Ownership on the ambient box. This includes the physical face f + q = 1."""
    y_left, y_right, _, f_edge = RESIDUAL_BOX
    owners = [
        name
        for name, contains in (
            ("left", y < y_left and f < F_JOIN),
            ("right", y > y_right and f < F_JOIN),
            ("above residual", y_left <= y <= y_right and f_edge < f < F_JOIN),
            ("scalar band", F_JOIN <= f < F_CAP),
            ("high-f cap", F_CAP <= f),
        )
        if contains
    ]
    if y_left <= y <= y_right and f <= f_edge:
        for i, (ql, qu) in enumerate(zip(Q_EDGES, Q_EDGES[1:]), start=1):
            if ql <= q < qu or q == qu == F(1):
                owners.append(f"residual {i}")
    return owners


def shape_and_seams(closed):
    y_left, y_right, _, f_edge = RESIDUAL_BOX
    y_cuts = (Y_LO, y_left, y_right, Y_HI)
    f_cuts = (F(0), f_edge, F_JOIN, F_CAP, F(1))
    counts = Counter()
    for point in product(*(stratum_representatives(cuts) for cuts in (y_cuts, f_cuts, Q_EDGES))):
        owners = contained_owners(*point)
        assert len(owners) == 1, (point, owners)
        owner = owners[0]
        root = closed[owner]
        assert all(root[2 * i] <= x <= root[2 * i + 1] for i, x in enumerate(point)), (point, root)
        counts[owner] += 1
    assert set(counts) == set(closed)
    volumes = {}
    for name, (yl, yu, fl, fu, ql, qu) in closed.items():
        volumes[name] = (yu - yl) * (fu - fl) * (qu - ql)
    exterior_volume = sum(volumes[name] for name in EXTERIOR_NAMES)
    residual_volume = sum(volumes[name] for name in closed if name not in EXTERIOR_NAMES)
    assert exterior_volume == F(639, 2000) and residual_volume == F(3, 2000)
    assert exterior_volume + residual_volume == Y_HI - Y_LO
    return {
        "strata": sum(counts.values()), "strata_by_owner": dict(counts),
        "ambient_exterior_volume": exterior_volume, "ambient_residual_volume": residual_volume,
        "ambient_volume": exterior_volume + residual_volume,
    }


def check_seams(exterior, residual):
    y_left, y_right, _, f_edge = RESIDUAL_BOX
    q_bounds = (F(0), F(1))
    low_roots = (
        (Y_LO, y_left, F(0), F_JOIN, *q_bounds),
        (y_right, Y_HI, F(0), F_JOIN, *q_bounds),
        (y_left, y_right, f_edge, F_JOIN, *q_bounds),
    )
    assert tuple(row["root_y_f_q"] for row in exterior["exterior"]) == low_roots
    assert [row["root_y_f_q"] for row in exterior["concavity_endpoints"]] == [
        (Y_LO, Y_HI, f, f, *q_bounds) for f in (F_JOIN, F_CAP)
    ]
    cap_root = exterior["high_f_cap"]["root_y_f_q"]
    assert cap_root == (Y_LO, Y_HI, F_CAP, F(1), *q_bounds)
    residual_roots = [row["root_y_f_q"] for row in residual]
    assert residual_roots == [(*RESIDUAL_BOX, ql, qu) for ql, qu in zip(Q_EDGES, Q_EDGES[1:])]
    band_root = (Y_LO, Y_HI, F_JOIN, F_CAP, *q_bounds)
    closed = dict(zip(EXTERIOR_NAMES, (*low_roots, band_root, cap_root)))
    closed.update({f"residual {i}": root for i, root in enumerate(residual_roots, start=1)})
    partition = shape_and_seams(closed)
    assert partition["strata"] == 567
    return closed, partition


def main():
    preliminary = check_preliminary()
    exterior = exterior_cover()
    residual = residual_cover()
    closed, partition = check_seams(exterior, residual)
    exterior_checks = [
        *exterior["exterior"], *exterior["concavity_endpoints"], exterior["high_f_cap"]
    ]
    all_checks = [*exterior_checks, *residual]
    minimum = min(row["minimum_floor_exact"] for row in all_checks)
    scaled_floor = minimum * SCALE // 1
    count = sum(row["closed_leaves"] for row in all_checks)
    assert minimum > 0 and scaled_floor == 19182
    assert count == 4232
    report = {
        "trial": TRIAL,
        "crossing": s,
        "working_margin": MARGIN,
        "source": {
            "public_pr": "https://github.com/the-omega-institute/trureturing-experiments/pull/3437",
            "public_commit": PUBLIC_FORMULAS_COMMIT,
            "public_verifier_sha256": PUBLIC_FORMULAS_SHA256,
        },
        "preliminary": preliminary,
        "y_window": (Y_LO, Y_HI),
        "residual_y_f": RESIDUAL_BOX,
        "exterior_f_join": F_JOIN,
        "deficit_parts": DEFICIT_PARTS,
        "spread_cut": SPREAD_CUT,
        "closed_leaves_and_endpoint_checks": count,
        "exterior_leaves_and_endpoint_checks": sum(row["closed_leaves"] for row in exterior_checks),
        "residual_closed_leaves": sum(row["closed_leaves"] for row in residual),
        "coupled_cofactor_leaves": sum(row["methods"].get("coupled cofactor", 0) for row in residual),
        "global_excess_floor_exact": F(scaled_floor, SCALE),
        "global_excess_floor_down_1e12": scaled_floor,
        "global_minimum_tile_bound_exact": minimum,
        "closed_roots_y_f_q": closed,
        "partition": partition,
        **exterior,
        "residual": residual,
        "uncovered_admissible_regions": [],
    }
    print(json.dumps(report, default=str, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
