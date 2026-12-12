"""Exact global cover at tau=143357/10000. See residual-gram-crossing.md.

Run with Python 3 and assertions enabled. Only the standard library is needed.
The inherited arithmetic is transcribed from PR #3431 at BASE_HEAD.
BASE_SHA256 identifies the original source, for provenance in the replay output.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import comb, isqrt
import json

if not __debug__:
    raise RuntimeError("Run the verifier with Python assertions enabled")

TRIAL = F(143357, 10000)
CROSSING = F(5427, 20000)
MARGIN = F(1, 10000)

LOW_REFERENCE, HIGH_REFERENCE = F(67, 200), F(53, 250)
GAMMA = F(25, 24)
Y_LO, Y_HI = F(123, 1000), F(11, 25)
F_JOIN = F(279, 10000)
D, R_CAP, F_CAP, SPREAD = F(1, 20), F(13, 25), F(9, 100), F(6, 125)
BOX = F(53, 200), F(77, 200), F(0), F(3, 400)
Q_EDGES = F(0), F(9, 25), F(9, 20), F(1)
BASE_HEAD = "e83b8fe4ff181b23df228652c4dfa1a477cc3b98"
BASE_SHA256 = "174df5d4636b8552a807b78250169db407188ca6827b63bbf024efdbab222d9a"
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
    assert N + d + 9 * BOX[3] / 4 < Nplus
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
        "minimum_floor_down_1e12": F(worst_value * 10**12 // 1, 10**12),
        "minimum_cell": worst_cell, "minimum_method": worst_method,
        "exact_leaf_sha256": sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest(),
    }


def exterior(box=BOX, f_join=F_JOIN):
    yl, yu, fl, fu = box
    assert Y_LO < yl < yu < Y_HI and 0 == fl < fu < f_join <= F_JOIN < F_CAP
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


def residual(box=BOX):
    methods = (
        ("entry cap", lambda cell: None if cell[2] + cell[4] > 1 else F(0)),
        ("#3431 restricted with surplus", restricted_surplus_floor),
        ("R248 residual Gram", residual_gram),
    )
    return [cover((*box, ql, qu), (0, 1, 2), methods, 35)
            for ql, qu in zip(Q_EDGES, Q_EDGES[1:])]


def main():
    preliminary = check_preliminary()
    exterior_checks = exterior()
    residual_checks = residual()
    point = (F(17, 50), F(9, 10**6), F(107, 250))
    point_floor = residual_gram(tuple(x for value in point for x in (value, value)))
    assert point_floor > MARGIN
    report = {
        "trial": TRIAL, "final_crossing": CROSSING, "strict_margin": MARGIN,
        "source_head": BASE_HEAD, "source_sha256": BASE_SHA256,
        "preliminary": preliminary, "y_window": [Y_LO, Y_HI],
        "residual_y_f": BOX, **exterior_checks, "residual": residual_checks,
        "point_y_f_q": point, "point_floor_down_1e12": F(point_floor * 10**12 // 1, 10**12),
        "uncovered_admissible_regions": [],
    }
    print(json.dumps(report, indent=2, default=str, allow_nan=False))


if __name__ == "__main__":
    main()
