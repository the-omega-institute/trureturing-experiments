"""Exact global cover at tau=14337/1000. See residual-cofactor-crossing.md for the analytic proof.

Run with Python 3 and assertions enabled. This file needs only the standard library.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import comb, isqrt
import json

if not __debug__:
    raise RuntimeError("Run the verifier with Python assertions enabled")

TRIAL = F(14337, 1000)
FINAL_S = F(5427, 20000)
MARGIN = F(1, 10**6)
ROUND_SCALE = 10**12

REFERENCE_S, GAMMA = F(69, 250), F(25, 24)
Y_LO, Y_HI = F(2, 25), F(23, 50)
D, R_CAP, F_CAP, SPREAD = F(1, 20), F(13, 25), F(9, 100), F(6, 125)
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
        check_crossing(a, REFERENCE_S)
        assert b == GAMMA * (4 * a)**2
        assert 0 < F(9, 40) < F(1, 4) and 6 * F(9, 40)**2 > b
        assert 0 < F(7, 80) + b / F(21, 10) < F(1, 4)

        # The reference crossing restricts the spread of the same pencil.
        ref_c = constant_reciprocal_crossing_weight(REFERENCE_S)
        ref_h = 1 - a - REFERENCE_S
        assert 0 < Y_LO < ref_c / (2 * GAMMA) < Y_HI < 4 * a
        assert all(GAMMA * y**2 + ref_c * (ref_h - y) > b for y in (Y_LO, Y_HI))
        assert 0 < defect and F(6, 5) * defect < SPREAD
        self.preliminary = {
            "a_max": str(a),
            "budget_max": str(b),
            "h": str(h),
            "eta": str(self.eta),
            "reference_crossing": str(REFERENCE_S),
            "reference_endpoint_excesses": [
                str(GAMMA * y**2 + ref_c * (ref_h - y) - b) for y in (Y_LO, Y_HI)
            ],
            "defect_upper": str(defect),
            "R_upper": str((b - GAMMA * Y_LO**2) / self.c_pre),
        }
        assert (b - GAMMA * Y_LO**2) / self.c_pre < R_CAP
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


# Shared trial and closed domains used by all four rounds.
cert = Certificate(TRIAL, FINAL_S)
gamma, d = GAMMA, D
s, A, B, h = cert.s, cert.a, cert.b, cert.h
ylo, yhi = Y_LO, Y_HI
f_cap, r_cap, spread = F_CAP, R_CAP, SPREAD
f_end = F(233, 10000)
sigma = SIGMA
box = (F(2819, 10000), F(229, 625), F(0), F(309, 100000))
lo, hi = sqrt_lower, sqrt_upper
assert 0 < f_end < f_cap
assert F(9, 4) * f_end < cert.eta
assert 1 <= 2 - A - yhi - f_end - F(2, 5) * spread / ylo
assert 2 - A - ylo <= 2

# A positive denominator after clearing rho=5/(9 D_y).
D0 = 3 + F(7, 40) + B / F(21, 20)
a2 = gamma / F(21, 20)

def denominator(y):
    return D0 - a2 * y**2


assert denominator(yhi) > 0

# Uniform convexity of each numerator branch in y for the scalar floor.
# P'' = 2 gamma D_y - 4 a2 y T' - 2 a2 T + (5/9)L''.
assert (
    2 * gamma * denominator(yhi)
    - 4 * a2 * yhi * max(0, 2 * gamma * yhi - 2 * s)
    - 2 * a2 * max(0, gamma * yhi**2 + 2 * (s + f_cap) * (h - ylo) - B)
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
    """R243 supporting-line bound using the uniform restriction factor 3/5."""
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
    theta = k * (sqrt_upper(1 / min(s, wl)) + sigma * bottom_trace * max(abs(s - wl), abs(s - wu)))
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
        trace_loss = tangent * comp_hi * k * sigma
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


# R244 improved first-order budget and four-dimensional moments.
theta_young = F(99, 100)
N = F(1, 8) + 2 * s
Nplus = 25 * theta_young * s / 8

def full_overlap(x):
    return (x**2 + 2 * (x - 2)) / 20


def full_complement_upper(x):
    return ((4 - x)**2 + 1 + (3 - x)**2) / 20


def restricted_surplus_floor(yl, yu, fl, fu, ql, qu):
    """R244 budget for the three-plane estimate used in the upper q band."""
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


# R245 cap correction and R246 integration.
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


def corrected(cell, include_surplus=False):
    yl, yu, fl, fu, ql, qu = cell
    base = scalar_floor(yl, yu, fl, fu)
    wl, wu = h - yu - fu, h - yl - fl
    rho_lo, rho_hi = cert.rho(yl), cert.rho(yu)
    m = min(s, wl)
    assert m > s * d
    r_hi = min(r_cap, (B - gamma * yl**2) / cert.c_pre)
    k = hi(fu)
    inv = hi(1 / m)
    bottom_trace = hi((1 - wl) / wl) / s
    intercept_trace = bottom_trace * max(abs(s - wl), abs(s - wu))
    slope = F(2, 5) / yl
    trace_before_q = 3 - A - yu - fu
    x = trace_before_q - qu
    xi_min = x - slope * spread
    if not 2 <= xi_min <= x <= trace_before_q - ql <= 3:
        return base
    intercept_trace += k * hi(qu) / s
    sigma = hi(F(1, 2))
    extra_trace = hi(qu / 10)
    alpha = hi(qu / 2)
    theta = k * (inv + sigma * intercept_trace)

    def moments(q):
        trace = trace_before_q - q
        moment_gain = (q / (1 - fl))**2 / 20
        overlap = full_overlap(trace) + moment_gain
        complement = (4 - trace)**2 / 20 + moment_gain
        corrected_complement = ((4 - trace_before_q)**2 + (fl * q / (1 - fl))**2) / 20
        return overlap, complement, corrected_complement

    # Before spread loss H decreases with q and both complement bounds increase.
    # For the H-derivative guard use the maximum H and minimum complements.
    assert qu / (1 - fl)**2 < x + 1
    assert 0 <= ql <= qu <= 1 and 0 <= fl <= fu <= box[3]
    guard_H, guard_C, guard_C_star = moments(ql)
    assert min(guard_H, guard_C, guard_C_star) > 0
    if alpha * hi(guard_H / guard_C_star) + theta * hi(guard_H / guard_C) > 1:
        return base
    H, C, C_star = moments(qu)
    intercept = lo(H) - alpha * hi(C_star) - theta * hi(C) - k * intercept_trace * extra_trace
    spread_loss = (F(7, 20) + (alpha + theta) / 4) * slope
    trace_factor = k * (sigma * hi(full_complement_upper(xi_min)) + extra_trace)
    weight = 5 * rho_lo * s * wl

    first_gain = rho_lo * min(s * (1 - d - r_hi), (1 - s) * wl)
    assert first_gain > 0
    delta_cost = cert.j1_delta
    if include_surplus:
        t = N + 9 * fu / 4
        assert t + d < Nplus
        surplus = Nplus / t - 1
        young_debit = theta_young / (1 - theta_young) * 9 * s * fu / (32 * (1 - d))
        delta_cost = s / 2 + young_debit + (s * surplus + m * Nplus / t**2) * qu / 2
        base += rho_lo * m * surplus * ql / 2
    delta_base = 2 * (1 - r_hi + fl - d) - rho_hi * delta_cost
    assert delta_base > 0
    return charge(base, weight, max(0, intercept), spread_loss, trace_factor, bottom_trace,
                  delta_base, 2 * (s + fl), first_gain, fl, yu)


def volume(cell):
    a, b, c, e, g, j = cell
    return (b - a) * (e - c) * (j - g)


def bisect(cell, split_q):
    a, b, c, e, g, j = cell
    normalized_widths = (b - a, 2 * (hi(e) - lo(c)), (j - g) / 4)
    axis = max(range(3 if split_q else 2), key=normalized_widths.__getitem__)
    low, high = cell[2 * axis:2 * axis + 2]
    mid = ((lo(low) + lo(high)) / 2)**2 if axis == 1 else (low + high) / 2
    assert low < mid < high
    left, right = list(cell), list(cell)
    left[2 * axis + 1] = right[2 * axis] = mid
    return tuple(left), tuple(right)


def residual_cover(root, original_budget_depth, allow_surplus=False):
    pending = [(root, 0)]
    leaves = []
    while pending:
        cell, depth = pending.pop()
        if cell[4] + cell[2] > 1:
            leaves.append((cell, "entry_cap", None))
            continue
        floor = corrected(cell)
        if floor > MARGIN:
            leaves.append((cell, "corrected_full", floor))
            continue
        if depth >= original_budget_depth and allow_surplus:
            inherited = restricted_surplus_floor(*cell)
            with_surplus = corrected(cell, include_surplus=True)
            if max(inherited, with_surplus) > MARGIN:
                if inherited < with_surplus:
                    method = ("corrected_with_surplus" if inherited > MARGIN
                              else "corrected_with_surplus_inherited_below_margin")
                    leaves.append((cell, method, with_surplus))
                else:
                    leaves.append((cell, "R244_with_surplus", inherited))
                continue
        depth_limit = 28 if allow_surplus else original_budget_depth
        assert depth < depth_limit, (cell, floor)
        pending.extend((child, depth + 1) for child in bisect(cell, split_q=allow_surplus))
    assert sum(volume(cell) for cell, _, _ in leaves) == volume(root)
    return leaves


def rounded_down(value):
    return str(F(value * ROUND_SCALE // 1, ROUND_SCALE))


def summary(leaves, root, original_budget_depth):
    minimum_cell, minimum_method, minimum = min(
        (leaf for leaf in leaves if leaf[2] is not None), key=lambda leaf: leaf[2]
    )
    exact_rows = [[*map(str, cell), method, str(floor)] for cell, method, floor in leaves]
    return {
        "root": list(map(str, root)),
        "original_budget_depth": original_budget_depth,
        "closed_leaves": len(leaves),
        "method_counts": dict(Counter(method for _, method, _ in leaves)),
        "minimum_floor_down_1e12": rounded_down(minimum),
        "minimizing_cell": list(map(str, minimum_cell)),
        "minimizing_method": minimum_method,
        "leaf_sha256": sha256(json.dumps(exact_rows, separators=(",", ":")).encode()).hexdigest(),
        "unresolved_count": 0,
    }


def correction_point():
    y, f, q = F(27, 80), F(0), F(3, 10)
    yl, yu, fl, fu = box
    assert yl <= y <= yu and fl <= f <= fu and q == F(3, 10)

    w, slope = h - y, F(2, 5) / y
    x = 3 - A - y - q
    minimum_trace = x - slope * spread
    assert w > 0 and 2 <= minimum_trace <= x <= 3 and 0 <= q <= 1 - f

    H = full_overlap(x)
    C = (4 - x)**2 / 20
    corrected_C = C - q * (4 - x) / 10
    assert corrected_C == (4 - x) * (4 - x - 2 * q) / 20
    assert 0 < q * H / 2 <= corrected_C < C
    assert (4 - x - q)**2 >= 5 * q**2 and 4 - x - q > 0
    assert F(9, 80) < F(7, 20)**2

    cancellation_upper = hi(q * corrected_C / 2)
    intercept = lo(H) - cancellation_upper
    loss_slope = slope * (F(7, 20) + hi(q / 2) / 4)
    assert 0 < intercept and 0 < loss_slope
    assert lo(H)**2 <= H <= hi(H)**2
    assert cancellation_upper**2 >= q * corrected_C / 2
    assert hi(q / 2)**2 >= q / 2

    rho = cert.rho(y)
    weight = 5 * rho * s * w
    r_hi = min(r_cap, (B - gamma * y**2) / cert.c_pre)
    delta_credit = 2 * (1 - r_hi - d) - rho * cert.j1_delta
    z_credit = 2 * s
    spread_credit = cert.spread_credit - 2 * weight * intercept * loss_slope
    assert min(delta_credit, z_credit, spread_credit) > 0

    scalar = scalar_floor(y, y, f, f)
    old_full_intercept_upper = hi(H) - lo(q * C / 2)
    assert old_full_intercept_upper > 0 and lo(q * C / 2)**2 <= q * C / 2
    old_full_excess_upper = scalar + weight * old_full_intercept_upper**2
    old_restricted_excess = scalar + 3 * rho * s * w * overlap(2 - A - y)
    assert old_restricted_excess == -F(7031107287722737, 6735635820000000000)
    assert old_full_excess_upper < 0 and old_restricted_excess < 0

    excess = scalar + weight * intercept**2
    assert excess > F(12, 25000)


    return str(F(excess * 10**10 // 1, 10**10))


def check_latitude_arithmetic():
    """Check the cube inequalities and quadrature constants in the analytic bridge."""
    for k in range(6):
        value = 2 * comb(k, 2) - 4 * k + 6
        assert value >= 2 * comb(k, 4) - 4 * comb(k, 5) >= 0
        if k <= 4:
            assert value >= 0 and comb(k, 3) >= k - 2

    node = F(1, 6)
    assert tuple((1 + 24 * node**j) / 25 for j in range(3)) == (1, F(1, 5), F(1, 15))
    for j, multiplier in enumerate((F(1, 5), F(1), F(5))):
        assert 24 * 6 * node**(4-j) * (1-node)**j == F(5, 9) * multiplier

    # v(y) = v*/2 + (B-gamma*y**2)/(12*v*).
    v_star = F(7, 40)
    assert B - gamma * (4 * A)**2 == 0
    assert 0 < v_star / 2 <= v_star / 2 + B / (12 * v_star) < F(1, 4)
    assert F(2, 5) / ylo == 5  # side-marginal square-root tangent
    assert F(9, 80) < F(7, 20)**2 and F(1, 20) < F(1, 4)**2
    assert F(3, 5) == F(2, 4 * 5) / F(2, 3 * 4) == F(3, 3 + 2)
    assert 0 < theta_young < 1
    assert N + d + 9 * box[3] / 4 < Nplus


def exterior_cover(root):
    """Cover one closed R243 rectangle and check exact leaf area."""
    pending = [(root, 0)]
    count = 0
    area = 0
    least = None
    while pending:
        cell, depth = pending.pop()
        yl, yu, fl, fu = cell
        floor = exterior_floor(*cell)
        if floor > MARGIN:
            count += 1
            area += (yu - yl) * (fu - fl)
            least = floor if least is None else min(floor, least)
            continue
        assert depth < 32, (cell, floor)
        if yu - yl > 4 * (hi(fu) - lo(fl)) or (
            yu - yl > 12 * (fu - fl) and fl > F(1, 1000)
        ):
            mid = (yl + yu) / 2
            assert yl < mid < yu
            pending.extend([((yl, mid, fl, fu), depth + 1), ((mid, yu, fl, fu), depth + 1)])
        else:
            mid = ((lo(fl) + lo(fu)) / 2)**2
            assert fl < mid < fu
            pending.extend([((yl, yu, fl, mid), depth + 1), ((yl, yu, mid, fu), depth + 1)])
    yl, yu, fl, fu = root
    assert area == (yu - yl) * (fu - fl)
    return {
        "root": list(map(str, root)),
        "closed_leaves": count,
        "minimum_floor_down_1e12": rounded_down(least),
    }


def cover_y(floor, margin):
    pending = [(ylo, yhi, 0)]
    count = 0
    length = 0
    least = None
    while pending:
        yl, yu, depth = pending.pop()
        lower = floor(yl, yu)
        if lower > margin:
            count += 1
            length += yu - yl
            least = lower if least is None else min(lower, least)
            continue
        assert depth < 26, (yl, yu, lower)
        midpoint = (yl + yu) / 2
        assert yl < midpoint < yu
        pending.extend([(yl, midpoint, depth + 1), (midpoint, yu, depth + 1)])
    assert length == yhi - ylo
    return {"closed_leaves": count, "minimum_floor_down_1e12": rounded_down(least)}


def main():
    check_latitude_arithmetic()
    left, right, bottom, top = box
    assert ylo < left < right < yhi and 0 == bottom < top < f_end < f_cap < 1

    exterior = [exterior_cover(root) for root in (
        (ylo, left, bottom, f_end),
        (right, yhi, bottom, f_end),
        (left, right, top, f_end),
    )]
    assert sum(leaf["closed_leaves"] for leaf in exterior) == 1651

    # Pointwise concavity joins the two scalar endpoints on [f_end, f_cap].
    endpoints = []
    for f in (f_end, f_cap):
        endpoint = cover_y(lambda yl, yu: scalar_floor(yl, yu, f, f), MARGIN)
        endpoints.append({"f": str(f), **endpoint})
    high_cap = cover_y(cert.cap, F(1, 10000))
    assert high_cap["closed_leaves"] == 4

    split = F(63, 200)
    assert F(3, 10) < split < 1
    lower_root, upper_root = (*box, F(0), split), (*box, split, F(1))
    lower, upper = residual_cover(lower_root, 16), residual_cover(upper_root, 5, True)
    residual = [summary(lower, lower_root, 16), summary(upper, upper_root, 5)]
    assert [region["closed_leaves"] for region in residual] == [1389, 152]

    points = {}
    for y, f, q in ((F(27, 80), F(0), F(3, 10)),
                    (F(27, 80), F(1, 1000), split)):
        floor = corrected((y, y, f, f, q, q))
        assert floor > MARGIN
        points[",".join(map(str, (y, f, q)))] = rounded_down(floor)

    print(json.dumps({
        "trial": str(TRIAL),
        "reference_crossing": str(REFERENCE_S),
        "crossing": str(FINAL_S),
        "preliminary": cert.preliminary,
        "common_strict_margin": str(MARGIN),
        "y_window": list(map(str, (ylo, yhi))),
        "exterior": exterior,
        "scalar_concavity_endpoints": endpoints,
        "high_f_cap": {"f_interval": [str(f_cap), "1"], **high_cap},
        "residual": residual,
        "R245_point_floor_down_1e10": correction_point(),
        "R246_sample_point_floors_down_1e12": points,
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
