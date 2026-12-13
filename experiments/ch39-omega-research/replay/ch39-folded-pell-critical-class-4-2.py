"""Source-only replay of the class (4,2) period-26 critical-band exclusion."""
from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import groupby
from math import comb, isqrt
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
import json
import os
import sys


TRANSITIONS = (
    (1, 2, 3),    # 0 (start)
    (4, 5, 6),    # 1
    (0, 5, 7),    # 2
    (0, 8, 6),    # 3
    (9, 10, 9),   # 4
    (1, 10, 11),  # 5
    (1, 12, 9),   # 6
    (13, 2, 11),  # 7
    (13, 12, 3),  # 8
    (4, 14, 14),  # 9
    (4, 14, 14),  # 10
    (15, 5, 14),  # 11
    (15, 14, 6),  # 12
    (15, 8, 7),   # 13
    (9, 10, 9),   # 14
    (9, 12, 11),  # 15
)


SWAP = str.maketrans('12', '21')


# Outward physical interval map from the Book period-26 replay.
CMIN, CMAX = Q(16257, 20000), Q(203233, 250000)
M, DELTA, THETA = Q(137, 10000), Q(47620758, 10**12), Q(51667097, 10**12)
GRID = 10**16
S, S2, S3, S4 = GRID, GRID**2, GRID**3, GRID**4


def up(n, d):
    return -(-n // d)


def enclose(x, grid=GRID):
    n = x.numerator * grid
    return n // x.denominator, up(n, x.denominator)


def e_of(c):
    return (1 - c) / (1 + c)


def g(e, x):
    return (e + x) / (1 + e*x)


def prefactor(c):
    return c**9 / (1 - e_of(c))**17


EMIN, EMAX = e_of(CMAX), e_of(CMIN)
H = g(EMAX, M)**2
LAMBDA = EMIN * g(EMIN, -M)
T = EMIN**2 / 2
M_UP, H_UP = enclose(M)[1], enclose(H)[1]
T_BEFORE = enclose(THETA)[0]
H_BEFORE = enclose(-DELTA)[1]
START = (
    (enclose(Q(3, 4))[0], enclose(Q(4, 3))[1]),
    (enclose(Q(49, 50)*(1 + T)**2)[0], S),
    (enclose(T)[0], M_UP),
    (enclose(LAMBDA)[0], H_UP),
)
RETENTION = (enclose(CMIN)[0], enclose(CMAX)[1])


@lru_cache(maxsize=32768)
def parameter_box(c0, c1):
    # Both e and the ratio prefactor decrease throughout the parent bracket.
    # F(c)=(1+c)^17/(2^17 c^8), so these quotients round S*F(c) directly.
    e0 = (S - c1) * S // (S + c1)
    e1 = up((S - c0) * S, S + c0)
    f0 = (S + c1)**17 // (2**17 * (S * c1)**8)
    f1 = up((S + c0)**17, 2**17 * (S * c0)**8)
    return e0, e1, f0, f1


def advance(row, box, c0, c1, e0, e1):
    (r0, r1), (w0, w1), (t0, t1), (h0, h1) = box
    p0 = r0*r0*S // (S2 + r0*r0)
    p1 = up(r1*r1*S, S2 + r1*r1)
    if row == '3':
        a0 = a1 = S
        b0, b1 = c0, c1
        j0, j1 = t0, t1
        k0 = 0 if h0 <= 0 <= h1 else min(abs(h0), abs(h1))
        k1 = max(abs(h0), abs(h1))
        r0, r1 = r0*c0 // S, up(r1*c1, S)
        n0 = n1 = S
        z_p0, z_p1 = p1, p0
    else:
        if row == '1':
            h0, h1 = -h1, -h0
        n0 = S + (e0 if h0 >= 0 else e1)*h0 // S
        n1 = S + up((e1 if h1 >= 0 else e0)*h1, S)
        a0 = (S-e1)*S2 // (S2 + e1*t1)
        a1 = up((S-e0)*S2, S2 + e0*t0)
        b0 = n0*S2 // (S2 + e1*t1)
        b1 = up(n1*S2, S2 + e0*t0)
        j0 = (e0+t0)*S2 // (S2 + e0*t0)
        j1 = up((e1+t1)*S2, S2 + e1*t1)
        k0 = (e0+h0)*S2 // (S2 + e0*h0)
        k1 = up((e1+h1)*S2, S2 + e1*h1)
        assert min(a0, b0, j0, k0) > 0
        r0, r1 = r0*n0 // (S-e0), up(r1*n1, S-e1)
        z_p0, z_p1 = p0, p1

    aa0, aa1, bb0, bb1 = a0*a0, a1*a1, b0*b0, b1*b1
    z0 = w0*(aa0*(S-z_p0)+bb0*z_p0) // S3
    z1 = min(S, up(w1*(aa1*(S-z_p1)+bb1*z_p1), S3))
    assert 0 <= z0 <= z1 <= S
    w0 = 4*z0*S2 // (S+z0)**2
    w1 = min(S, up(4*z1*S2, (S+z1)**2))
    v0 = box[1][0]*bb0*p0
    v1 = box[1][1]*bb1*p1
    # v0,v1 have scale S**4. t' numerator uses V², times (K/V)².
    trace_num0 = j0*j0*S4 + k0*k0*v0
    trace_num1 = j1*j1*S4 + k1*k1*v1
    t0 = trace_num0 // (S4*(S+z1))
    t1 = min(M_UP, up(trace_num1, S4*(S+z0)))
    if row == '3':
        h_products = (j0*h0, j0*h1, j1*h0, j1*h1)
        h0, h1 = min(h_products) // S, up(max(h_products), S)
    else:
        h0, h1 = j0*k0 // S, up(j1*k1, S)
        if row == '1':
            h0, h1 = -h1, -h0
    return ((r0, r1), (w0, w1), (t0, t1),
            (max(-H_UP, h0), min(H_UP, h1))), n0, n1


def meet(left, right):
    return max(left[0], right[0]), min(left[1], right[1])


def gap(box):
    return max(lo-hi for lo, hi in box)


# R501 closed return-map cover, with the inherited inlet applied.


def grid_box(low, high):
    return enclose(low)[0], enclose(high)[1]


def clip(box, coordinate, interval):
    value = meet(box[coordinate], interval)
    if value[0] > value[1]:
        return None
    return (*box[:coordinate], value, *box[coordinate+1:])


def inlet_box(word):
    upper = {'1': Q(624, 625), '3': Q(4997, 5000), '2': Q(10009, 10000)}
    return grid_box(Q(979, 1000), upper[word[-4]])


def terminal_ratio_box():
    k0 = 1 - e_of(CMAX)
    return grid_box(Q(89, 100)/k0, Q(4529, 5000)/k0)


def score_gap(box):
    s = S
    (r0, r1), (_, w1), (t0, _), _ = box
    r = min(max(s, r0), r1)
    # This rational is (14/5)^2 minus the upper bound for L^2.
    return Q(196, 25) - Q(4*w1*(s+r)**2*s, (s+t0)**2*(s*s+r*r))


def final_pinch_score_gap(overlap, t_min, h_min, e_min):
    # This is a separate upper bound on the same output score. Write Z for
    # U²+V², p for the output angular share and G for K/V at the final pinch.
    # L² = 16 Z (1+R)² / ((1+R²)(1+J²+(1+G²p)Z)²).
    s = S
    (r0, r1), (w0, w1), _, _ = overlap
    r = min(max(s, r0), r1)
    angular_min = r0*r0*s//(s*s+r0*r0)

    # W=4Z/(1+Z)² and Z<=1. Invert on that branch with outward integer roots.
    root = isqrt((s-w0)*s)
    root_upper = root + (root*root != (s-w0)*s)
    root_lower = isqrt((s-w1)*s)
    z_min = (s-root_upper)*s//(s+root_upper)
    z_max = up((s-root_lower)*s, s+root_lower)

    j_min = (e_min+t_min)*s*s//(s*s+e_min*t_min)
    g_min = (e_min+h_min)*s*s//(s*s+e_min*h_min)
    assert min(j_min, g_min) > 0
    a = s+j_min*j_min//s
    b = s+g_min*g_min*angular_min//(s*s)
    angular_numerator = (s+r)**2
    angular_denominator = s*s+r*r
    # Z/(a+bZ)² peaks at a/b in real units, clipped to the Z interval.
    if b*z_min <= a*s <= b*z_max:
        bound = Q(4*s*s*angular_numerator, a*b*angular_denominator)
    else:
        z = z_min if a*s < b*z_min else z_max
        bound = Q(16*z*s**3*angular_numerator, angular_denominator*(a*s+b*z)**2)
    return Q(196, 25)-bound


def return_sweep(word, initial, c, inlet):
    s = S
    e0, e1, pref_lo, pref_hi = parameter_box(*c)
    num_lo = num_hi = s
    box = initial
    for i, row in enumerate(word):
        if i == 23:
            before = box[0]
            box = clip(box, 0, inlet)
            if box is None:
                return None, 'inlet', max(before[0]-inlet[1], inlet[0]-before[1]), i
        if i == 25:
            _, _, (t0, t1), (h0, h1) = box
            t_cut, h_cut = T_BEFORE, H_BEFORE
            margin = max(t_cut-t1, h0-h_cut)
            if margin > 0:
                return None, 'signed_input', margin, i
            box = (*box[:2], (max(t0, t_cut), t1), (h0, min(h1, h_cut)))
        box, n0, n1 = advance(row, box, *c, e0, e1)
        num_lo = num_lo*n0//s
        num_hi = up(num_hi*n1, s)

    mult_lo = pref_lo*num_lo//s
    mult_hi = up(pref_hi*num_hi, s)

    if mult_hi < s:
        return None, 'multiplier_below', s-mult_hi, len(word)
    if mult_lo > s:
        return None, 'multiplier_above', mult_lo-s, len(word)
    overlap = tuple(meet(a, b) for a, b in zip(initial, box, strict=True))
    gap = max(lo-hi for lo, hi in overlap)
    if gap > 0:
        return None, 'disjoint_return', gap, len(word)
    gap = score_gap(overlap)
    if gap > 0:
        return None, 'score', (gap.numerator*s)//gap.denominator, len(word)
    gap = final_pinch_score_gap(overlap, max(t0, t_cut), h0, e0)
    if gap > 0:
        return None, 'final_pinch_score', (gap.numerator*s)//gap.denominator, len(word)
    # Every feasible c satisfies F(c)*P=1 for some P in [num_lo,num_hi].
    # With P held constant, |F'| < 10/21 and P < 21/20 give
    # |(F*P)'| < 1/2. Twice the endpoint excess or deficit lower-bounds
    # the distance to a root, in the same grid as retention.
    assert 0 < num_lo <= num_hi and 20*num_hi < 21*s
    left_pref_lo = parameter_box(c[0], c[0])[2]
    right_pref_hi = parameter_box(c[1], c[1])[3]
    left_gap = max(0, left_pref_lo*num_lo//s-s)
    right_gap = max(0, s-up(right_pref_hi*num_hi, s))
    tightened = (c[0]+2*left_gap, c[1]-2*right_gap)
    if tightened[0] > tightened[1]:
        return None, 'retention_disjoint', tightened[0]-tightened[1], len(word)
    return (overlap, tightened), None, None, len(word)


def certify_word(word):
    inlet = inlet_box(word)
    start = clip(START, 0, terminal_ratio_box())
    assert start is not None
    pending = [(start, RETENTION, '')]
    leaves = []
    maps, rows = 0, 0
    while pending:
        box, c, branch = pending.pop()
        for _ in range(min(3, 96 - maps)):
            maps += 1
            overlap, reason, margin, evaluated = return_sweep(word, box, c, inlet)
            rows += evaluated
            if reason is not None:
                leaves.append([branch, reason, margin])
                break
            box, c = overlap
        else:
            split_c = 100*(c[1]-c[0]) > box[0][1]-box[0][0]
            lo, hi = c if split_c else box[0]
            if len(branch) == 9 or maps >= 96 or hi-lo < 2:
                leaves.append([branch, 'open', box, c])
                continue
            mid = (lo+hi)//2
            if split_c:
                pending.append((box, (mid, hi), branch+'C'))
                pending.append((box, (lo, mid), branch+'c'))
            else:
                pending.append((((mid, hi), *box[1:]), c, branch+'R'))
                pending.append((((lo, mid), *box[1:]), c, branch+'r'))
    return {'sweeps': maps, 'row_evaluations': rows, 'leaves': leaves}


# R502 per-parent continuation, with a sharper certified inlet.


def ceil_sqrt_fraction(n, d):
    root = isqrt(n // d)
    return root + (root*root*d != n)


def apply_score(box):
    (r0, r1), (w0, w1), (t0, t1), h = box
    r = min(max(S, r0), r1)
    angular_num = (S+r)**2
    angular_den = S*S+r*r
    diff = 49*(S+t0)**2*angular_den - 25*S*w1*angular_num
    if diff > 0:
        # The positive integer is the exact cross-multiplication gap.
        return None, diff
    w0 = max(w0, 49*(S+t0)**2*angular_den // (25*S*angular_num))
    t1 = min(t1, ceil_sqrt_fraction(25*w1*S*angular_num, 49*angular_den)-S)
    return ((r0, r1), (w0, w1), (t0, t1), h), 0


def terminal_trace(output, before, e0, e1):
    # The output W inverts to the final pinch Z on its physical branch.
    (r0, r1), (w0, w1), trace, _ = output
    _, _, (t0, t1), (h0, h1) = before
    d0, d1 = isqrt((S-w1)*S), ceil_sqrt_fraction((S-w0)*S, 1)
    z0, z1 = (S-d1)*S//(S+d1), up((S-d0)*S, S+d0)
    j0 = (e0+t0)*S*S // (S*S+e0*t0)
    j1 = up((e1+t1)*S*S, S*S+e1*t1)
    g0 = (e0+h0)*S*S // (S*S+e0*h0)
    g1 = up((e1+h1)*S*S, S*S+e1*h1)
    assert min(j0, g0) > 0
    p0, p1 = r0*r0*S//(S*S+r0*r0), up(r1*r1*S, S*S+r1*r1)
    a0, a1 = j0*j0*S, j1*j1*S
    b0, b1 = g0*g0*p0, g1*g1*p1
    # t = (J² + G² p Z)/(1+Z). Its derivative in Z has constant sign.
    x0 = z1 if b0 <= a0 else z0
    x1 = z0 if b1 <= a1 else z1
    lower = (a0*S+b0*x0) // (S*S*(S+x0))
    upper = up(a1*S+b1*x1, S*S*(S+x1))
    return (*output[:2], meet(trace, (lower, upper)), output[3])


def continuation_sweep(word, stations, c):
    e0, e1, f0, f1 = parameter_box(*c)
    factors = []
    numerator0 = numerator1 = S
    for i, row in enumerate(word):
        target = (i+1) % 26
        image, n0, n1 = advance(row, stations[i], *c, e0, e1)
        stations[target] = tuple(map(meet, stations[target], image))
        if (margin := gap(stations[target])) > 0:
            return 'forward_intersection', margin, i+1, 0, c
        numerator0 = numerator0*n0//S
        numerator1 = up(numerator1*n1, S)
        factors.append((c[0], c[1]) if row == '3' else
                       (n0*S//(S-e0), up(n1*S, S-e1)))

    assert 0 < numerator0 <= numerator1 and 20*numerator1 < 21*S
    if (margin := numerator0*f0//S - S) > 0:
        return 'multiplier_above', margin, 26, 0, c
    if (margin := S - up(numerator1*f1, S)) > 0:
        return 'multiplier_below', margin, 26, 0, c

    f_left = parameter_box(c[0], c[0])[2]
    f_right = parameter_box(c[1], c[1])[3]
    c = (c[0]+2*max(0, numerator0*f_left//S-S),
         c[1]-2*max(0, S-up(numerator1*f_right, S)))
    if c[0] > c[1]:
        return 'retention_intersection', c[0]-c[1], 26, 0, c

    # Inverse propagation uses R_in=R_out/gain with positive gains.
    for i in range(25, -1, -1):
        out0, out1 = stations[(i+1) % 26][0]
        p0, p1 = factors[i]
        assert 0 < p0 <= p1
        ratio = meet(stations[i][0], (out0*S//p1, up(out1*S, p0)))
        if ratio[0] > ratio[1]:
            return 'inverse_ratio_intersection', ratio[0]-ratio[1], 26, 26-i, c
        stations[i] = (ratio, *stations[i][1:])

    stations[0] = terminal_trace(stations[0], stations[25], e0, e1)
    if (margin := gap(stations[0])) > 0:
        return 'terminal_trace_intersection', margin, 26, 26, c
    updated, margin = apply_score(stations[0])
    if margin:
        return 'score', margin, 26, 26, c
    stations[0] = updated
    diff = final_pinch_score_gap(
        updated, stations[25][2][0], stations[25][3][0], e0)
    if diff > 0:
        return 'final_pinch_score', [diff.numerator, diff.denominator], 26, 26, c
    return None, None, 26, 26, c


def initial_stations(word, box):
    # All sides obey the inherited trace and h caps. R and W start
    # from wide physical boxes at intermediate stations.
    wide = ((0, 32*S), (0, S), (0, M_UP), (-H_UP, H_UP))
    stations = [box] + [wide]*25
    # R501's independent inlet audit gives outward rational enclosures
    # of the same analytic endpoint bounds used for the published caps.
    upper = {'1': 998351627137, '2': 1000866825936, '3': 999315643440}
    inlet = (980280785882*10**4, upper[word[-4]]*10**4)
    stations[23] = (inlet, *wide[1:])
    stations[25] = (*wide[:2], (T_BEFORE, M_UP),
                    (-H_UP, H_BEFORE))
    return stations


def continue_parent(word, box, c):
    pending = deque([('', initial_stations(word, box), c)])
    leaves, splits = [], []
    sweeps = forward = inverse = 0
    while pending:
        path, stations, c = pending.popleft()
        for _ in range(min(2, 48 - sweeps)):
            reason, margin, nforward, ninverse, c = continuation_sweep(word, stations, c)
            sweeps += 1
            forward += nforward
            inverse += ninverse
            if reason:
                leaves.append([path, reason, margin])
                break
        else:
            r = stations[0][0]
            axis = 'c' if 100*(c[1]-c[0]) > r[1]-r[0] else 'r'
            lo, hi = c if axis == 'c' else r
            if len(path) == 10 or sweeps == 48 or hi-lo < 2:
                leaves.append([path, 'open', stations[0], c])
                continue
            mid = (lo+hi)//2
            splits.append([path, axis, lo, mid, hi])
            for side, interval in zip((axis, axis.upper()), ((lo, mid), (mid, hi)), strict=True):
                child = stations.copy()
                if axis == 'r':
                    child[0] = (interval, *child[0][1:])
                pending.append((path+side, child, interval if axis == 'c' else c))
    return {'sweeps': sweeps, 'forward': forward, 'inverse': inverse,
            'leaves': leaves, 'splits': splits}


# R503 cyclic contractor, reused at the R505 closed intersections.


CYCLIC_CAPS = {'depth': 12, 'passes': 4, 'per_phase': 128}


def ceil_sqrt(n):
    root = isqrt(n)
    return root + (root*root < n)


def invert_w(radial):
    lo, hi = radial
    a = ceil_sqrt((S-lo)*S)
    b = isqrt((S-hi)*S)
    return (S-a)*S//(S+a), up((S-b)*S, S+b)


def p_bounds(ratio):
    lo, hi = ratio
    return lo*lo*S//(S2+lo*lo), up(hi*hi*S, S2+hi*hi)


def square_step(z):
    return z*4*S2, (S+z)**2


def trace_bound(z, ratio, j, g):
    # Trace uses the output angle to express V²=p'Z.
    p0, p1 = p_bounds(ratio)
    j0, j1 = j
    g0, g1 = g
    a0, a1 = j0*j0*S, j1*j1*S
    b0, b1 = g0*g0*p0, g1*g1*p1
    z0 = z[1] if b0 <= a0 else z[0]
    z1 = z[0] if b1 <= a1 else z[1]
    return (a0*S+b0*z0)//(S2*(S+z0)), up(a1*S+b1*z1, S2*(S+z1))


def row_data(row, box, c, e):
    r, _, (t0,t1), (h0,h1) = box
    p0, p1 = p_bounds(r)
    e0, e1 = e
    if row == '3':
        a0 = a1 = S
        b0, b1 = factors = c
        j0, j1 = t0, t1
        g0 = 0 if h0 <= 0 <= h1 else min(abs(h0), abs(h1))
        g1 = max(abs(h0), abs(h1))
        h_products = (j0*h0, j0*h1, j1*h0, j1*h1)
        h_out = min(h_products)//S, up(max(h_products),S)
        n0 = n1 = S
        p0, p1 = p1, p0
    else:
        if row == '1':
            h0, h1 = -h1, -h0
        n0 = S + (e0 if h0 >= 0 else e1)*h0//S
        n1 = S + up((e1 if h1 >= 0 else e0)*h1, S)
        factors = n0*S//(S-e0), up(n1*S, S-e1)
        a0 = (S-e1)*S2//(S2+e1*t1)
        a1 = up((S-e0)*S2, S2+e0*t0)
        b0 = n0*S2//(S2+e1*t1)
        b1 = up(n1*S2, S2+e0*t0)
        j0 = (e0+t0)*S2//(S2+e0*t0)
        j1 = up((e1+t1)*S2, S2+e1*t1)
        g0 = (e0+h0)*S2//(S2+e0*h0)
        g1 = up((e1+h1)*S2, S2+e1*h1)
        assert min(a0,b0,j0,g0) > 0
        h_out = j0*g0//S, up(j1*g1,S)
        if row == '1':
            h_out = -h_out[1], -h_out[0]
        assert a0 <= b0 and a1 <= b1
    gain = (a0*a0*(S-p0)+b0*b0*p0, a1*a1*(S-p1)+b1*b1*p1)
    return gain, factors, (j0,j1), (g0,g1), h_out, (n0,n1)


def score_contract(old):
    box, strict_gap = apply_score(old)
    if strict_gap:
        return old, strict_gap, 'score'
    (r0, r1), (_, w1), (t0, _), _ = box
    # (R-1)^2/(1+R^2) <= 2 - 49(1+t)^2/(25W).
    numerator = 50*S*w1-49*(S+t0)**2
    assert numerator >= 0 and w1 > 0
    delta = ceil_sqrt(up(numerator*(S2+r1*r1),25*S*w1))
    updated = (meet((r0,r1), (S-delta,S+delta)), *box[1:])
    return updated, gap(updated), 'score_angle'


def cyclic_sweep(word, stations, c):
    e0, e1, f0, f1 = parameter_box(*c)
    numerator0 = numerator1 = S
    backwards = []
    for index, row in enumerate(word):
        target = (index+1) % 26
        source, old = stations[index], stations[target]
        gain, factors, j, g, h, (n0,n1) = row_data(row,source,c,(e0,e1))
        numerator0 = numerator0*n0//S
        numerator1 = up(numerator1*n1,S)
        a0, a1 = factors
        r0, r1 = source[0]
        ratio = meet(old[0], (r0*a0//S, up(r1*a1,S)))
        if ratio[0] > ratio[1]:
            return 'forward_ratio', ratio[0]-ratio[1], index+1, 0, c
        w0, w1 = source[1]
        z = meet(invert_w(old[1]), (w0*gain[0]//S3, min(S,up(w1*gain[1],S3))))
        if z[0] > z[1]:
            return 'forward_pinch_radius', z[0]-z[1], index+1, 0, c
        low_n, low_d = square_step(z[0])
        high_n, high_d = square_step(z[1])
        radial = meet(old[1], (low_n//low_d, up(high_n,high_d)))
        stations[target] = (ratio, radial, meet(old[2], trace_bound(z,ratio,j,g)), meet(old[3],h))
        if (margin := gap(stations[target])) > 0:
            return 'forward_state', margin, index+1, 0, c
        backwards.append((gain, factors))

    assert 0 < numerator0 <= numerator1 and 20*numerator1 < 21*S
    if (margin := numerator0*f0//S-S) > 0:
        return 'multiplier_above', margin, 26, 0, c
    if (margin := S-up(numerator1*f1,S)) > 0:
        return 'multiplier_below', margin, 26, 0, c
    f_left = parameter_box(c[0],c[0])[2]
    f_right = parameter_box(c[1],c[1])[3]
    c = (c[0]+2*max(0,numerator0*f_left//S-S),
         c[1]-2*max(0,S-up(numerator1*f_right,S)))
    if c[0] > c[1]:
        return 'retention', c[0]-c[1], 26, 0, c

    for index in range(25,-1,-1):
        gain, factors = backwards[index]
        r0,r1 = stations[(index+1)%26][0]
        z0,z1 = invert_w(stations[(index+1)%26][1])
        source = stations[index]
        ratio = meet(source[0], (r0*S//factors[1], up(r1*S,factors[0])))
        radial = meet(source[1], (z0*S3//gain[1], up(z1*S3,gain[0])))
        stations[index] = (ratio, radial, *source[2:])
        if (margin := gap(stations[index])) > 0:
            return 'backward_state', margin, 26, 26-index, c

    stations[0], margin, reason = score_contract(stations[0])
    if margin > 0:
        return reason, margin, 26, 26, c
    return None, 0, 26, 26, c


def certify_cyclic(word, box, c):
    cap = CYCLIC_CAPS['per_phase']
    pending = deque([('', initial_stations(word, box), c)])
    leaves, splits = [], []
    sweeps = forward = backwards = 0
    while pending:
        branch, stations, c = pending.popleft()
        for _ in range(min(CYCLIC_CAPS['passes'], cap - sweeps)):
            reason, margin, nforward, nbackwards, c = cyclic_sweep(word, stations, c)
            sweeps += 1
            forward += nforward
            backwards += nbackwards
            if reason:
                leaves.append([branch, reason, margin])
                break
        else:
            ratio = stations[0][0]
            axis = 'c' if 200*(c[1]-c[0]) > ratio[1]-ratio[0] else 'r'
            lo, hi = c if axis == 'c' else ratio
            if sweeps == cap or len(branch) == CYCLIC_CAPS['depth'] or hi-lo < 2:
                leaves.append([branch, 'open', stations[0], c])
                continue
            mid = (lo+hi)//2
            splits.append([branch,axis,lo,mid,hi])
            for label, interval in ((axis,(lo,mid)),(axis.upper(),(mid,hi))):
                child = stations.copy()
                if axis == 'r':
                    child[0] = (interval, *child[0][1:])
                pending.append((branch+label,child,interval if axis == 'c' else c))
    return {'sweeps': sweeps, 'forward': forward, 'inverse': backwards,
            'leaves': leaves, 'splits': splits}


def inside(interval, parent):
    return parent[0] <= interval[0] <= interval[1] <= parent[1]


def verify_tree(node, root, retention):
    caps = CYCLIC_CAPS
    leaves = {leaf[0]: leaf[1:] for leaf in node['leaves']}
    splits = {split[0]: split[1:] for split in node['splits']}
    assert len(leaves) == len(node['leaves']) == len(splits)+1
    assert len(splits) == len(node['splits']) and not (leaves.keys() & splits.keys())
    visited, open_boxes, margins = set(), [], {}
    reasons = Counter()

    def visit(branch, ratio, c):
        visited.add(branch)
        assert len(branch) <= caps['depth']
        if branch in leaves:
            reason, *data = leaves[branch]
            reasons[reason] += 1
            if reason == 'open':
                box, kept_c = data
                assert len(box) == 4 and inside(kept_c, c)
                assert all(inside(x,y) for x,y in zip(box,(ratio,*root[1:]),strict=True))
                open_boxes.append((branch, [*box, kept_c]))
            else:
                margin, = data
                assert reason in {'forward_ratio', 'forward_pinch_radius', 'forward_state',
                                  'multiplier_above', 'multiplier_below', 'retention',
                                  'backward_state', 'score', 'score_angle'}
                assert type(margin) is int and margin > 0
                margins[reason] = min(margins.get(reason,margin),margin)
            return
        axis, lo, mid, hi = splits[branch]
        assert len(branch) < caps['depth'] and axis in ('r','c')
        assert lo < mid < hi and mid == (lo+hi)//2
        assert inside((lo,hi),ratio if axis == 'r' else c)
        for label, interval in ((axis,(lo,mid)),(axis.upper(),(mid,hi))):
            visit(branch+label, interval if axis == 'r' else ratio, interval if axis == 'c' else c)

    visit('',root[0],retention)
    assert visited == leaves.keys() | splits.keys()
    calls = node['sweeps']
    assert 1 <= calls <= caps['per_phase']
    assert calls <= node['forward'] <= 26*calls and 0 <= node['inverse'] <= 26*calls
    return open_boxes, reasons, margins


def overlay(open_boxes, inherited):
    """Closed intersections keep both the old lineage and new branch key."""
    for parent, path, box, c in inherited:
        for branch, candidate in open_boxes:
            intersection = [meet(left,right)
                            for left,right in zip([*box,c],candidate,strict=True)]
            if gap(intersection) <= 0:
                yield parent, path, branch, intersection


def validate_word(word):
    assert len(word) == 26 and set(word) == {'1', '2', '3'}
    assert word.count('3') == 9 and word.endswith('132')
    cyclic = word[-1] + word[:-1]
    runs = [(row, sum(1 for _ in run)) for row, run in groupby(cyclic)]
    assert sum(row == '3' for row, _ in runs) == 4
    assert sorted(n for row, n in runs if row != '3') == [1, 1, 1, 1, 1, 12]
    assert sum({a, b} == {'1', '2'} for a, b in zip(cyclic, cyclic[1:] + cyclic[:1], strict=True)) == 2
    flips = sum(runs[i - 1][0] != runs[(i + 1) % len(runs)][0]
                for i, (row, _) in enumerate(runs) if row == '3')
    assert flips in (2, 4)
    for block, tag in ((word, 10), (word.translate(SWAP), 4)):
        state = tag
        for row in block:
            state = TRANSITIONS[state][int(row) - 1]
        assert state == tag


def build_radial_census():
    source = Path(__file__).resolve().with_suffix('.cpp')
    with TemporaryDirectory(prefix='critical-class-4-2-', dir=Path.cwd()) as temp:
        binary = Path(temp) / 'radial'
        run([os.environ.get('CXX', 'g++'), '-std=c++17', '-O3',
             '-Wall', '-Wextra', '-Werror', '-fsanitize=undefined',
             '-fno-sanitize-recover=all', str(source), '-o', str(binary)],
            env={**os.environ, 'TMPDIR': temp}, check=True)
        output = check_output([str(binary)])
    assert sha256(output).hexdigest() == (
        '9558ddd37748be868d2e4748ac0b3d134ad34475bac51ea3b543c8e76c7c1eb2'
    ), 'R500 radial census'
    return json.loads(output)


def record_phase(digest, word, node):
    line = json.dumps([word, node], sort_keys=True, separators=(',', ':'), allow_nan=False)
    digest.update(line.encode() + b'\n')


def phase_hull(boxes):
    return tuple((min(lo for lo, _ in column), max(hi for _, hi in column))
                 for column in zip(*boxes, strict=True))


def replay(radial):
    core_mirror = {4: 10, 10: 4, 9: 14, 14: 9}
    for state, mirrored_state in core_mirror.items():
        for row, mirrored_row in enumerate((1, 0, 2)):
            assert core_mirror[TRANSITIONS[state][row]] == TRANSITIONS[mirrored_state][mirrored_row]

    # The inherited class reduction gives six side streaks and at most three
    # nonsingleton streaks. The marked gap has one row 3 and changes side.
    unsigned = [comb(6, k) * comb(10, k - 1) * comb(5, 2) * comb(7, 2)
                for k in range(1, 4)]
    assert unsigned == [row['tested'] for row in radial['relaxed_by_k']]
    signed_per_layout = comb(3, 1) + comb(3, 3)
    full_class = signed_per_layout * sum(unsigned)
    words = radial['unresolved_canonical_words']
    assert words == sorted(set(words))
    assert radial['signed_residual_k1']['open'] == len(words) == 1694
    assert full_class == 887040

    # From the #3761 finite witness at eta=187100901/10**9 and the uniform
    # ceiling at eta=467799/2500000. See the companion note for the premises.
    band = (enclose(1 - Q(467799, 2500000))[0], enclose(1 - Q(187100901, 10**9))[1])
    assert RETENTION[0] < band[0] <= band[1] < RETENTION[1]
    # In the full parent bracket, the multiplier-prefactor slope bound
    # justifies the outward retention contractions used in every pass.
    assert CMAX < Q(8, 9)
    assert prefactor(CMIN) * (8 - 9*CMIN) / (CMIN * (1 + CMIN)) < Q(10, 21)
    assert (1 + EMAX*H) / (1 - EMAX) < Q(9, 8)
    assert Q(4, 3) * Q(9, 8)**17 < 32

    cover_counts = Counter()
    phase_digests = [sha256() for _ in range(3)]
    overlay_counts, band_counts, clipping_reasons = Counter(), Counter(), Counter()
    strict_rejections, work = Counter(), Counter()
    lineages_before, lineages_in_band = set(), set()
    minima, trees = {}, defaultdict(list)
    for word in words:
        validate_word(word)
        first = certify_word(word)
        record_phase(phase_digests[0], word, first)
        parents = {branch: continue_parent(word, box, c)
                   for branch, reason, *rest in first['leaves']
                   if reason == 'open' for box, c in [rest]}
        if not parents:
            continue
        cover_counts['R501_residual_phases'] += 1
        cover_counts['R501_residual_boxes'] += len(parents)
        record_phase(phase_digests[1], word, parents)
        inherited = [(parent, branch, box, c)
                     for parent, node in parents.items()
                     for branch, reason, *rest in node['leaves']
                     if reason == 'open' for box, c in [rest]]
        if not inherited:
            continue
        cover_counts['R502_residual_phases'] += 1
        cover_counts['R502_residual_boxes'] += len(inherited)
        assert len({(parent, branch) for parent, branch, *_ in inherited}) == len(inherited)

        hull_with_retention = phase_hull([(*box, c) for _, _, box, c in inherited])
        hull, retention = hull_with_retention[:-1], hull_with_retention[-1]
        refined = certify_cyclic(word, hull, retention)
        record_phase(phase_digests[2], word, {
            'inputs': len(inherited), 'hull': [hull, retention], **refined
        })
        verify_tree(refined, hull, retention)
        # Keep the contractor's breadth-first leaf order in the overlay.
        open_boxes = [(branch, [*box, c]) for branch, reason, *rest in refined['leaves']
                      if reason == 'open' for box, c in [rest]]
        for parent, r502_branch, r503_branch, box in overlay(open_boxes, inherited):
            overlay_counts[word] += 1
            lineage = (word, parent, r502_branch)
            lineages_before.add(lineage)
            c = meet(box[-1], band)
            if box[-1][1] < band[0]:
                clipping_reasons['below_closed_band'] += 1
                continue
            if box[-1][0] > band[1]:
                clipping_reasons['above_closed_band'] += 1
                continue

            assert c[0] <= c[1]
            lineages_in_band.add(lineage)
            band_counts[word] += 1
            root = tuple(box[:4])
            node = certify_cyclic(word, root, c)
            leaves, reasons, margins = verify_tree(node, root, c)
            assert not leaves, (word, parent, r502_branch, r503_branch)
            strict_rejections.update(reasons)
            for reason, margin in margins.items():
                minima[reason] = min(minima.get(reason, margin), margin)
            work.update({key: node[key] for key in ('sweeps', 'forward', 'inverse')})
            work['splits'] += len(node['splits'])
            work['maximum_sweeps_per_box'] = max(work['maximum_sweeps_per_box'], node['sweeps'])
            trees[word].append({
                'R502_lineage': [parent, r502_branch], 'R503_branch': r503_branch,
                'R503_box': box, 'band_root': c, 'tree': node,
            })

    # The digests cover every per-phase tree including branch names, intervals,
    # and rejection margins, in ascending phase order.
    digests = {stage: digest.hexdigest()
               for stage, digest in zip(('R501', 'R502', 'R503'), phase_digests, strict=True)}
    assert digests == {
        'R501': 'fefaf3bb276bc509e12887c9a41c29ea44952f23a512ce2071c06ecaef1ddcc4',
        'R502': '08f503f9d32ced0fb37709ad30c325b8ff761f7d834bfd0e5d8b35e6a05cc627',
        'R503': 'b742b1f28f2ccb54350caec9fca67e8a0edd8881f58b9b6c3c595d164d03a943',
    }
    assert cover_counts == {
        'R501_residual_phases': 606, 'R501_residual_boxes': 2912,
        'R502_residual_phases': 509, 'R502_residual_boxes': 34343,
    }
    assert sum(clipping_reasons.values()) + band_counts.total() == overlay_counts.total()
    assert strict_rejections.total() == band_counts.total() + work['splits']
    result = {
        'retention_grid_denominator': S,
        'closed_retention_grid': band,
        'caps': CYCLIC_CAPS,
        'per_orientation': {
            'full_class': full_class,
            'excluded_before_this_replay': full_class - len(overlay_counts),
            'R503_residual_phases': len(overlay_counts),
            'R503_residual_boxes': overlay_counts.total(),
            'R503_residual_R502_lineages': len(lineages_before),
            'clipping_reasons': dict(clipping_reasons),
            'phases_excluded_by_band_clip': len(overlay_counts) - len(band_counts),
            'phases_after_band_clip': len(band_counts),
            'boxes_after_band_clip': band_counts.total(),
            'R502_lineages_after_band_clip': len(lineages_in_band),
            'boxes_after_band_clip_by_phase': dict(band_counts),
            'phases_excluded_by_cyclic_replay': len(trees),
            'excluded_in_closed_band': full_class,
            'open_phases': 0,
            'open_boxes': 0,
        },
        'strict_leaf_rejections_per_orientation': dict(strict_rejections),
        'minimum_strict_margins_in_reason_units': minima,
        'measured_work_canonical_only': dict(work),
        'trees': dict(trees),
    }
    # Compare with the verified R505 ledger, including every clipped lineage,
    # split and strict margin. The experiment emits only a compact summary.
    reference_bytes = json.dumps(result, sort_keys=True, indent=2, allow_nan=False).encode() + b'\n'
    critical_digest = sha256(reference_bytes).hexdigest()
    assert critical_digest == (
        '4908f780f16fc87efa4684cb88428cba002705824e9baf1eac46de1851ca15ae'
    ), f'R505 critical cover digest {critical_digest}'
    del result['trees']
    result.update({
        'period': 26,
        'class': [4, 2],
        'marked_score_threshold': '14/5',
        'phase_tags': {'132': 10, '231': 4},
        'total_excluded_phases': 2 * full_class,
        'boxes_after_band_clip_by_mirror_phase': {
            word.translate(SWAP): count for word, count in band_counts.items()
        },
        'radial_unsigned_profiles_by_nonsingleton_streaks': unsigned,
        'radial_signed_profiles_explicitly_tested': radial['signed_residual_k1']['tested'],
        'radial_residual_phases_per_orientation': len(words),
        'parent_cover_counts_per_orientation': dict(cover_counts),
        'parent_phase_tree_sha256': digests,
        'critical_cover_sha256': critical_digest,
    })
    return result


def main():
    if not __debug__:
        raise SystemExit('Run Python without optimization to enable the certificate checks.')
    assert len(sys.argv) == 1
    print(json.dumps(replay(build_radial_census()), sort_keys=True, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
