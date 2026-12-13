"""Exact 10**16-grid enclosures from the landed Pell map and R507 cyclic contractor."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt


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


def return_box(word, initial, c_bounds, margins):
    c0, c1 = c_bounds
    e0, e1, mult0, mult1 = parameter_box(c0, c1)
    box = initial
    for index, row in enumerate(word):
        if index == 25:
            r, w, (t0, t1), (h0, h1) = box
            if t1 < T_BEFORE or h0 > H_BEFORE:
                return None, 'terminal_input'
            box = (r, w, (max(t0, T_BEFORE), t1), (h0, min(h1, H_BEFORE)))
        box, n0, n1 = advance(row, box, c0, c1, e0, e1)
        mult0, mult1 = mult0*n0 // S, up(mult1*n1, S)

    if mult1 < S:
        margins['multiplier_below_minimum_grid_gap'] = min(
            margins.get('multiplier_below_minimum_grid_gap', S), S-mult1)
        return None, 'multiplier_below'
    if mult0 > S:
        margins['multiplier_above_minimum_grid_gap'] = min(
            margins.get('multiplier_above_minimum_grid_gap', S), mult0-S)
        return None, 'multiplier_above'
    overlap = tuple((max(a, c), min(b, d))
                    for (a, b), (c, d) in zip(initial, box, strict=True))
    if any(lo > hi for lo, hi in overlap):
        return None, 'disjoint_return_box'
    (r0, r1), (_, w1), (t0, _), _ = overlap
    r_best = min(max(S, r0), r1)
    lhs = 25*w1*(S+r_best)**2*S
    rhs = 49*(S+t0)**2*(S2+r_best*r_best)
    if lhs < rhs:
        return None, 'score'
    return overlap, None


def check_point_enclosures():
    for c in (CMIN, (CMIN+CMAX)/2, CMAX):
        c0, c1 = enclose(c)
        e = e_of(c)
        e0, e1, _, _ = parameter_box(c0, c1)
        for u, v, t, d in ((Q(7,10), Q(7,10), Q(1,100), Q(1,200)),
                           (Q(4,5), Q(3,5), Q(1,10000), Q(-1,20000)),
                           (Q(2,5), Q(4,5), Q(1,100), Q(0))):
            initial = tuple(map(enclose, (v/u, u*u+v*v, t, d/v)))
            for row, sign in (('1', -1), ('2', 1), ('3', 0)):
                if sign:
                    denominator = 1+e*t
                    a = (1-e)*u/denominator
                    b = (v+sign*e*d)/denominator
                    j = (e+t)/denominator
                    k = (d+sign*e*v)/denominator
                else:
                    a, b, j, k = u, c*v, t, c*d
                z = a*a+b*b
                expected = (b/a, 4*z/(1+z)**2, (j*j+k*k)/(1+z), j*k/b)
                actual, n0, n1 = advance(row, initial, c0, c1, e0, e1)
                assert all(Q(lo, S) <= x <= Q(hi, S)
                           for x, (lo, hi) in zip(expected, actual, strict=True))
                assert Q(n0, S) <= 1+sign*e*d/v <= Q(n1, S)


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
