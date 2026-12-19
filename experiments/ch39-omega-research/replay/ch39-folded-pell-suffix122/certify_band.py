"""Prove the upper-side extension for every PSD suffix-entry chart."""
from fractions import Fraction
from math import isqrt

SCALE = 10**15


def floor_ratio(a, b):
    return a * SCALE // b


def ceil_ratio(a, b):
    return -((-a * SCALE) // b)


class Interval:
    """Closed interval whose integer endpoints have denominator SCALE."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo = lo
        self.hi = hi

    @classmethod
    def rational(cls, num, den=1):
        return cls(floor_ratio(num, den), ceil_ratio(num, den))

    def __add__(a, b):
        return Interval(a.lo + b.lo, a.hi + b.hi)

    def __neg__(a):
        return Interval(-a.hi, -a.lo)

    def __sub__(a, b):
        return a + (-b)

    def __mul__(a, b):
        if a.lo >= 0 and b.lo >= 0:
            products = a.lo * b.lo, a.hi * b.hi
        else:
            products = a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi
        return Interval(min(products) // SCALE, -(-max(products) // SCALE))

    def __truediv__(a, b):
        assert b.lo > 0
        reciprocal = Interval(floor_ratio(SCALE, b.hi), ceil_ratio(SCALE, b.lo))
        return a * reciprocal

    def square(a):
        lower = 0 if a.lo <= 0 <= a.hi else min(a.lo**2, a.hi**2)
        return Interval(lower // SCALE, -(-max(a.lo**2, a.hi**2) // SCALE))

    def ends(a):
        return (Interval(a.lo, a.lo), Interval(a.hi, a.hi))


ONE = Interval.rational(1)
TWO = Interval.rational(2)
THRESHOLD = Interval.rational(2799, 1000).square()
M = Interval.rational(3, 200).hi


def phi_exact_endpoint(e, x):
    num = (e + x) * SCALE
    den = SCALE**2 + e * x
    assert den > 0
    return floor_ratio(num, den), ceil_ratio(num, den)


def phi(e, x):
    assert 0 < e.lo <= e.hi < SCALE and -SCALE < x.lo <= x.hi < SCALE
    return Interval(phi_exact_endpoint(e.lo, x.lo)[0], phi_exact_endpoint(e.hi, x.hi)[1])


def blend(a, b, x):
    """Enclose (1-x)*a+x*b by endpoint evaluations."""
    assert 0 <= x.lo <= x.hi <= SCALE
    def value(a_end, b_end, x_end):
        return (SCALE - x_end) * a_end + x_end * b_end
    lower = min(value(a.lo, b.lo, x.lo), value(a.lo, b.lo, x.hi))
    upper = max(value(a.hi, b.hi, x.lo), value(a.hi, b.hi, x.hi))
    return Interval(lower // SCALE, -(-upper // SCALE))


def pinched(e, radius_sq, share, t, aligned_h):
    atten = (ONE - e).square()
    retained = (ONE + e * aligned_h).square()
    den = (ONE + e * t).square()
    pinched_r = radius_sq * blend(atten, retained, share) / den
    # Only physical states in the box are relevant. PSD bounds their pinched radius.
    pinched_r = Interval(pinched_r.lo, min(SCALE, pinched_r.hi))
    relative = retained / atten

    # The share x*b/(1-x+x*b) increases in x and b.
    def share_endpoint(x, b):
        num = x * b
        den = (SCALE - x) * SCALE + num
        return floor_ratio(num, den), ceil_ratio(num, den)

    pinched_share = Interval(share_endpoint(share.lo, relative.lo)[0],
                             share_endpoint(share.hi, relative.hi)[1])
    return pinched_r, pinched_share, phi(e, t), phi(e, aligned_h)


def beat(e, r, share, t, h, sign):
    r, share, j, g = pinched(e, r, share, t, h if sign == 1 else -h)
    # On r in [0,1], both r/(1+r) and 4r/(1+r)^2 increase.
    mix = Interval(floor_ratio(r.lo, SCALE + r.lo), ceil_ratio(r.hi, SCALE + r.hi))
    r = Interval(floor_ratio(4 * r.lo * SCALE, (SCALE + r.lo)**2),
                 ceil_ratio(4 * r.hi * SCALE, (SCALE + r.hi)**2))
    t = blend(j.square(), g.square() * share, mix)
    return r, share, t, j * g if sign == 1 else -(j * g)


def bell_below(box):
    e, r, share, t, h = box
    # PSD at entry t >= |h|*v with v^2 = r*share. Use it to tighten t.
    v_min = isqrt(r.lo * share.lo)
    h_min = 0 if h.lo <= 0 <= h.hi else min(abs(h.lo), abs(h.hi))
    t_floor = max(t.lo, v_min * h_min // SCALE)
    if t_floor > t.hi:
        return True
    t = Interval(t_floor, t.hi)
    r, share, t, h = beat(e, r, share, t, h, 1)
    r, share, t, h = beat(e, r, share, t, h, -1)
    r, share, j, g = pinched(e, r, share, t, -h)

    # Score^2 = 16*C*r/(A+b*r)^2. Maximize in r analytically with
    # independent lower endpoints for A and b and an upper endpoint for C.
    closest = min(max(SCALE // 2, share.lo), share.hi)
    root = isqrt(closest * (SCALE - closest))
    if root**2 < closest * (SCALE - closest):
        root += 1
    C = SCALE + 2 * root
    A = (ONE + j.square()).lo
    b = (ONE + g.square() * share).lo
    if r.hi * b < A * SCALE:
        radius = r.hi
    elif r.lo * b > A * SCALE:
        radius = r.lo
    else:
        return 4 * C * SCALE**2 < THRESHOLD.lo * A * b
    return 16 * C * radius * SCALE**3 < THRESHOLD.lo * (A * SCALE + b * radius)**2


def certify():
    c_low = Fraction(163, 200)
    c_high = Fraction(20479, 25000)
    e_low = (1 - c_high) / (1 + c_high)
    e_high = (1 - c_low) / (1 + c_low)
    e = Interval(floor_ratio(e_low.numerator, e_low.denominator),
                 ceil_ratio(e_high.numerator, e_high.denominator))
    p = phi(e, Interval(M, M)).square()
    assert 0 < p.hi < M < e.lo
    # The first square has t1 >= e^2/2 by PSD of its pinched plus block.
    e0, E = e.ends()
    p_upper = Interval(p.hi, p.hi)
    s_lower = phi(e0, e0.square() / TWO) * phi(e0, -p_upper)
    s_upper = phi(E, p_upper) * phi(E, -(e0 * phi(e0, Interval(-M, -M))))
    assert Interval.rational(89, 10000).hi < s_lower.lo <= s_upper.hi
    assert s_upper.hi < Interval.rational(23, 2000).lo
    h3_upper = (phi(E, p_upper) * phi(E, Interval(s_upper.hi, s_upper.hi))).hi
    assert h3_upper < Interval.rational(7, 500).lo
    # U(c,M)<Q2 since phi_e(-mL)<phi_e(P^2), strictly.
    assert phi(e, Interval(-M, -M)).lo > 0

    units = Interval(0, SCALE)
    stack = [(0, (e, units, units, Interval(0, M), Interval(-M, M)))]
    boxes = 0
    deepest = 0
    # Branching priorities affect runtime only. The identity of the two
    # closed halves in each split is exact.
    weights = (10, 1, 2, 2, 2)
    while stack:
        depth, box = stack.pop()
        boxes += 1
        deepest = max(deepest, depth)
        if bell_below(box):
            continue
        assert depth < 85 and boxes < 5_000_000, (depth, boxes, [(x.lo, x.hi) for x in box])
        axis = max(range(len(box)), key=lambda i: (box[i].hi - box[i].lo) * weights[i])
        current = box[axis]
        mid = (current.lo + current.hi) // 2
        assert current.lo < mid < current.hi
        for half in (Interval(mid, current.hi), Interval(current.lo, mid)):
            stack.append((depth + 1, box[:axis] + (half,) + box[axis + 1:]))
    print(f"Common exact certificate: [{c_low}, {c_high}], boxes={boxes}, max depth={deepest}")
    print(f"Enclosed signed interval: [{s_lower.lo}/{SCALE}, {s_upper.hi}/{SCALE}]")
    print(f"Terminal |h3| upper bound: {h3_upper}/{SCALE}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    certify()
