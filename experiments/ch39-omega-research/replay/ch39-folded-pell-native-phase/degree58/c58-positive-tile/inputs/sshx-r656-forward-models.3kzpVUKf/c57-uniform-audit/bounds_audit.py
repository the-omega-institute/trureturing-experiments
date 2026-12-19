"""Exact numerical margins for the complex majorants and real transfer proof."""
from fractions import Fraction as Q
from math import isqrt

from rank_audit import DEPTH, ETA, R

EPS = Q(1, 2**12)
BOX = Q(1, 2**19)
TEST = Q(1, 2**29)


class Interval:
    """Closed intervals with all results rounded out to a fixed dyadic grid."""
    grid = 2**64

    def __init__(self, lo, hi=None):
        self.lo = Q((lo * self.grid) // 1, self.grid)
        self.hi = Q(-((-lo if hi is None else -hi) * self.grid // 1), self.grid)
        assert self.lo <= self.hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __mul__(self, other):
        corner = tuple(a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi))
        return Interval(min(corner), max(corner))

    def reciprocal(self):
        assert self.lo * self.hi > 0
        return Interval(1 / self.hi, 1 / self.lo)

    def sqrt(self):
        assert self.lo > 0
        ticks = [isqrt(end * self.grid**2 // 1) for end in (self.lo, self.hi)]
        return Interval(Q(ticks[0], self.grid), Q(ticks[1] + 1, self.grid))

    def magnitude(self):
        return max(abs(self.lo), abs(self.hi))


class Dual:
    def __init__(self, value, axis=None, gradients=None):
        self.value = value if isinstance(value, Interval) else Interval(value)
        self.gradients = (tuple(Interval(int(i == axis)) for i in range(4))
                          if gradients is None else tuple(gradients))

    def __neg__(self):
        return Dual(-self.value, gradients=(-item for item in self.gradients))

    def __add__(self, other):
        if not isinstance(other, Dual):
            other = Dual(other)
        return Dual(self.value + other.value,
                    gradients=(a + b for a, b in zip(self.gradients, other.gradients, strict=True)))

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if not isinstance(other, Dual):
            other = Dual(other)
        return Dual(self.value * other.value, gradients=(
            a * other.value + b * self.value for a, b in zip(self.gradients, other.gradients, strict=True)
        ))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, Dual):
            other = Dual(other)
        inverse = other.value.reciprocal()
        quotient = self.value * inverse
        return Dual(quotient, gradients=((a + -(quotient * b)) * inverse
                                         for a, b in zip(self.gradients, other.gradients, strict=True)))

    def sqrt(self):
        root = self.value.sqrt()
        slope = (Interval(2) * root).reciprocal()
        return Dual(root, gradients=(a * slope for a in self.gradients))


def real_derivatives():
    eta = Dual(Interval(0, BOX))
    b, q, t, z = (Dual(Interval(-EPS, EPS), axis=i) for i in range(4))
    radius = 1 - eta * (2 * b + q)
    chart_normalizer = (1 + z * z).sqrt()
    u, v = radius * (1 - z) / chart_normalizer, radius * (1 + z) / chart_normalizer
    p = 1 - eta * q
    rounded = []
    for row in range(3):
        if row == 2:
            dp, du, dv, dt = Dual(0), Dual(0), -v, -eta * t
        else:
            sign = (-1)**row
            dp, du, dv = Q(1, 2) - p, -u, (sign * eta * t - v) / 2
            dt = -sign * dv
        delta = du * (u + eta * du / 2) + dv * (v + eta * dv / 2)
        pinched_radius = (radius * radius + eta * delta).sqrt()
        b1 = b + (dp - delta / (pinched_radius + radius)) / 2
        q1, t1, p1 = q - dp, t + dt, p + eta * dp
        trace = (p1 * p1 + pinched_radius * pinched_radius
                 + eta * eta * (q1 * q1 + t1 * t1 / 2)) / 2
        mass = (b1 * b1 / trace, (q1 * q1 + t1 * t1 / 2) / (2 * trace), q1 * t1 / trace)
        phase = ((1 - z) * dv - (1 + z) * du) / (u + v + eta * (du + dv))
        bmass = [[item.magnitude() for item in column.gradients] for column in mass]
        bphase = [item.magnitude() for item in phase.gradients]
        caps = (max(sum(items[:3]) for items in bmass), max(items[3] for items in bmass),
                sum(bphase[:3]), bphase[3])
        rounded.append(tuple(Q(-(-cap * 1000 // 1), 1000) for cap in caps))
    assert all(all(x < y for x, y in zip(result, (2, 1, 1, 2), strict=True)) for result in rounded)
    return rounded


def interval_bounds(polynomial):
    # Complex box for one row and the smaller box used by Cauchy's estimate.
    h, z = Q(1, 10000), Q(1, 4)
    axis, dp, dt, delta = Q(13, 10), Q(51, 100), Q(7, 10), Q(17, 5)
    assert ((1 + 3*h) * (1 + z) / axis)**2 < 1 - z*z
    assert (1 + 2*h)/2 < dp and max(h, (axis + h)/2) < dt
    assert (2 + h) * axis**2 < delta
    radius_error = (2 + 3*h) * 3*h + h * delta
    assert radius_error < Q(1, 1000) and 2 - 3*h - radius_error > Q(199, 100)
    p_error = h * (1 + dp)
    trace_error = (2*p_error + 2*p_error**2 + radius_error + (h * (1 + dt))**2/2) / 2
    assert trace_error < Q(1, 1000)
    denom = Q(19, 10)
    assert (2*(1 - 3*h)/(denom + 2*h*axis))**2 > 1 + z*z
    cut_b, cut_q, cut_t = 1 + (dp + delta/Q(199, 100))/2, 1 + dp, 1 + dt
    assert max(cut_b**2, cut_q**2 / 2 + cut_t**2 / 4, cut_q * cut_t) < 5 * (1 - trace_error)
    assert 2 * (1 + z) * axis < 2 * denom
    for bound, margin, cap in ((5, Q(1, 2), 30), (5, Q(1, 8), 40),
                               (2, Q(1, 2), 12), (2, Q(1, 8), 16)):
        assert Q(bound) / margin <= cap
    drift = 2 * DEPTH * R
    assert R < h and 5 * R < Q(1, 2)
    assert Q(3, 32) + drift < Q(1, 8) and drift < Q(1, 32)
    assert Q(15, 16)**2 < 1 - Q(1, 16)**2 and Q(15, 16) * 16 == 15
    critical_z = Q(1, 32)
    assert Q(1, 64)**2 * (1 + critical_z**2)**3 < critical_z**2
    assert Q(3, 4)**2 * (1 + critical_z**2)**5 < (1 - 2 * critical_z**2)**2
    assert (16*R**2)/critical_z < Q(1, 64)
    assert (32*R**2)/critical_z**2 < Q(1, 4)
    assert 1 + Q(16, 15) + 16*R**2 < 3
    assert 47 * R < 1 and 30 + 480 * R / (1 - 47 * R) < 31
    assert 31 * R < Q(1, 2) and 0 < ETA < TEST < BOX < R/2

    # Uniform real mass invariant, floor checks and phase absorption at depth 56.
    mass_denom = Q(189, 200)
    assert (1 - BOX) * (1 - 2*BOX**2) > mass_denom
    assert (1 + 2*BOX)**2 < 2 * mass_denom**2
    assert mass_denom > BOX + 2*BOX**2
    assert Q(1, 2) < Q(5, 7)**2 and Q(5, 7) + 2*BOX**2 < Q(4, 5)
    assert Q(3, 4)/(1 - (DEPTH - 1)*BOX) < Q(6, 7)
    assert Q(13**2, 170) < Q(999, 1000)**2
    assert EPS < 1 and EPS**2 / 64 == Q(1, 2**30)
    floor_norm = sum(abs(c) * TEST**i for i, c in enumerate(polynomial))
    assert floor_norm < Q(1, 2**30) < min(Q(1, 5), Q(1, 1000))
    assert EPS/2 + DEPTH * BOX < EPS and 3 * BOX < EPS < critical_z
    assert 2 * DEPTH * BOX < Q(1, 2) and 2 + 2 * DEPTH * BOX < 3 and 3 * BOX < 1
    return dict(complex_radius=R, depth56_drift=drift, real_box_eta=BOX, real_z_and_J_radius=EPS,
                real_derivative_caps=(2, 1, 1, 2), real_derivative_enclosures=real_derivatives(),
                polynomial_test_eta=TEST, polynomial_absolute_sum_at_test_eta=floor_norm,
                floors=dict(incompatible=Q(1, 5), short=Q(1, 1000), distant=Q(1, 2**30)),
                short_word_ratio_upper=Q(3, 4)/(1 - (DEPTH - 1)*BOX),
                physical_transfer=9 * 3**DEPTH, Taylor_tail=6 * R**(-58))
