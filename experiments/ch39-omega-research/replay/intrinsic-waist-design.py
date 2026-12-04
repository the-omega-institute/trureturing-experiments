#!/usr/bin/env python3
"""Certify bounds on the curvature-calibrated separation of equal-time waist routes."""

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt


SCALE = 1 << 56
UPPER = Fraction("0.02032510")
LOWER = Fraction("0.02032502")


def ceil_div(numerator, denominator):
    return -(-numerator // denominator)


@dataclass(frozen=True, slots=True)
class Interval:
    """Closed interval with endpoints stored as integer multiples of 1/SCALE."""

    low: int
    high: int

    @classmethod
    def cast(cls, value):
        if isinstance(value, cls):
            return value
        scaled = Fraction(value) * SCALE
        return cls(scaled.numerator // scaled.denominator, ceil_div(scaled.numerator, scaled.denominator))

    def __add__(self, other):
        if isinstance(other, Derivative):
            return NotImplemented
        other = self.cast(other)
        return Interval(self.low + other.low, self.high + other.high)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.high, -self.low)

    def __sub__(self, other):
        return self + (-self.cast(other))

    def __rsub__(self, other):
        return self.cast(other) + (-self)

    def __mul__(self, other):
        if isinstance(other, Derivative):
            return NotImplemented
        other = self.cast(other)
        products = tuple(left * right for left in (self.low, self.high) for right in (other.low, other.high))
        return Interval(min(products) // SCALE, ceil_div(max(products), SCALE))

    __rmul__ = __mul__

    def square(self):
        endpoints = self.low**2, self.high**2
        lower = 0 if self.low <= 0 <= self.high else min(endpoints)
        return Interval(lower // SCALE, ceil_div(max(endpoints), SCALE))

    def __truediv__(self, other):
        other = self.cast(other)
        assert other.low > 0
        return self * Interval(SCALE**2 // other.high, ceil_div(SCALE**2, other.low))

    def __rtruediv__(self, other):
        return self.cast(other) / self

    def sqrt(self):
        return Interval(isqrt(max(0, self.low) * SCALE), isqrt(max(0, self.high) * SCALE) + 1)

    def max_abs(self):
        return max(-self.low, self.high)


@dataclass(frozen=True, slots=True)
class Derivative:
    """Interval value and first partial derivatives in c and s."""

    value: Interval
    dc: Interval
    ds: Interval

    @classmethod
    def cast(cls, value):
        if isinstance(value, cls):
            return value
        return cls(Interval.cast(value), Interval(0, 0), Interval(0, 0))

    def __add__(self, other):
        other = self.cast(other)
        return Derivative(self.value + other.value, self.dc + other.dc, self.ds + other.ds)

    __radd__ = __add__

    def __neg__(self):
        return Derivative(-self.value, -self.dc, -self.ds)

    def __sub__(self, other):
        return self + (-self.cast(other))

    def __rsub__(self, other):
        return self.cast(other) + (-self)

    def __mul__(self, other):
        other = self.cast(other)
        return Derivative(
            self.value * other.value,
            self.dc * other.value + self.value * other.dc,
            self.ds * other.value + self.value * other.ds,
        )

    __rmul__ = __mul__

    def square(self):
        return Derivative(self.value.square(), 2 * self.value * self.dc, 2 * self.value * self.ds)

    def __truediv__(self, other):
        other = self.cast(other)
        value = self.value / other.value
        return Derivative(value, (self.dc - value * other.dc) / other.value, (self.ds - value * other.ds) / other.value)

    def __rtruediv__(self, other):
        return self.cast(other) / self

    def sqrt(self):
        root = self.value.sqrt()
        return Derivative(root, self.dc / (2 * root), self.ds / (2 * root))


ONE = Interval.cast(1)
TWO = Interval.cast(2)
HALF = Interval.cast(Fraction(1, 2))
MERIDIAN = ONE / TWO.sqrt()
RADIUS = MERIDIAN - HALF
RATIO = RADIUS / MERIDIAN


def coefficient(c, b):
    squared_sum = 1 + c.square() + b.square()
    return c * b / (8 * squared_sum * squared_sum.sqrt())


def aligned_cap(c, s):
    x = (1 - s.square()).sqrt()
    # Rationalize the two nonnegative differences in the length deficit.
    first = (1 - (1 - RATIO.square()) * s.square()).sqrt() + x
    second = (RATIO.square() + (1 - RATIO.square()) * s.square()).sqrt() + s
    deficit = RATIO.square() * (s.square() / first + c * x.square() / second)
    floor = RATIO.square() / 2
    # Both rationalized denominators are at most two.
    if isinstance(deficit, Derivative):
        value = Interval(max(deficit.value.low, floor.low), deficit.value.high)
        deficit = Derivative(value, deficit.dc, deficit.ds)
    else:
        deficit = Interval(max(deficit.low, floor.low), deficit.high)
    angular_difference = c * x - s
    return RATIO * angular_difference.square() / (2 * deficit) - deficit / (2 * RATIO)


def lengths(c, s, b, aligned):
    x = (1 - s.square()).sqrt()
    first = (MERIDIAN.square() * x.square() + RADIUS.square() * s.square()).sqrt()
    last = c * (MERIDIAN.square() * s.square() + RADIUS.square() * x.square()).sqrt()
    if aligned:
        meridian = MERIDIAN * (x + c * s)
        angular = RADIUS * (b.square() + (c * x - s).square()).sqrt()
    else:
        meridian = MERIDIAN * ((x - c * s).square()).sqrt()
        angular = RADIUS * (b.square() + (c * x + s).square()).sqrt()
    return meridian, angular, first + RADIUS * b + last


def centered_upper(c, s):
    mid_c = (c.low + c.high) // 2
    mid_s = (s.low + s.high) // 2
    zero = Interval(0, 0)
    shape = Derivative(c, ONE, zero)
    angle = Derivative(s, zero, ONE)
    enclosing = coefficient(shape, aligned_cap(shape, angle))
    center_c, center_s = Interval(mid_c, mid_c), Interval(mid_s, mid_s)
    center = coefficient(center_c, aligned_cap(center_c, center_s))
    radius = (
        enclosing.dc.max_abs() * max(mid_c - c.low, c.high - mid_c)
        + enclosing.ds.max_abs() * max(mid_s - s.low, s.high - mid_s)
    )
    return min(enclosing.value.high, center.high + ceil_div(radius, SCALE))


RECTANGLE = tuple(map(Fraction, ("1.605", "1.620", "0.380", "0.394")))


def verify_upper(aligned, bound=UPPER, localize=False):
    bounds = [Interval(ONE.low, TWO.high), Interval(0, ONE.high)]
    if not aligned:
        bounds.append(Interval(HALF.low, TWO.high))
    pending = [tuple(bounds)]
    visited = 0
    target = Interval.cast(bound).low
    c_min, c_max, s_min, s_max = map(Interval.cast, RECTANGLE)
    while pending:
        box = pending.pop()
        c, s = box[:2]
        visited += 1
        if aligned:
            if localize and (
                c_min.high <= c.low <= c.high <= c_max.low
                and s_min.high <= s.low <= s.high <= s_max.low
            ):
                continue
            cap = aligned_cap(c, s)
            if cap.high < HALF.low:
                continue
            stationary = ((1 + c.square()) / 2).sqrt()
            top = min(TWO.high, cap.high)
            optimum = Interval(min(stationary.low, top), min(stationary.high, top))
            if coefficient(c, optimum).high <= target:
                continue
            if cap.low > HALF.low and cap.high < stationary.low and 0 < s.low < s.high < ONE.low:
                if centered_upper(c, s) <= target:
                    continue
        else:
            b = box[2]
            if coefficient(c, b).high <= target:
                continue
            meridian, angular, fold = lengths(c, s, b, aligned=False)
            if meridian.low > angular.high:
                maximum = meridian + angular
            else:
                maximum = (2 * (meridian.square() + angular.square())).sqrt()
            if maximum.high < fold.low:
                continue
        axis = max(range(len(box)), key=lambda i: box[i].high - box[i].low)
        chosen = box[axis]
        midpoint = (chosen.low + chosen.high) // 2
        assert chosen.low < midpoint < chosen.high and visited < 4_000_000
        pending.append(box[:axis] + (Interval(chosen.low, midpoint),) + box[axis + 1:])
        pending.append(box[:axis] + (Interval(midpoint, chosen.high),) + box[axis + 1:])
    return visited


def verify_witness():
    t = Fraction(201, 1000)
    s = Interval.cast(2 * t / (1 + t**2))
    c = Interval.cast(Fraction(8063, 5000))
    b = Interval.cast(Fraction(98583, 100000))
    meridian, angular, fold = lengths(c, s, b, aligned=True)
    shortest = (meridian.square() + angular.square()).sqrt()
    assert meridian.low > angular.high
    assert shortest.high < fold.low <= fold.high < (meridian + angular).low
    assert Fraction(coefficient(c, b).low, SCALE) > LOWER


@dataclass(frozen=True, slots=True)
class Hessian:
    """Enclosures of the value, gradient, and independent Hessian entries."""

    value: Interval
    dc: Interval
    ds: Interval
    dcc: Interval
    dcs: Interval
    dss: Interval

    @classmethod
    def cast(cls, value):
        if isinstance(value, cls):
            return value
        zero = Interval(0, 0)
        return cls(Interval.cast(value), zero, zero, zero, zero, zero)

    def __add__(self, other):
        other = self.cast(other)
        return Hessian(
            self.value + other.value, self.dc + other.dc, self.ds + other.ds,
            self.dcc + other.dcc, self.dcs + other.dcs, self.dss + other.dss,
        )

    __radd__ = __add__

    def __neg__(self):
        return Hessian(-self.value, -self.dc, -self.ds, -self.dcc, -self.dcs, -self.dss)

    def __sub__(self, other):
        return self + (-self.cast(other))

    def __rsub__(self, other):
        return self.cast(other) + (-self)

    def __mul__(self, other):
        other = self.cast(other)
        return Hessian(
            self.value * other.value,
            self.dc * other.value + self.value * other.dc,
            self.ds * other.value + self.value * other.ds,
            self.dcc * other.value + 2 * self.dc * other.dc + self.value * other.dcc,
            self.dcs * other.value + self.dc * other.ds + self.ds * other.dc + self.value * other.dcs,
            self.dss * other.value + 2 * self.ds * other.ds + self.value * other.dss,
        )

    __rmul__ = __mul__

    def compose(self, value, first, second):
        return Hessian(
            value, first * self.dc, first * self.ds,
            first * self.dcc + second * self.dc.square(),
            first * self.dcs + second * self.dc * self.ds,
            first * self.dss + second * self.ds.square(),
        )

    def __truediv__(self, other):
        other = self.cast(other)
        inverse = ONE / other.value
        reciprocal = other.compose(inverse, -inverse.square(), 2 * inverse.square() * inverse)
        return self * reciprocal

    def sqrt(self):
        root = self.value.sqrt()
        return self.compose(root, ONE / (2 * root), -ONE / (4 * root.square() * root))

    def square(self):
        return self.compose(self.value.square(), 2 * self.value, TWO)


def boundary_objective(c, s):
    zero = Interval(0, 0)
    c = Hessian(c, ONE, zero, zero, zero, zero)
    s = Hessian(s, zero, ONE, zero, zero, zero)
    ratio = Hessian.cast(RATIO)
    x = (1 - s.square()).sqrt()
    # The same rationalized aligned length cap, here with second derivatives.
    deficit = ratio.square() * (
        s.square() / ((x.square() + ratio.square() * s.square()).sqrt() + x)
        + c * x.square() / ((s.square() + ratio.square() * x.square()).sqrt() + s)
    )
    cap = ratio * (c * x - s).square() / (2 * deficit) - deficit / (2 * ratio)
    return coefficient(c, cap)


def interval_cover(lower, upper):
    return Interval(Interval.cast(lower).low, Interval.cast(upper).high)


def verify_unique():
    c_min, c_max, s_min, s_max = RECTANGLE
    count = 24
    step_c, step_s = (c_max - c_min) / count, (s_max - s_min) / count
    curvature = Fraction("0.0056")
    for i in range(count):
        for j in range(count):
            c = interval_cover(c_min + i * step_c, c_min + (i + 1) * step_c)
            s = interval_cover(s_min + j * step_s, s_min + (j + 1) * step_s)
            cap = aligned_cap(c, s)
            assert HALF.high < cap.low <= cap.high < TWO.low
            assert cap.high < ((1 + c.square()) / 2).sqrt().low
            objective = boundary_objective(c, s)
            determinant = objective.dcc * objective.dss - objective.dcs.square()
            trace = -objective.dcc - objective.dss
            assert objective.dcc.high < 0 and objective.dss.high < 0 and determinant.low > 0
            # The least eigenvalue of the negative Hessian is at least determinant / trace.
            assert Fraction(determinant.low, trace.high) > curvature

    center_c = Fraction("1.612565231465483")
    center_s = Fraction("0.386359355249521")
    radius = Fraction("0.000000000002")
    assert c_min < center_c - radius < center_c + radius < c_max
    assert s_min < center_s - radius < center_s + radius < s_max
    center = boundary_objective(Interval.cast(center_c), Interval.cast(center_s))
    gradient_bound = Fraction(center.dc.max_abs() + center.ds.max_abs(), SCALE)
    # On the enclosing circle, the strong concavity inequality is strictly below the center.
    assert 2 * gradient_bound < curvature * radius
    # The stationary point also lies within gradient_bound / curvature of the center.
    distance = gradient_bound / curvature
    max_c = interval_cover(center_c - distance, center_c + distance)
    max_s = interval_cover(center_s - distance, center_s + distance)
    assert Interval.cast(Fraction("1.612565231464")).high < max_c.low
    assert max_c.high < Interval.cast(Fraction("1.612565231467")).low
    assert Interval.cast(Fraction("0.386359355248")).high < max_s.low
    assert max_s.high < Interval.cast(Fraction("0.386359355251")).low
    max_b = aligned_cap(max_c, max_s)
    assert Interval.cast(Fraction("0.98579857042")).high < max_b.low
    assert max_b.high < Interval.cast(Fraction("0.98579857045")).low
    lower = Fraction(center.value.low, SCALE)
    upper = Fraction(center.value.high, SCALE) + gradient_bound**2 / (2 * curvature)
    assert Fraction("0.02032509493820270") < lower <= upper < Fraction("0.02032509493820285")
    print("Certified a unique maximizing aligned boundary shape in", count**2, "Hessian cells")


def verify_intrinsic_cap():
    c = interval_cover(Fraction("1.612565231464"), Fraction("1.612565231467"))
    s = interval_cover(Fraction("0.386359355248"), Fraction("0.386359355251"))
    b = aligned_cap(c,s)
    x = (1-s.square()).sqrt()
    a, d = x, c*s
    first, last = s, c*x
    difference = last-first
    angular = (b.square()+difference.square()).sqrt()
    longitude_cubic = (
        difference * (c*c.square()*x*s.square()-s*x.square())/3
        - b.square()*(first.square()+first*last+last.square())/6
    ) / angular
    latitude_cubic = -MERIDIAN*(x*s.square()+s*x.square()*c*c.square())/6
    radius_squared = RADIUS.square()
    meridian_squared = MERIDIAN.square()
    first_leg = (meridian_squared*x.square()+radius_squared*s.square()).sqrt()
    last_leg = (meridian_squared*s.square()+radius_squared*x.square()).sqrt()
    fold_cubic = (
        x.square()*s.square()*(2*radius_squared-RADIUS*MERIDIAN-meridian_squared)
        * (ONE/first_leg + c*c.square()/last_leg)/6
    )
    gaps = []
    for endpoint in (a,d):
        match_cubic = (
            latitude_cubic + RADIUS*longitude_cubic - MERIDIAN*endpoint.square()*angular/2
            + MERIDIAN*RADIUS*endpoint*angular*(angular+a+d)/(2*(MERIDIAN+RADIUS))
        )
        gaps.append(match_cubic-fold_cubic)
    first_gap, last_gap = gaps
    assert Interval.cast(Fraction("-0.179629")).high < first_gap.low
    assert first_gap.high < Interval.cast(Fraction("-0.179627")).low
    assert Interval.cast(Fraction("-0.045054")).high < last_gap.low
    assert last_gap.high < Interval.cast(Fraction("-0.045053")).low
    assert first_gap.high < last_gap.low
    retreat = -last_gap / (RADIUS*(1-b/angular))
    assert Interval.cast(Fraction("0.65338161")).high < retreat.low
    assert retreat.high < Interval.cast(Fraction("0.65338162")).low
    print("Certified two strictly negative intrinsic length gaps and the boundary retreat")
    squared_sum = 1 + b.square() + c.square()
    quartic_sum = 1 + b.square().square() + c.square().square()
    leading = coefficient(c,b)
    intrinsic_loss = retreat*(squared_sum-3*b.square())/(4*b*squared_sum.square())
    quartic = leading*(Interval.cast(Fraction(5,48)) + quartic_sum/(16*squared_sum.square()) + intrinsic_loss)
    assert Interval.cast(Fraction("0.00291316702")).high < quartic.low
    assert quartic.high < Interval.cast(Fraction("0.00291316703")).low
    loss = leading*intrinsic_loss
    assert Interval.cast(Fraction("0.00026691279")).high < loss.low
    assert loss.high < Interval.cast(Fraction("0.00026691281")).low
    print("Certified the quartic normal-readout coefficient and the equal-time contribution")


def verify_latitude_obstruction_example():
    cosine = Interval.cast(Fraction(4, 5))
    sine = Interval.cast(Fraction(3, 5))
    radius = MERIDIAN * cosine - HALF
    effective_radius = radius / cosine
    x = Interval.cast(Fraction(24, 25))
    s = Interval.cast(Fraction(7, 25))
    meridian = MERIDIAN * (x + s)
    angular = effective_radius * (1 + (x - s).square()).sqrt()
    fold = (
        (MERIDIAN.square() * x.square() + effective_radius.square() * s.square()).sqrt()
        + effective_radius
        + (MERIDIAN.square() * s.square() + effective_radius.square() * x.square()).sqrt()
    )
    assert meridian.low > angular.high > 0
    assert (meridian.square() + angular.square()).sqrt().high < fold.low
    margin = meridian + angular - fold
    assert Interval.cast(Fraction("0.00168")).high < margin.low
    assert margin.high < Interval.cast(Fraction("0.00169")).low
    latitude_bias = sine / (2 * (MERIDIAN / radius + ONE / cosine))
    assert latitude_bias.low > 0
    print("Certified a strict tangent bracket at nonzero latitude and a nonzero latitude obstruction")


def quartic_loss(c, s):
    b = aligned_cap(c, s)
    h, R = Derivative.cast(MERIDIAN), Derivative.cast(RADIUS)
    x = (1 - s.square()).sqrt()
    a, d = x, c * s
    A, B = s, c * x
    k = (b.square() + (B - A).square()).sqrt()
    longitude = (
        (B - A) * (c * c.square() * x * s.square() - s * x.square()) / 3
        - b.square() * (A.square() + A * B + B.square()) / 6
    ) / k
    latitude = -h * (x * s.square() + s * x.square() * c * c.square()) / 6
    first = (h.square() * x.square() + R.square() * s.square()).sqrt()
    last = (h.square() * s.square() + R.square() * x.square()).sqrt()
    fold = (
        x.square() * s.square() * (2 * R.square() - R * h - h.square())
        * (1 / first + c * c.square() / last) / 6
    )
    largest = latitude + R * longitude - h * d.square() * k / 2 + h * R * d * k * (k + a + d) / (2 * (h + R))
    retreat = (fold - largest) / (R * (1 - b / k))
    squared_sum = 1 + b.square() + c.square()
    quartic_sum = 1 + b.square().square() + c.square().square()
    term = Derivative.cast(Fraction(5, 48)) + quartic_sum / (16 * squared_sum.square())
    term += retreat * (squared_sum - 3 * b.square()) / (4 * b * squared_sum.square())
    return coefficient(c, b) * term


def verify_maximizer_shift():
    zero = Interval(0, 0)
    c = interval_cover(Fraction("1.612565231464"), Fraction("1.612565231467"))
    s = interval_cover(Fraction("0.386359355248"), Fraction("0.386359355251"))
    first = quartic_loss(Derivative(c, ONE, zero), Derivative(s, zero, ONE))
    hessian = boundary_objective(c, s)
    determinant = hessian.dcc * hessian.dss - hessian.dcs.square()
    dc = (hessian.dss * first.dc - hessian.dcs * first.ds) / determinant
    ds = (hessian.dcc * first.ds - hessian.dcs * first.dc) / determinant
    bound_c = interval_cover(Fraction("0.0107754515"), Fraction("0.0107754520"))
    bound_s = interval_cover(Fraction("-0.0179171483"), Fraction("-0.0179171479"))
    assert bound_c.low < dc.low <= dc.high < bound_c.high
    assert bound_s.low < ds.low <= ds.high < bound_s.high
    improvement = -(first.dc * dc + first.ds * ds) / 2
    improvement_bound = interval_cover(Fraction("0.0000235"), Fraction("0.0000237"))
    assert improvement_bound.low < improvement.low <= improvement.high < improvement_bound.high
    print("Certified the displacement of the maximizing tilt at finite Cayley scale.")


def main():
    # If c>=2 or b is outside [1/2,2], maximize over the third leg directly.
    outside = Interval.cast(Fraction(2, 5)) / (12 * Interval.cast(3).sqrt())
    assert outside.high < Interval.cast(LOWER).low
    verify_witness()
    print("Aligned meridian signs:", verify_upper(aligned=True), "cells")
    print("Opposite meridian signs:", verify_upper(aligned=False), "cells")
    print(f"Verified strict coefficient bounds {float(LOWER):.8f} and {float(UPPER):.8f}")
    aligned_cells = verify_upper(aligned=True, bound=LOWER, localize=True)
    opposite_cells = verify_upper(aligned=False, bound=LOWER)
    print("Maximum localization:", aligned_cells, "aligned cells and", opposite_cells, "opposite cells")
    verify_unique()
    verify_intrinsic_cap()
    verify_latitude_obstruction_example()
    verify_maximizer_shift()


if __name__ == "__main__":
    main()
