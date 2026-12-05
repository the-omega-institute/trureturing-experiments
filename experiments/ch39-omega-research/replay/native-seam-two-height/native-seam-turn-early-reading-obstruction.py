"""Verify an exact two-query collision for first remaining times in [.3343, .46918]."""

from fractions import Fraction

from flint import arb, ctx


def exact(value):
    if isinstance(value, Fraction):
        return arb(value.numerator) / value.denominator
    return arb(value)


def polynomial(x):
    return 2*x**3 + x*x + 2*x - 1


def check():
    ctx.prec = 220
    low, high = Fraction(376, 1000), Fraction(377, 1000)
    assert polynomial(low) < 0 < polynomial(high)
    for _ in range(180):
        midpoint = (low + high) / 2
        if polynomial(midpoint) < 0:
            low = midpoint
        else:
            high = midpoint
    u = exact(low).union(exact(high))
    alpha, beta = u.acos(), (arb(1)/2 - u).acos()
    short = alpha + beta
    long = short + alpha
    front_center = (-6*u*u - 5*u + 3) / 8
    shallow_center = -(6*u*u + u + 2) / 11
    shallow_square = (34 - 30*u*u - 16*u) / 121
    shallow_amplitude = shallow_square.sqrt()
    shallow_sine = (shallow_square - shallow_center**2).sqrt()
    tail_center = (2*u*u + u) / 4
    tail_square = (4*u*u + 4*u + 1) / 16
    tail_amplitude = tail_square.sqrt()
    tail_sine = (tail_square - tail_center**2).sqrt()
    depth = tail_amplitude - tail_center

    def shallow_tail(angle):
        return shallow_center*(1 - (2*angle).cos()) - shallow_sine*(2*angle).sin()

    def long_tail(angle):
        return tail_center*(1 - (2*angle).cos()) - tail_sine*(2*angle).sin()

    def front(angle):
        return front_center + (1-front_center)*(2*angle).cos()

    def shallow_inverse(height):
        return ((-shallow_center/shallow_amplitude).asin()
                - ((height-shallow_center)/shallow_amplitude).asin()) / 2

    def tail_match(angle):
        return (alpha - ((tail_center-shallow_tail(angle))/tail_amplitude).acos()) / 2

    ratio, duration, report = arb(159)/25, arb(21)/25, -arb(789)/2000
    first_shallow = shallow_inverse(report)
    first_front = short - ((report-front_center)/(1-front_center)).acos()/2
    first_long = alpha + first_shallow
    assert 0 < first_shallow < beta < first_front < short
    assert (shallow_tail(first_shallow) - report).contains(0)
    assert (front(short-first_front) - report).contains(0)

    equal_slope_height = ((tail_square-shallow_square+shallow_center**2-tail_center**2)
                          / (2*(shallow_center-tail_center)))
    equal_slope_angle = shallow_inverse(equal_slope_height)
    maximum_lag = equal_slope_angle - tail_match(equal_slope_angle)
    last_shallow = shallow_inverse(-depth)
    assert shallow_center < -depth < equal_slope_height < 0 < tail_center
    assert 0 < equal_slope_angle < last_shallow and maximum_lag > 0
    assert tail_sine/shallow_sine < ratio
    middle_start, middle_end = Fraction(2, 25), Fraction(111, 500)
    small = exact(middle_start)
    tail_at_small = tail_match(small)
    assert small < last_shallow and small < alpha/2
    assert tail_at_small < ratio*small
    assert exact(middle_end) > alpha/(ratio-1)

    short_legs = ((arb(0), beta, shallow_tail),
                  (beta, short, lambda angle: front(short-angle)))
    long_legs = ((arb(0), alpha, long_tail),
                 (alpha, short, lambda angle: shallow_tail(angle-alpha)),
                 (short, long, lambda angle: front(long-angle)))
    short_positions = (first_shallow, first_front)
    visited = 0
    worst = arb(1)

    def attainable(first_position, legs, first_lo, first_hi, second_lo, second_hi):
        lower = max(second_hi.upper(), (first_position - ratio*(first_lo-second_hi)).upper())
        upper = min((ratio*second_lo).lower(), (first_position - (first_hi-second_lo)).lower())
        if lower >= upper:
            return None
        values = []
        for start, end, height in legs:
            left = max(lower, start.upper())
            right = min(upper, end.lower())
            if left <= right:
                values.extend(height(left + (right-left)*index/4) for index in range(5))
        if values:
            return min(value.upper() for value in values), max(value.lower() for value in values)
        return None

    def cover_middle(first_lo, first_hi, left, right, depth=0):
        nonlocal visited, worst
        second_lo, second_hi = exact(left), exact(right)
        long_range = attainable(first_long, long_legs, first_lo, first_hi, second_lo, second_hi)
        if long_range is not None:
            for position in short_positions:
                short_range = attainable(position, short_legs, first_lo, first_hi, second_lo, second_hi)
                if short_range is None:
                    continue
                lower = max(short_range[0], long_range[0])
                upper = min(short_range[1], long_range[1])
                if lower < upper:
                    visited += 1
                    worst = min(worst, (upper-lower).lower())
                    return
        assert depth < 25, (left, right)
        midpoint = (left+right)/2
        cover_middle(first_lo, first_hi, left, midpoint, depth+1)
        cover_middle(first_lo, first_hi, midpoint, right, depth+1)

    boundaries = [
        Fraction(value, 10000)
        for value in (3343, 3346, 3350, 3355, 3360, 3380, 3400, 3500,
                      3700, 3900, 4100, 4400, 4600)
    ] + [Fraction(23459, 50000)]
    for left, right in zip(boundaries, boundaries[1:]):
        first_lo, first_hi = exact(left), exact(right)
        first_interval = first_lo.union(first_hi)
        for length, angle in ((short, first_shallow), (short, first_front), (long, first_long)):
            assert first_interval < angle < ratio*first_interval
            assert duration-first_interval < length-angle < ratio*(duration-first_interval)
        # The tail map matches equal heights through the low second-time interval.
        assert first_long-ratio*first_lo+(ratio-1)*small < 0
        assert maximum_lag < first_shallow-first_hi
        assert max(small, tail_at_small) < first_long-first_hi
        # Identical prefix angles match heights from the high cutoff through the first reading.
        assert first_shallow > first_hi and first_long < ratio*first_lo
        cover_middle(first_lo, first_hi, middle_start, middle_end)
    print(f"PASS through all first times [{boundaries[0]}, {boundaries[-1]}] at duration 21/25 and ratio 159/25.")
    print(f"Report -789/2000. {visited} middle rectangles with strict inner overlap at least {worst}.")


if __name__ == "__main__":
    check()
