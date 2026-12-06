"""Certify exact first-height collisions at duration 21/25 and speed ratio 159/25."""

from fractions import Fraction

from flint import arb, ctx


def cubic(value):
    return 2*value**3 + value**2 + 2*value - 1


def check():
    ctx.prec = 220
    low, high = Fraction(376, 1000), Fraction(377, 1000)
    assert cubic(low) < 0 < cubic(high)
    for _ in range(180):
        middle = (low + high)/2
        if cubic(middle) < 0:
            low = middle
        else:
            high = middle
    slope = arb(str(low)).union(arb(str(high)))
    alpha, beta = slope.acos(), (arb(1)/2 - slope).acos()
    short = alpha + beta
    long = short + alpha

    front_center = (-6*slope**2 - 5*slope + 3)/8
    shallow_center = -(6*slope**2 + slope + 2)/11
    shallow_square = (34 - 30*slope**2 - 16*slope)/121
    shallow_amplitude = shallow_square.sqrt()
    shallow_sine = (shallow_square - shallow_center**2).sqrt()
    tail_center = (2*slope**2 + slope)/4
    tail_square = (4*slope**2 + 4*slope + 1)/16
    tail_amplitude = tail_square.sqrt()
    tail_sine = (tail_square - tail_center**2).sqrt()
    depth = tail_amplitude - tail_center

    def shallow_tail(angle):
        return shallow_center*(1 - (2*angle).cos()) - shallow_sine*(2*angle).sin()

    def long_tail(angle):
        return tail_center*(1 - (2*angle).cos()) - tail_sine*(2*angle).sin()

    def front(back_angle):
        return front_center + (1-front_center)*(2*back_angle).cos()

    def shallow_inverse(height):
        return ((-shallow_center/shallow_amplitude).asin()
                - ((height-shallow_center)/shallow_amplitude).asin())/2

    def tail_match(angle):
        return (alpha - ((tail_center-shallow_tail(angle))/tail_amplitude).acos())/2

    ratio, duration = arb(159)/25, arb(21)/25
    low_second_time, high_second_time = Fraction(1, 50), Fraction(111, 500)
    small = arb(str(low_second_time))
    prefix_start = alpha/(ratio-1)
    assert small < prefix_start < arb(str(high_second_time)) < arb(".3313")
    assert long/ratio < duration < short

    # The old trough report covers through .33133, overlapping the new interval.
    trough = alpha/2
    shallow_at_trough = shallow_inverse(-depth)
    equal_slope_height = ((tail_square-shallow_square+shallow_center**2-tail_center**2)
                          / (2*(shallow_center-tail_center)))
    equal_slope_angle = shallow_inverse(equal_slope_height)
    maximum_lag = equal_slope_angle - tail_match(equal_slope_angle)
    assert shallow_center < -depth < equal_slope_height < 0 < tail_center
    assert 0 < equal_slope_angle < shallow_at_trough < trough
    assert 0 < maximum_lag < shallow_at_trough - arb(".33133")
    assert ratio*arb(".28") > alpha + trough
    assert max(prefix_start, tail_match(prefix_start)) < trough - arb(".33133")
    assert tail_match(prefix_start) < ratio*prefix_start
    assert tail_match(shallow_at_trough - arb(".0001")) > prefix_start
    for progress in (short - shallow_at_trough, long - trough):
        assert duration - arb(".28") < progress < ratio*(duration - arb(".33133"))

    # For U >= .45 use a movable common-prefix first angle
    # x=max(U+reserve, short-ratio*(duration-U)). These inequalities
    # ensure x is feasible and alpha+x <= ratio*U-alpha.
    early_time = arb(".45")
    reserve = arb(".02")
    assert early_time < duration < short - reserve
    assert early_time + reserve < ratio * early_time - 2 * alpha
    assert short + 2 * alpha < ratio * duration
    assert prefix_start < min(early_time, shallow_at_trough)
    assert maximum_lag < reserve
    assert max(prefix_start, tail_match(prefix_start)) < alpha + reserve
    assert tail_sine / shallow_sine < ratio

    report = -arb(27327)/100000
    first_shallow = shallow_inverse(report)
    first_front = short - ((report-front_center)/(1-front_center)).acos()/2
    first_long_prefix = alpha + first_shallow
    first_long_extra = alpha - tail_match(first_shallow)
    assert -depth < report < 0
    assert 0 < first_shallow < beta < first_front < short
    assert max(trough, first_shallow) < first_long_extra < alpha
    assert 0 < first_long_prefix < short
    assert small < shallow_at_trough
    assert tail_match(small) < ratio*small
    assert tail_match(shallow_at_trough - arb(".0001")) > small
    assert tail_sine/shallow_sine < ratio

    short_legs = ((arb(0), beta, shallow_tail),
                  (beta, short, lambda angle: front(short-angle)))
    long_legs = ((arb(0), alpha, long_tail),
                 (alpha, short, lambda angle: shallow_tail(angle-alpha)),
                 (short, long, lambda angle: front(long-angle)))
    visited = 0
    minimum_overlap = arb(1)

    def attainable(first_angle, legs, first_left, first_right, second_left, second_right):
        lower = max(second_right.upper(),
                    (first_angle-ratio*(first_left-second_right)).upper())
        upper = min((ratio*second_left).lower(),
                    (first_angle-(first_right-second_left)).lower())
        if lower >= upper:
            return None
        values = []
        for start, end, height in legs:
            left = max(lower, start.upper())
            right = min(upper, end.lower())
            if left <= right:
                values.extend(height(left+(right-left)*index/4) for index in range(5))
        if values:
            return min(value.upper() for value in values), max(value.lower() for value in values)
        return None

    def cover_middle(first_left, first_right, left, right, depth_level=0):
        nonlocal visited, minimum_overlap
        second_left, second_right = arb(str(left)), arb(str(right))
        for long_angle in (first_long_prefix, first_long_extra):
            long_range = attainable(long_angle, long_legs, first_left, first_right,
                                    second_left, second_right)
            if long_range is None:
                continue
            for short_angle in (first_shallow, first_front):
                short_range = attainable(short_angle, short_legs, first_left, first_right,
                                         second_left, second_right)
                if short_range is None:
                    continue
                lower = max(short_range[0], long_range[0])
                upper = min(short_range[1], long_range[1])
                if lower < upper:
                    visited += 1
                    minimum_overlap = min(minimum_overlap, (upper-lower).lower())
                    return
        assert depth_level < 17, (first_left, first_right, left, right)
        middle = (left+right)/2
        cover_middle(first_left, first_right, left, middle, depth_level+1)
        cover_middle(first_left, first_right, middle, right, depth_level+1)

    boundaries = [
        Fraction(value, 100000)
        for value in (*range(33130, 33350, 5), *range(33350, 33376))
    ]
    for left, right in zip(boundaries, boundaries[1:]):
        first_left, first_right = arb(str(left)), arb(str(right))
        first_interval = first_left.union(first_right)
        for length, angle in ((short, first_shallow), (short, first_front),
                              (long, first_long_prefix), (long, first_long_extra)):
            assert first_interval < angle < ratio*first_interval
            assert duration-first_interval < length-angle < ratio*(duration-first_interval)

        # At v <= .02 use the long extra arc and s=max(v, e^-1(v)).
        # The bound e^-1'(v) <= tail_sine/shallow_sine follows from e' increasing.
        assert first_extra_lower(first_long_extra, ratio, first_left, small) < 0
        assert (tail_sine/shallow_sine-1)*small < first_shallow-first_right
        assert max(small, tail_match(small)) < first_long_extra-first_right

        # At v >= prefix_start both routes use equal progress on the common prefix.
        assert first_shallow > first_right and first_long_prefix < ratio*first_left
        cover_middle(first_left, first_right, low_second_time, high_second_time)

    assert minimum_overlap > arb("6.67e-8")
    print("Trough reachability and maximum lag bounds pass through U = 0.33133.")
    print("The movable common-prefix first angle excludes every U from 0.45 through T.")
    print(f"All first remaining times in [{boundaries[0]}, {boundaries[-1]}] fail.")
    print(f"Exact first height -27327/100000, {visited} middle rectangles.")
    print(f"Minimum certified inner overlap {minimum_overlap}.")


def first_extra_lower(first_angle, ratio, first_left, second_right):
    return first_angle - ratio*first_left + (ratio-1)*second_right


if __name__ == "__main__":
    check()
