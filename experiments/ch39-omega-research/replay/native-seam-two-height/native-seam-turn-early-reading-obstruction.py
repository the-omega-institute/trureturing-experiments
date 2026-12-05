"""Verify exact common-duration collisions for specified first-time intervals."""

from argparse import ArgumentParser
from fractions import Fraction

from flint import arb, ctx


def exact(value):
    if isinstance(value, Fraction):
        return arb(value.numerator) / value.denominator
    return arb(value)


def polynomial(x):
    return 2*x**3 + x*x + 2*x - 1


def check(report_value, boundaries, *, second_on_tail=False, extra_first_position=False,
          ratio_value=Fraction(159, 25)):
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

    ratio, duration, report = exact(ratio_value), arb(21)/25, exact(report_value)
    first_shallow = shallow_inverse(report)
    if second_on_tail:
        phase = arb.atan2(shallow_sine, -shallow_center)
        alternative = arb.pi() - phase - first_shallow
        assert 0 < first_shallow < alternative < beta
        assert (shallow_tail(alternative) - report).contains(0)
    else:
        alternative = short - ((report-front_center)/(1-front_center)).acos()/2
        assert 0 < first_shallow < beta < alternative < short
        assert (front(short-alternative) - report).contains(0)
    first_long = alpha + first_shallow
    assert (shallow_tail(first_shallow) - report).contains(0)
    long_positions = (first_long,)
    low_time_long_position = first_long
    if extra_first_position:
        assert -depth < report < 0
        low_time_long_position = alpha - tail_match(first_shallow)
        assert max(alpha/2, first_shallow) < low_time_long_position < alpha
        assert (long_tail(low_time_long_position) - report).contains(0)
        long_positions += (low_time_long_position,)

    equal_slope_height = ((tail_square-shallow_square+shallow_center**2-tail_center**2)
                          / (2*(shallow_center-tail_center)))
    equal_slope_angle = shallow_inverse(equal_slope_height)
    maximum_lag = equal_slope_angle - tail_match(equal_slope_angle)
    last_shallow = shallow_inverse(-depth)
    assert shallow_center < -depth < equal_slope_height < 0 < tail_center
    assert 0 < equal_slope_angle < last_shallow and maximum_lag > 0
    assert tail_sine/shallow_sine < ratio
    middle_start = Fraction(1, 50) if extra_first_position else Fraction(2, 25)
    middle_end = Fraction(111, 500)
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
    short_positions = (first_shallow, alternative)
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
        for long_position in long_positions:
            long_range = attainable(long_position, long_legs, first_lo, first_hi, second_lo, second_hi)
            if long_range is None:
                continue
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

    for left, right in zip(boundaries, boundaries[1:]):
        first_lo, first_hi = exact(left), exact(right)
        first_interval = first_lo.union(first_hi)
        positions = ((short, first_shallow), (short, alternative))
        positions += tuple((long, position) for position in long_positions)
        for length, angle in positions:
            assert first_interval < angle < ratio*first_interval
            assert duration-first_interval < length-angle < ratio*(duration-first_interval)
        # The tail map matches equal heights through the low second-time interval.
        assert low_time_long_position-ratio*first_lo+(ratio-1)*small < 0
        lag_bound = (tail_sine/shallow_sine - 1)*small if extra_first_position else maximum_lag
        assert lag_bound < first_shallow-first_hi
        assert max(small, tail_at_small) < low_time_long_position-first_hi
        # Identical prefix angles match heights from the high cutoff through the first reading.
        assert first_shallow > first_hi and first_long < ratio*first_lo
        cover_middle(first_lo, first_hi, middle_start, middle_end)
    print(f"PASS through all first times [{boundaries[0]}, {boundaries[-1]}] at duration 21/25 and ratio {ratio_value}.")
    print(f"Report {report_value}. {visited} middle rectangles with strict inner overlap at least {worst}.")
    return visited, worst


def check_exact_reports(ratio, groups):
    assert all(left < right and (right-left) % 10 == 0 for left, right, _ in groups)
    assert all(a[1] == b[0] for a, b in zip(groups, groups[1:]))
    rectangles, minimum = 0, arb(1)
    for left, right, report in groups:
        boundaries = [Fraction(value, 10**6) for value in range(left, right+1, 10)]
        count, overlap = check(Fraction(report, 10**6), boundaries, ratio_value=ratio,
                               extra_first_position=report > -300000)
        rectangles += count
        minimum = min(minimum, overlap)
    return rectangles, minimum


def close_first_time_gap():
    ratio = Fraction(6367, 1000)
    # All endpoints and heights are specified in millionths.
    groups = (
        (333750, 333780, -273270),
        (333780, 333790, -273275),
        (333790, 333810, -394350),
        (333810, 333840, -394500),
        (333840, 333860, -394650),
        (333860, 333900, -394800),
        (333900, 333940, -395000),
        (333940, 334300, -395200),
    )
    assert groups[0][0] == 333750 and groups[-1][1] == 334300
    rectangles, minimum = check_exact_reports(ratio, groups)
    print(f"PASS the full first-time gap [267/800, 3343/10000] in {rectangles} rectangles.")
    print(f"Minimum certified exact-height overlap {minimum}.")


def check_exact_flanks():
    ratio = Fraction(3183, 500)
    near_finish = (
        (333750, 333780, -273270),
        (333780, 333790, -273280),
        (333790, 333800, -273285),
        (333800, 333810, -273295),
    )
    early = (
        (333850, 333880, -394350),
        (333880, 333910, -394500),
        (333910, 333930, -394650),
        (333930, 333970, -394800),
        (333970, 334010, -395000),
        (334010, 334300, -395200),
    )
    check_exact_reports(ratio, near_finish)
    check_exact_reports(ratio, early)
    print("PASS exact first-time flanks [0.33375,0.33381] and [0.33385,0.3343] at ratio 6.366.")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--extend", action="store_true")
    parser.add_argument("--close-gap", action="store_true")
    parser.add_argument("--exact-flanks", action="store_true")
    args = parser.parse_args()
    original = [Fraction(value, 10000) for value in
                (3343, 3346, 3350, 3355, 3360, 3380, 3400, 3500,
                 3700, 3900, 4100, 4400, 4600)] + [Fraction(23459, 50000)]
    check(Fraction(-789, 2000), original)
    if args.close_gap:
        close_first_time_gap()
    if args.exact_flanks:
        check_exact_flanks()
    if args.extend:
        middle = [Fraction(469, 1000), Fraction(139, 250)]
        earliest = [Fraction(111, 200), Fraction(121, 200)]
        assert middle[0] <= original[-1] and earliest[0] <= middle[-1]
        check(Fraction(-13, 20), middle)
        check(Fraction(-73601, 100000), earliest, second_on_tail=True)
        print("PASS union of the first-time intervals [3343/10000, 121/200].")
