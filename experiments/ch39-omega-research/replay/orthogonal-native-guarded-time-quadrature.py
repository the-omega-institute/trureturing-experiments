from fractions import Fraction as Q
from math import factorial, isqrt


SCALE = 10**20


def rational(low, high=None):
    high = low if high is None else high
    return (low * SCALE // 1, -(-high * SCALE // 1))


def add(first, second):
    return first[0] + second[0], first[1] + second[1]


def subtract(first, second):
    return first[0] - second[1], first[1] - second[0]


def multiply(first, second):
    endpoints = [a * b for a in first for b in second]
    return min(endpoints) // SCALE, -(-max(endpoints) // SCALE)


def reciprocal(interval):
    assert interval[0] > 0
    return SCALE**2 // interval[1], -(-SCALE**2 // interval[0])


def power(interval, exponent):
    result = rational(1)
    for _ in range(exponent):
        result = multiply(result, interval)
    return result


def square(interval):
    low, high = interval
    minimum = 0 if low <= 0 <= high else min(low**2, high**2)
    return minimum // SCALE, -(-max(low**2, high**2) // SCALE)


def root(interval):
    assert interval[0] >= 0
    return isqrt(interval[0] * SCALE), isqrt(interval[1] * SCALE) + 1


def arctan_bounds(reciprocal_argument):
    argument = Q(1, reciprocal_argument)
    lower = sum((-1)**n * argument**(2*n + 1) / (2*n + 1) for n in range(32))
    return lower, lower + argument**65 / 65


def pi_bounds():
    low_a, high_a = arctan_bounds(5)
    low_b, high_b = arctan_bounds(239)
    return rational(16*low_a - 4*high_b, 16*high_a - 4*low_b)


def sine_cosine_small(argument):
    # The increment and its half are smaller than 1/100.
    assert 0 < argument[0] <= argument[1] < SCALE // 100
    angle_sq = square(argument)
    power = rational(1)
    sine_over_angle, cosine = (0, 0), (0, 0)
    for n in range(7):
        sine_over_angle = add(sine_over_angle, multiply(power, rational(Q((-1)**n, factorial(2*n + 1)))))
        cosine = add(cosine, multiply(power, rational(Q((-1)**n, factorial(2*n)))))
        power = multiply(power, angle_sq)
    # Both first omitted terms are less than one unit of the fixed-point scale.
    return (add(multiply(argument, sine_over_angle), (-1, 1)), add(cosine, (-1, 1)))


def length_bounds():
    cells = 1024
    one = rational(1)
    one_third = rational(Q(1, 3))
    half = rational(Q(1, 2))
    step = multiply(rational(Q(2, 3*cells)), pi_bounds())
    sine_step, cosine_step = sine_cosine_small(step)
    sine, cosine = sine_cosine_small(multiply(step, half))
    coefficient = multiply(rational(Q(4, 7)), reciprocal(root(rational(3))))
    profiles = (
        (rational(Q(-2, 21)), rational(Q(-1, 21)), coefficient),
        (rational(Q(-2, 21)), rational(Q(-1, 21)), subtract((0, 0), coefficient)),
        ((0, 0), (0, 0), one_third),
    )
    angular_at_waist = root(half)
    totals = [(0, 0) for _ in profiles]
    widths = []
    for index in range(2 * cells):
        for row, (offset, b, c) in enumerate(profiles):
            height = add(offset, add(multiply(b, cosine), multiply(c, sine)))
            derivative = subtract(multiply(c, cosine), multiply(b, sine))
            complement = subtract(one, square(height))
            meridian_inverse_squared = multiply(square(derivative), reciprocal(complement))
            angular_inverse = subtract(angular_at_waist, multiply(half, reciprocal(root(complement))))
            angular_squared = square(angular_inverse)
            speed = root(add(multiply(one_third, angular_squared), multiply(
                subtract(half, angular_squared), meridian_inverse_squared)))
            totals[row] = add(totals[row], speed)
        if (index + 1) % cells == 0:
            # Midpoint error for the |dw/dphi| <= 2 bound.
            arc_steps = index + 1
            correction = multiply(rational(Q(arc_steps, 2)), square(step))[1]
            widths.append([tuple(v + sign * correction for v, sign in zip(multiply(step, total), (-1, 1)))
                           for total in totals])
        sine, cosine = (add(multiply(sine, cosine_step), multiply(cosine, sine_step)),
                        subtract(multiply(cosine, cosine_step), multiply(sine, sine_step)))
    return widths


def main():
    short, long = length_bounds()
    gaps = [subtract(long[1], short[0]), subtract(long[0], short[1]), subtract(long[2], short[2])]
    assert min(gap[0] for gap in gaps) > Q(2, 5) * SCALE
    # A 0.9-radian latitude retrace spends more than log(2).
    d = Q(9, 10)
    cosine_high = 1 - d*d/2 + d**4/24
    assert Q(9, 49) + Q(40, 49) * cosine_high < Q(7071, 10000)
    assert Q(7071, 10000)**2 < Q(1, 2)
    assert d * (Q(14143, 10000) - 1) < Q(2, 5)
    # Along the chosen retrace the original-reference overlap stays at least 1/2.
    assert (Q(1, 2) + Q(9, 49)) / Q(40, 49) == Q(67, 80)
    assert 1 - (d / 2)**2 / 2 > Q(67, 80)
    print("PASS: all paired length gaps exceed 2/5, and the shorter test retrace costs more than log(2).")

    # In gap order, the long arcs end at h=3/14, -5/14, or |h|=sqrt(3)/6.
    # For n equal retraces, B^(2*n)>1/2 is equivalent to cost < log(2).
    one = rational(1)
    smallest_counts = []
    for gap, height_squared, count in zip(gaps, (Q(9, 196), Q(25, 196), Q(1, 12)), (2, 4, 3)):
        angular_fraction = rational(1 - height_squared)
        twice_radius = subtract(root(multiply(rational(2), angular_fraction)), one)
        extent = multiply(gap, reciprocal(twice_radius))
        assert d * SCALE < extent[0] <= extent[1] < 2 * d * SCALE
        for n in (count - 1, count):
            equal = multiply(extent, rational(Q(1, n)))
            if equal[0] > d * SCALE:
                assert n < count
                continue
            assert 0 < equal[0] <= equal[1] < d * SCALE
            squared = square(equal)
            # Alternating cosine sums through degree 6 and degree 4.
            lower = add(one, multiply(squared, rational(Q(-1, 2))))
            upper = add(lower, multiply(square(squared), rational(Q(1, 24))))
            lower = subtract(upper, multiply(power(squared, 3), rational(Q(1, 720))))
            cosine = lower[0], upper[1]
            overlap = add(rational(height_squared), multiply(angular_fraction, cosine))
            cost_test = power(overlap, 2 * n)
            if n == count:
                assert cost_test[0] > SCALE // 2
            else:
                assert cost_test[1] < SCALE // 2
        smallest_counts.append(count)
    print(f"PASS: minimum retrace counts in the three latitude classes are {smallest_counts}.")


if __name__ == "__main__":
    main()
