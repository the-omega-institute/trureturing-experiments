"""Outward-Arb checks for the terminal-overlap trigger and elapsed-time ambiguity."""

from fractions import Fraction

from flint import arb, ctx


def main():
    ctx.prec = 192

    def cubic(value):
        return 2 * value**3 + value**2 + 2 * value - 1

    left, right = Fraction(1, 3), Fraction(1, 2)
    assert cubic(left) < 0 < cubic(right)
    for _ in range(150):
        middle = (left + right) / 2
        if cubic(middle) < 0:
            left = middle
        else:
            right = middle
    u = arb(str(left)).union(arb(str(right)))
    alpha, beta = u.acos(), (arb(1) / 2 - u).acos()
    short, long = alpha + beta, 2 * alpha + beta

    shallow_center = -(6 * u**2 + u + 2) / 11
    shallow_sine = ((34 - 30 * u**2 - 16 * u) / 121 - shallow_center**2).sqrt()
    deep_center = u**2 / 4 - 5 * u / 8 + arb(1) / 8
    deep_cosine = -u**2 / 4 - 11 * u / 8 - arb(1) / 8
    deep_sine = (deep_cosine**2 - 3 * u**2 / 4 + 7 * u / 8
                 + arb(1) / 8 - deep_center**2).sqrt()
    extra_amplitude = (2 * u + 1) / 4
    extra_center = extra_amplitude * u
    extra_sine = extra_amplitude * alpha.sin()

    def backward_height(center, sine, angle):
        return center * (1 - (2 * angle).cos()) - sine * (2 * angle).sin()

    # The detector reports a normalized terminal clock within .1 of the target.
    target = -arb(1).cos().log()
    tolerance = arb(".1")
    assert target > tolerance
    assert target + tolerance < -alpha.cos().log()
    angle_min = (-(target - tolerance)).exp().acos()
    angle_max = (-(target + tolerance)).exp().acos()
    assert arb(".93") < angle_min < angle_max < arb("1.06") < alpha < beta
    for i in range(130):
        low = arb(".93") + arb(i) / 1000
        angle = low.union(low + arb(".001"))
        assert backward_height(shallow_center, shallow_sine, angle) < arb("-.69")
        assert backward_height(deep_center, deep_sine, angle) < arb("-.87")
        assert backward_height(extra_center, extra_sine, angle) > arb("-.18")

    decision = arb("-.435")
    assert arb("-.69") + arb(".25") < decision < arb("-.18") - arb(".25")

    # A fiber-invariant gate uses m = (1 - <Hopf(q), Hopf(q_end)>)/2.
    # The two possible squared radii for each height profile are the
    # roots of X^2 - (1 + w^2) X + (a^2 + w^2).
    projected_cases = (
        (shallow_center, shallow_sine, beta, arb("-.347"), False),
        (deep_center, deep_sine, alpha, arb("-.67"), False),
        (extra_center, extra_sine, alpha, arb("-.252"), True),
    )
    for center, sine, length, height_bound, bound_below in projected_cases:
        root_sum = 1 + sine**2
        discriminant = root_sum**2 - 4 * (center**2 + sine**2)
        assert discriminant > 0
        for radius in ((root_sum - discriminant.sqrt()) / 2,
                       (root_sum + discriminant.sqrt()) / 2):
            assert arb(".17") < radius * length.sin()**2
            for i in range(200):
                left = arb(".15") + arb(i) / 10000
                chord_square = left.union(left + arb(1) / 10000)
                angle = (chord_square / radius).sqrt().asin()
                height = backward_height(center, sine, angle)
                if bound_below:
                    assert height > height_bound
                else:
                    assert height < height_bound
    projected_decision, projected_height_error = Fraction("-.2995"), Fraction(".0475")
    assert Fraction("-.347") + projected_height_error == projected_decision
    assert Fraction("-.252") - projected_height_error == projected_decision
    projected_target = -arb(".84").log() / 2
    assert arb(".15") < 1 - (-2 * (projected_target - arb(".005"))).exp()
    assert 1 - (-2 * (projected_target + arb(".005"))).exp() < arb(".17")

    # Exact max of the smaller two class gaps on the common final-leg window.
    center_gap = extra_center - shallow_center
    sine_gap = extra_sine - shallow_sine
    critical = (sine_gap / center_gap).atan() / 2
    smallest_shallow_gap = center_gap - (center_gap**2 + sine_gap**2).sqrt()
    terminal_shallow_gap = -backward_height(shallow_center, shallow_sine, alpha)
    terminal_deep_gap = -backward_height(deep_center, deep_sine, alpha)
    assert center_gap > 0 and sine_gap > 0
    assert 0 < critical < alpha < critical + arb.pi() / 2
    assert -smallest_shallow_gap < terminal_shallow_gap < terminal_deep_gap
    assert arb(".7348") < terminal_shallow_gap < arb(".73481")

    # Even when the class is known, total duration and exact overlap at d=1
    # leave a large interval of compatible physical remaining times.
    ratio, duration = arb("6.3601"), arb(".84")
    for length, width_floor in ((short, arb(".4262")), (long, arb(".2398"))):
        assert length / ratio < duration < length
        low = (1 / ratio).max(duration - length + 1)
        high = arb(1).min(duration - (length - 1) / ratio)
        assert high - low > width_floor
        print(f"Compatible remaining time from {low} to {high}")

    print(f"PASS: a terminal-clock target {target} tolerates .1 clock and .25 height error.")
    print(f"PASS: the Hopf endpoint alone gives target {projected_target} with "
          ".005 clock and .0475 height error.")
    print(f"PASS: the optimal exact-angle class gap on [0, alpha] is {terminal_shallow_gap}.")


if __name__ == "__main__":
    main()
