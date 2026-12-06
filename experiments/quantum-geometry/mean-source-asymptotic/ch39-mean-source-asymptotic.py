"""Replay rational bounds for the joint sample and covariance asymptotic."""

from fractions import Fraction as Q


def certified_bounds(count, phase, root_covariance, interval):
    h = root_covariance
    d = interval
    assert 0 < phase <= 3
    assert d > 0 and d + h < 1
    assert (phase * h)**2 < 2
    covariance = h**2
    small_parameter = 1 / Q(count) + covariance
    leading = phase**2 * small_parameter / 4
    upper = phase**2 * (1 + (count - 1) * covariance) / (4 * count)

    # Substitute the attainable upper in the decreasing score factor.
    slope = max(0, phase * (1 - 2 * upper) - 2 * upper / d)
    angle = phase * h
    phase_loss = angle**2 / 2 - angle**4 / 24
    cosine_lower = 1 - angle**2 / 2
    shift_factor_upper = 1 + min(1, h / d) * angle
    score = (1 - (d + h)**2) * slope**2 / (2 * count)
    lower = (phase_loss + cosine_lower * score) / (2 * shift_factor_upper)
    assert 0 <= lower <= upper <= leading
    return lower, upper, leading


def check():
    previous = {}
    for exponent in (3, 5, 7, 9):
        t = Q(1, 2**exponent)
        families = {
            "independent": (t.denominator**3, Q(0)),
            "comparable": (t.denominator**6, t**3),
            "covariance-dominated": (t.denominator**6, t**2),
        }
        for name, (count, h) in families.items():
            lower, upper, leading = certified_bounds(count, Q(1), h, 2*t)
            ratio = lower / leading
            assert previous.get(name, 0) < ratio
            previous[name] = ratio
            if exponent == 9:
                assert ratio > Q(999, 1000)
                assert upper / leading > Q(999, 1000)
    print("Exact finite bounds enclose the additive leading constant in all three regimes.")


if __name__ == "__main__":
    check()
