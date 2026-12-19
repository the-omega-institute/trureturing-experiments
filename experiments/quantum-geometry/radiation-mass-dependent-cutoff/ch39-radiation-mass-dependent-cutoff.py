"""Reproduce the matched-mass weight, pole signs and critical large-z limit."""

from math import exp, expm1, log, log1p


def spectral_weight(s, double):
    if s <= 4:
        first = max(0, 1 - 1/s)**2.5
        if not double:
            return 1 - first
        return 1 - 2*first + max(0, 1 - 2/s)**2.5
    if not double:
        return -expm1(2.5 * log1p(-1/s))
    # Expand the second difference directly to preserve its s^-2 tail.
    power = 1 / s
    coefficient = 1
    weight = 0
    for order in range(1, 53):
        coefficient *= -(3.5 - order) / order
        if order >= 2:
            weight += coefficient * (2**order - 2) * power
        power /= s
    return weight


def transform(integrand, double, panels):
    """Integrate w(s) times the multiplier on the logarithmic s axis."""
    breaks = (-45, 0, log(2), log(4), 55)
    result = 0.0
    for lower, upper in zip(breaks, breaks[1:]):
        step = (upper - lower) / panels
        for index in range(panels + 1):
            s = exp(lower + index * step)
            weight = 1 if index in (0, panels) else (4 if index % 2 else 2)
            result += weight * step / 3 * s * spectral_weight(s, double) * integrand(s)
    return result


def check():
    total = 5 * log(2)
    measured = transform(lambda s: 1, True, 8192)
    assert abs(measured - total) < 2e-10
    assert all(spectral_weight(exp(log_s), True) > 0 for log_s in range(-16, 33))
    print(f"Double-subtraction mass {measured:.12f}, expected {total:.12f}")

    critical = 1 / total
    tail_constant = 15 / 4
    ratios = []
    for log_z in (12, 20, 30):
        z = exp(log_z)
        critical_inverse = 1 / (critical * transform(lambda s: s * z / (z + s), True, 8192))
        ratios.append(critical_inverse * critical * tail_constant * log_z)
    assert abs(ratios[-1] - 1) < 0.08 and abs(ratios[-1] - 1) < abs(ratios[0] - 1)
    print("Scaled critical inverse:", ", ".join(f"{ratio:.8f}" for ratio in ratios))

    for scaled_coupling, double, maximum_z in ((0.7, True, 1e12), (1.3, True, 1e12),
                                                (0.7, False, 1e12)):
        coupling = scaled_coupling * critical

        def q(z):
            return 1 - coupling * transform(lambda s: z / (z + s), double, 8192)

        assert q(1e-5) > 0
        if double and scaled_coupling < 1:
            assert abs(q(maximum_z) - (1 - scaled_coupling)) < 1e-9
            print("Subcritical double subtraction stays above zero")
            continue
        low, high = -8.0, log(maximum_z)
        assert q(exp(low)) > 0 > q(exp(high))
        for _ in range(45):
            mid = (low + high)/2
            if q(exp(mid)) > 0:
                low = mid
            else:
                high = mid
        pole = exp((low + high)/2)
        derivative = -coupling * transform(lambda s: s / (pole + s)**2, double, 8192)
        assert abs(q(pole)) < 1e-10 and derivative < 0
        print(f"{'Double' if double else 'Single'} subtraction: pole {pole:.8f}, "
              f"residue {1/(pole*derivative):+.8f}")


if __name__ == "__main__":
    check()
