"""Replay the third mass subtraction and the sign obstruction at higher orders."""

from math import comb, log, sqrt


def direct_weight(order, ratio):
    """Evaluate the finite difference at ratio B/s away from zero."""
    return sum((-1)**j * comb(order, j) * max(0, 1-j*ratio)**2.5
               for j in range(order + 1))


def scaled_third_weight(ratio):
    """Evaluate w_3(B/ratio)/ratio³ without subtracting nearly equal weights."""
    if ratio >= 1/6:
        return direct_weight(3, ratio) / ratio**3
    coefficient = 1
    power = 1
    scaled = 0.0
    for degree in range(1, 56):
        coefficient *= -(3.5 - degree) / degree
        if degree >= 3:
            scaled += coefficient * (-3 + 3 * 2**degree - 3**degree) * power
            power *= ratio
    return scaled


def integrate(function, panels):
    result = 0.0
    breaks = (0, 1/6, 1/3, 1/2, 1)
    for lower, upper in zip(breaks, breaks[1:]):
        step = (upper - lower) / panels
        subtotal = function(lower) + function(upper)
        subtotal += sum((4 if j % 2 else 2) * function(lower + j*step)
                        for j in range(1, panels))
        result += subtotal * step/3
    return result


def check_moments():
    # Ratio x=B/s with B=1. The two s≥1 terms have integrands x*g(x) and
    # g(x), respectively. The contributions below s=1 are 1 and 1/2.
    def moments(panels):
        return (1 + integrate(lambda x: x * scaled_third_weight(x), panels),
                0.5 + integrate(scaled_third_weight, panels))

    mass, first_moment = moments(8192)
    assert max(abs(a-b) for a, b in zip((mass, first_moment), moments(4096))) < 1e-10
    assert abs(mass - 7.5 * log(4/3)) < 1e-10
    assert abs(first_moment - 15/8 * (9*log(3) - 12*log(2))) < 1e-10
    assert abs(scaled_third_weight(0) - 15/8) < 1e-14
    print(f"S0/B={mass:.12f}, S1/B²={first_moment:.12f}, c3/B³={scaled_third_weight(0)}")

    # At criticality zQ(z)=lambda∫ s w_3(s) z/(z+s) ds.
    # Evaluate the two ranges directly before forming the inverse.
    critical_coupling = 1/mass
    contact = 1/(critical_coupling * first_moment)
    errors = []
    correction = 0
    for z in (10**2, 10**3, 10**4):
        low = integrate(lambda x: x * z/(z+x), 8192)
        # x=B/s on s≥1 makes the integrand finite at x=0. Use a finer
        # mesh here to resolve the transition near x=1/z.
        high = integrate(lambda x: scaled_third_weight(x) * z*x/(z*x+1), 32768)
        inverse = 1/(critical_coupling * (low + high))
        errors.append(inverse - contact)
        correction = (inverse-contact)*z/log(z)
    assert 0 < errors[-1] < errors[-2] < errors[0]
    expected_correction = (15/8)/(critical_coupling*first_moment**2)
    assert abs(correction/expected_correction - 1) < 0.18
    print(f"Critical contact={contact:.10f}, normalized leading correction "
          f"{correction/expected_correction:.8f}")


def check_signs():
    for index in range(1, 201):
        assert scaled_third_weight(index/200) > 0
    assert direct_weight(4, 1/5) < 0
    assert 1 - (20*sqrt(6) - 10*sqrt(3))/27 < 0
    for order in (6, 9, 20):
        assert 1 - order/(4*sqrt(2)) < 0
    print("Third-cut positivity and higher-order sign witnesses passed")


if __name__ == "__main__":
    check_moments()
    check_signs()
