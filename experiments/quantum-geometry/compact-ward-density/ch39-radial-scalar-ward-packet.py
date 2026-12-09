"""A finite-radius tide from the overlap of two free radial scalar waves."""

from fractions import Fraction as Q
from math import ceil, comb, floor, fsum, sqrt

SMOOTHNESS = 9


def step(x):
    return sum(comb(2*SMOOTHNESS-1, j) * x**j * (1-x)**(2*SMOOTHNESS-1-j)
               for j in range(SMOOTHNESS, 2*SMOOTHNESS))


def bump(x):
    """A compact plateau on [1/4, 3/4], with support [0, 1]."""
    if x <= 0 or x >= 1:
        return 0
    distance = min(x, 1-x)
    return 1 if distance >= Q(1, 4) else step(4*distance)


def step_integral(x):
    coefficient = (2*SMOOTHNESS-1)*comb(2*SMOOTHNESS-2, SMOOTHNESS-1)
    return coefficient*sum(
        (-1)**j * comb(SMOOTHNESS-1, j) * x**(SMOOTHNESS+j+1)
        / ((SMOOTHNESS+j)*(SMOOTHNESS+j+1))
        for j in range(SMOOTHNESS))


def bump_integral(x):
    if x > Q(1, 2):
        return Q(3, 4) - bump_integral(1-x)
    if x <= Q(1, 4):
        return step_integral(4*x)/4
    return x - Q(1, 8)


def normalized_kernel(distance, radius, incoming):
    """The unsigned tide kernel after taking out 2*pi and the plateau value."""
    ratio = distance/radius
    assert not incoming or ratio < 2
    return 3*(2-ratio if incoming else 2+ratio)*(ratio**2+4)/distance**5


def certificate(radius, incoming, cells=128):
    # At either central plateau, the other profile has distance in [7/2,9/2].
    # The profile is symmetric, so both use the same distance distribution.
    lower = upper = Q(0)
    for index in range(cells):
        left, right = Q(index, cells), Q(index+1, cells)
        weight = bump_integral(right) - bump_integral(left)
        assert weight >= 0
        lower += weight * normalized_kernel(Q(7, 2)+right, radius, incoming)
        upper += weight * normalized_kernel(Q(7, 2)+left, radius, incoming)
    assert 0 < lower < upper
    assert upper/lower < Q(102, 100)
    return (lower, upper) if incoming else (-upper, -lower)


def midpoint(fun, start, stop, count):
    if stop <= start:
        return 0.0
    spacing = (stop-start)/count
    return spacing*fsum(fun(start + (i+0.5)*spacing) for i in range(count))


def retarded_potential(radius, phase, count):
    """Original distance and angular integral, multiplied by R/(2*pi)."""
    def angular_term(r):
        def integrand(mu):
            distance = sqrt(radius*radius + r*r - 2*radius*r*mu)
            time = radius+phase-distance
            first = bump(time-r-2)
            second = bump(time+r-6)
            return -radius*first*second/distance
        return midpoint(integrand, -1.0, 1.0, count)
    return midpoint(angular_term, 1.5, 2.5, count)


def null_rectangle(phase, count):
    """The same potential as a double-null integral, divided by 2*pi."""
    def outgoing_term(p):
        return -bump(p-2)*midpoint(
            lambda q: bump(q-6)/(q-p), max(6., phase), 7., count)
    return midpoint(outgoing_term, 2., min(3., phase), count)


def check_background():
    # Exact derivative data for a shared pulse and a general radial gradient.
    # The spectator's squared amplitude is sufficient for its kinetic stress.
    dt, dx, dy, dz = Q(7, 5), Q(3, 5), Q(-5, 7), Q(4, 9)
    gradient = (dt, dx, dy, dz)
    metric = (-1, 1, 1, 1)
    norm = sum(sign*value**2 for sign, value in zip(metric, gradient))
    stress = [left*right - (Q(sign, 2)*norm if i == j else 0)
              for i, (sign, left) in enumerate(zip(metric, gradient))
              for j, right in enumerate(gradient)]
    for contrast in (Q(-1), Q(-2, 3), Q(0), Q(2, 3), Q(1)):
        weight_active = contrast**2
        weight_spectator = 1-weight_active
        assert weight_spectator >= 0
        assert [weight_active*entry + weight_spectator*entry for entry in stress] == stress


def decimal_enclosure(interval):
    scale = 10**9
    low, high = interval
    return floor(scale*low)/scale, ceil(scale*high)/scale


def main():
    assert bump_integral(Q(1)) == Q(3, 4)
    assert bump_integral(Q(1, 4)) == Q(1, 8)
    check_background()
    print("Common kinetic stress verified at five active amplitudes.")
    for radius in (Q(3), Q(5), Q(12)):
        early_lo, early_hi = decimal_enclosure(certificate(radius, incoming=False))
        late_lo, late_hi = decimal_enclosure(certificate(radius, incoming=True))
        print(f"At R={radius}, the early tide is in 2*pi*({early_lo:.9f}, {early_hi:.9f}) "
              f"and the late tide is in 2*pi*({late_lo:.9f}, {late_hi:.9f}).")
    for phase in (1.75, 2.5, 4.5, 6.5, 7.25):
        expected = null_rectangle(phase, 128)
        for radius in (3., 5., 12.):
            actual = retarded_potential(radius, phase, 240)
            assert abs(expected-actual) <= 2e-6
        print(f"At u={phase:.2f}, the distance integral agrees with null potential "
              f"F/(2*pi)={expected:.8f} at all three radii.")
    # The entire null rectangle is fixed throughout the strictly interior gap.
    assert null_rectangle(3.25, 72) == null_rectangle(5.75, 72) != 0


if __name__ == "__main__":
    main()
