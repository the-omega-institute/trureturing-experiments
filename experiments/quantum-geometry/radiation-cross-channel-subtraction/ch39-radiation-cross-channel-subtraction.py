"""Replay the flat scalar sum rules and repeated-mass cancellation."""

from math import isclose, sqrt


def threshold(s, x):
    return sqrt(max(0, 1 - x/s))


def spin_two(s, species):
    return sum(weight * threshold(s, x)**5 for x, weight, _ in species)


def scalar_numerator(s, species):
    return sum(weight * (x + coupling*s)**2 * threshold(s, x)
               for x, weight, coupling in species)


def simpson(function, panels=4096):
    step = 1/panels
    subtotal = function(0) + function(1)
    subtotal += sum((4 if j % 2 else 2) * function(step*j) for j in range(1, panels))
    return step * subtotal/3


def check_sum_rules():
    for species in (((0, 1), (1, -2), (2, 1)), ((0, 2), (2, -3), (5, 1))):
        # Substitute s=x/(1-r²) in each of the two weighted scalar integrals.
        moment_three = sum(weight * simpson(lambda r: 2*r*r*(1-r*r))
                           for x, weight in species if x)
        moment_two = sum(x * weight * simpson(lambda r: 2*r*r)
                         for x, weight in species if x)
        massless = sum(weight for x, weight in species if x == 0)
        mass_moment = sum(x * weight for x, weight in species)
        assert isclose(moment_three, -4*massless/15, abs_tol=1e-12)
        assert isclose(moment_two, 2*mass_moment/3, abs_tol=1e-12)
    print("Conformal scalar sum rules: both signed lists passed")


def check_pair_construction():
    matched = [(0, 1, 0), (1, -2, 0), (2, 1, 0)]
    example = matched + [(1, 1, 0.5), (1, -1, -0.5), (2, 1, -0.25), (2, -1, 0.25)]
    unequal = [(0, 2, 0), (2, -3, 0), (5, 1, 0)]
    a, b, strength = 2, 5, 30
    extra = [(a, 1, strength/(4*a)), (a, -1, -strength/(4*a)),
             (b, 1, -strength/(4*b)), (b, -1, strength/(4*b))]
    for s in (0.5, 1, 1.125, 1.5, 2, 2.125, 3, 5, 10, 32):
        j, k = threshold(s, 1), threshold(s, 2)
        explicit = 2*(s-1)*(j-k) + 2*k
        assert isclose(scalar_numerator(s, example), explicit, abs_tol=1e-12)
        assert explicit >= 0
        assert isclose(spin_two(s, matched), spin_two(s, example), abs_tol=1e-12)
        unequal_expected = scalar_numerator(s, unequal) + strength*s*(threshold(s, a) - threshold(s, b))
        assert isclose(scalar_numerator(s, unequal + extra), unequal_expected, abs_tol=2e-12)
        assert unequal_expected > 0 if s > a else unequal_expected == 0
        assert isclose(spin_two(s, unequal), spin_two(s, unequal + extra), abs_tol=1e-12)
    print("Repeated-mass pairs: unchanged tensor cut and nonnegative scalar cut")


if __name__ == "__main__":
    check_sum_rules()
    check_pair_construction()
