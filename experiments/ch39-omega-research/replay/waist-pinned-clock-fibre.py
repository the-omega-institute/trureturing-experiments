"""Replay the pinned terminal-clock branches and the signed waist gap."""

from sympy import Rational, diff, factor, integer_nthroot, simplify, symbols


def cosine(tangent):
    return (1 - tangent*tangent) / (1 + tangent*tangent)


def sine(tangent):
    return 2*tangent / (1 + tangent*tangent)


def overlaps(x, y, z):
    a, b, c = map(cosine, (x, y, z))
    ax, by, cz = map(sine, (x, y, z))
    endpoint = a*b*c + ax*cz
    total = (a*b - ax*by)*c - (ax*b + a*by)*cz
    return endpoint, total, 2*endpoint-total


def main():
    x, y, z = symbols("x y z", real=True)
    endpoint, total, difference = overlaps(x, y, z)
    twice = y*(x+z)/(1+x*z)
    denominator = (1+x*x)*(1+y*y)*(1+z*z)
    first_triangle = x*y
    second_triangle = cosine(x)*sine(y)*z/(1+cosine(x)*cosine(y)+sine(x)*z)
    assert factor((first_triangle+second_triangle)/(1-first_triangle*second_triangle)
                  - twice) == 0
    strict_gap = 16*x*z*(1-y*(x+z))*(1+twice**2)/denominator
    assert factor((1+difference)*(1-twice)**2 - (1+total)*(1+twice)**2
                  - strict_gap) == 0

    x, y = Rational(1, 18), Rational(1, 21)
    endpoint, total, difference = map(factor, overlaps(x, y, z))
    branch = 143641*z*z-61230*z+9
    assert factor(1-difference-branch/(71825*(1+z*z))) == 0
    for probe, sign in ((0, 1), (Rational(1, 1000), -1), (Rational(1, 4), -1), (1, 1)):
        assert sign*branch.subs(z, probe) > 0
    discriminant = 61230**2-4*143641*9
    assert integer_nthroot(discriminant, 2) == (61187, False)
    endpoint_change = -8*z*(1045*z-117)/(4225*(1+z*z))
    assert factor(endpoint-endpoint.subs(z, 0)-endpoint_change) == 0
    expected_gradient = 4*(234*(1-z*z)-4180*z)/(4225*(1+z*z)**2)
    assert factor(diff(endpoint, z)-expected_gradient) == 0

    ratio_squared = (1+difference)/(1+total)
    ratio_at_zero = (1+x*y)/(1-x*y)
    assert simplify(ratio_squared.subs(z, 0)-ratio_at_zero**2) == 0
    ratio_gradient = diff(ratio_squared, z).subs(z, 0)/(2*ratio_at_zero)
    once_gradient = 2*ratio_gradient/(ratio_at_zero+1)**2
    twice = y*(x+z)/(1+x*z)
    phase_gradient = (once_gradient-diff(twice, z).subs(z, 0))/(1+(x*y)**2)
    assert simplify(phase_gradient) == Rational(42, 379)
    assert 1+(378)**2 == 142885
    pinned = Rational(11, 24)
    pinned_twice = twice.subs(z, pinned)
    assert pinned_twice == Rational(74, 3101)
    k = Rational(1, 14)
    assert simplify(ratio_squared.subs(z, pinned)-((1+k)/(1-k))**2) == 0
    assert (pinned_twice-k)/(1+pinned_twice*k) == Rational(-2065, 43488)
    assert (pinned_twice+k)/(1-pinned_twice*k) == Rational(21, 220)
    assert Rational(1, 1000) < (x-y)/(1+x*y)
    assert Rational(471, 1105) > Rational(71816, 71825)/1000
    max_leg_gradient = 1-Rational(471, 1105)/sine((x-y)/(1+x*y))
    assert max_leg_gradient == Rational(-9826, 379)
    assert -max_leg_gradient*sine(x)/cosine(x) == Rational(20808, 7201)
    correction_upper = sine(x)/(cosine(x)*cosine(y))
    gamma_lower = 2*(Rational(1, 4)-Rational(1, 4)**3/3)
    assert gamma_lower > 2*(x+y)+2*correction_upper
    print("Certified the clock branches, signed spin gap, and the earliest fixed sampling fraction.")


if __name__ == "__main__":
    main()
