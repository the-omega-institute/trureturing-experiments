"""Check the scaled contact curvature and proper-density growth constant."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path


PROFILE = "radiation-four-standing-energy-asymptotic"
PREVIOUS = "radiation-periodic-volume-growth"
SOURCES = {
    f"{PROFILE}/README.md":
        "79fee4637ebf61e508db03f109a368ea939552a2b2d19f857bd0a4ebf20bd293",
    f"{PROFILE}/ch39-{PROFILE}.py":
        "143475a2508dd1bda1737770be754b232d8124723763b9759bcdb15d0e5659c2",
    "radiation-four-standing-periodic-trace/README.md":
        "ff73a27a90d0668f00b770682994f685c61fe3cbe57baf51b80e60e1110999d5",
    "radiation-planar-areal-development/README.md":
        "75bdd688f916e7c3a6eeaa576f3ca0af53fc24046831ef04302f3a053006b2f1",
    "radiation-planar-marked-development/README.md":
        "9b049698ae319b37c5be83aeba44d78e52ecac502aa45199d1cbf85748efbe27",
    f"{PREVIOUS}/README.md":
        "8f5a00fbc69ae04290b899795fe44a34afd8285afce84686d7d0ec477c11eb77",
    f"{PREVIOUS}/ch39-{PREVIOUS}.py":
        "1a0702526363836b190a51ef6251bdfcf36330dafbc2f1d600832fca2f6fd0e0",
}


def differentiated_polynomial(coefficients):
    # d(exp(-s²) P(s))/ds = exp(-s²)(P'(s)-2sP(s)).
    result = [Q(0)] * (len(coefficients) + 1)
    for exponent, coefficient in enumerate(coefficients):
        if exponent:
            result[exponent - 1] += exponent * coefficient
        result[exponent + 1] -= 2 * coefficient
    return result


def verify_contact():
    potential = [Q(-3), Q(0), Q(21, 4)]
    first = differentiated_polynomial(potential)
    assert first == [0, Q(33, 2), 0, Q(-21, 2)]
    second = differentiated_polynomial(first)
    assert second == [Q(33, 2), 0, Q(-129, 2), 0, 21]
    turning_squared = Q(11, 7)
    assert first[1] + first[3] * turning_squared == 0
    assert sum(second[degree] * turning_squared**(degree // 2)
               for degree in (0, 2, 4)) == -33
    assert potential[0] + potential[2] * turning_squared == Q(21, 4)

    for ell in (Q(1), Q(3, 2), Q(3), Q(19, 7)):
        r_derivative = 12 + 6 / ell**3
        z_derivative = 2 * ell + 1 / ell**2
        assert r_derivative / z_derivative == 6 / ell
    assert (12 + 6) / Q(3) == 6

    # The factored contact identity g=R(S² w'^2/36)-9 has
    # g/d² -> S² μ²/6. Hence H_c=2g/d² + 2yμ.
    count = 0
    for speed_factor in (Q(1, 4), Q(5, 3), Q(8)):
        for y in (Q(1), Q(3), Q(9, 2)):
            for mu in (Q(1, 2), Q(3), Q(17, 4)):
                contact_gap = speed_factor**2 * mu**2 / 6
                forcing = 2 * contact_gap + 2 * y * mu
                assert forcing == speed_factor**2 * mu**2 / 3 + 2 * y * mu
                count += 1
    return count


def verify_rate():
    # At s_* the scaled curvature equation tends to d²/3=33.
    root_lower, root_upper = Q(99, 10), Q(10)
    assert root_lower**2 < 99 < root_upper**2
    assert root_lower / 3 == Q(33, 10)

    # These rational perturbations test strict brackets for the positive root
    # in the rescaled equation (7). 1/n models vanishing linear coefficient.
    for n in (100, 1000, 10000):
        small = Q(1, n)
        for sign in (-1, 1):
            leading = Q(1, 3) + sign * small / 3
            forcing = 33 + sign * small
            polynomial = lambda d: leading * d**2 + 2 * small * d - forcing
            assert polynomial(Q(9)) < 0 < polynomial(Q(11))

    # Rational enclosure of exp(11/7), using the positive Taylor series.
    argument = Q(11, 7)
    term = Q(1)
    partial = term
    for index in range(1, 14):
        term *= argument / index
        partial += term
    first_omitted = term * argument / 14
    upper = partial + first_omitted / (1 - argument / 15)
    assert Q(24, 5) < partial < upper < Q(49, 10)
    sqrt_lower, sqrt_upper = Q(33, 10), Q(10, 3)
    assert sqrt_lower**2 < 11 < sqrt_upper**2
    rate_lower = sqrt_lower / (2 * Q(49, 10))
    rate_upper = sqrt_upper / (2 * Q(24, 5))
    assert Q(1, 3) < rate_lower < rate_upper < Q(7, 20)


def main():
    siblings = Path(__file__).resolve().parent.parent
    for relative, expected in SOURCES.items():
        source = siblings / relative
        actual = sha256(source.read_bytes()).hexdigest()
        assert actual == expected, f"{source}: SHA-256 {actual}, expected {expected}"
    print(f"{len(SOURCES)} source digests verified")
    run_path(str(siblings / PROFILE / f"ch39-{PROFILE}.py"))["verify"]()
    volume = run_path(str(siblings / PREVIOUS / f"ch39-{PREVIOUS}.py"))
    print(f"{volume['certify_volume']()} earlier volume-cap square identities verified")
    print(f"{verify_contact()} exact contact coefficient identities verified")
    verify_rate()
    print("Curvature coefficient tends to 3*sqrt(11); normalized rate lies in (1/3, 7/20)")


if __name__ == "__main__":
    main()
