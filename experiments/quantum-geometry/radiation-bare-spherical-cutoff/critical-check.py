"""Exact arithmetic supporting the critical bare comoving cutoff proof."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial, isqrt


def check_geometry_and_powers():
    ell_max = Fraction(1, 12)
    r_min = 1 - ell_max / 2
    alpha_max = ell_max / r_min
    assert r_min == Fraction(23, 24)
    assert alpha_max == Fraction(2, 23)
    assert 1 / r_min == Fraction(24, 23) < 1 / ell_max == 12

    # 1/ell and r/ell decrease, while alpha increases.
    r_over_ell = r_min / ell_max
    assert Fraction(2, 3) / ell_max == 8
    assert 2 * r_over_ell == 23
    assert 2 - 2 * r_over_ell == -21
    assert 2 - r_over_ell == Fraction(-19, 2)
    assert 1 - r_over_ell == Fraction(-21, 2)
    assert 2 * r_over_ell - 1 == 22
    assert 2 + 2 * (1 - r_over_ell) == -19
    assert 3 * alpha_max - 2 == Fraction(-40, 23)
    assert 1 + 3 * alpha_max < 2 + alpha_max
    assert 2 + alpha_max - 3 == Fraction(-21, 23)
    assert 2 - Fraction(1, 5) == Fraction(9, 5)
    assert min(Fraction(2, 3) - ell_max, 2 * r_min - ell_max, 2 - ell_max) > 0

    # Set S=kappa=1 in the dimensionless charge identity.
    assert Fraction(2, 3) * (Fraction(8, 7) ** 2 - 1) == Fraction(10, 49)
    for ell in (Fraction(1, 120), ell_max):
        L = 1 / (1 - 3 * ell / 2)
        charge_sq = Fraction(2, 3) * (L * L - 1)
        assert 0 < charge_sq <= Fraction(10, 49)
        assert charge_sq == ell * L * (L + 1)
    print("PASS exact charge bound, geometry powers, and sector error exponents")


def check_energy_and_moments():
    # Formal derivative of z^2(y^2+y'^2), with y''=-y'/z-y.
    # Keys are the powers of (z, y, y'). Real and imaginary parts obey the same ODE.
    derivative = Counter()
    for z, y, dy in ((2, 2, 0), (2, 0, 2)):
        derivative[z - 1, y, dy] += z
        if y:
            derivative[z, y - 1, dy + 1] += y
        if dy:
            derivative[z - 1, y, dy] -= dy
            derivative[z, y + 1, dy - 1] -= dy
    assert {key: value for key, value in derivative.items() if value} == {(1, 2, 0): 2}

    # Laplace moments by integration by parts: integral_0^infty t^n e^(-2t) dt.
    moments = [Fraction(factorial(n), 2 ** (n + 1)) for n in range(2)]
    assert [2 * value for value in moments] == [1, Fraction(1, 2)]

    # Integrate 2(1-t^2)t^(2j) on [0,1]. The factor pi is kept symbolic.
    moments = [2 * (Fraction(1, 2 * j + 1) - Fraction(1, 2 * j + 3))
               for j in range(3)]
    assert moments == [Fraction(4, 3), Fraction(4, 15), Fraction(4, 35)]
    print("PASS formal Hankel energy derivative, Stieltjes moments, and ball cross-sections")


def check_lattice():
    for radius in (Fraction(2), Fraction(9, 4), Fraction(12, 5), Fraction(5, 2),
                   Fraction(3), Fraction(17, 4), Fraction(9, 2), Fraction(7)):
        radius_sq = radius * radius
        q = radius_sq.numerator // radius_sq.denominator
        bound = isqrt(q)
        coordinates = range(-bound, bound + 1)
        direct = Counter(abs(i) for i, j, k in product(coordinates, repeat=3)
                         if 0 < i*i + j*j + k*k <= radius_sq)

        def disk(q_disk):
            size = isqrt(q_disk)
            return sum(2 * isqrt(q_disk - j*j) + 1 for j in range(-size, size + 1))

        slices = {0: disk(q) - 1}
        slices.update((h, 2 * disk(q - h*h)) for h in range(1, bound + 1))
        assert direct == slices
        for power in (0, 2, 4):
            # Finite polynomial weights exercise the same slices as F(b_R h/R).
            direct_moment = sum(count * (h / radius) ** power
                                for h, count in direct.items() if h)
            slice_moment = sum(2 * disk(q - h*h) * (h / radius) ** power
                               for h in range(1, bound + 1))
            assert direct_moment == slice_moment
        if radius == 2:
            assert direct == {0: 12, 1: 18, 2: 2}
    print("PASS rational-radius signed lattice counts, plane omission, and weighted slices")


def check_cutoff_paths():
    for radius in (Fraction(12), Fraction(25, 2), Fraction(48)):
        paths = (Fraction(1, 12), 1 / radius, 1 / radius**2)
        assert tuple(ell * radius for ell in paths) == (radius / 12, 1, 1 / radius)
        for ell in paths:
            x_to_ell = 2 * ell / radius
            assert 0 < ell <= Fraction(1, 12) and 0 < x_to_ell < 1
            assert radius * x_to_ell / ell == 2
            d_radius = ell * radius
            r = 1 - ell / 2
            # Leading expressions in units of pi*m_ax*R^3. Use a rational
            # placeholder for I/pi to check cancellation, independent of I.
            endpoint_off_plane = Fraction(4, 3)
            profile = Fraction(7, 3)
            plane = r / d_radius
            endpoint = endpoint_off_plane + plane
            moving = profile + plane
            assert moving - endpoint == profile - endpoint_off_plane
            assert (moving / endpoint - 1) / d_radius == (
                (profile - endpoint_off_plane) / (r + endpoint_off_plane * d_radius)
            )
    print("PASS positive-charge cutoff paths and exact crossover cancellation")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with python3 -IB to enable assertions.")
    check_geometry_and_powers()
    check_energy_and_moments()
    check_lattice()
    check_cutoff_paths()
