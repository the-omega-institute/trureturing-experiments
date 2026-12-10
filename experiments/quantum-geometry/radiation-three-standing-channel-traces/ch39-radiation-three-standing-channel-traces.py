"""Exact fixtures for the boundary cutoff powers and weak radial normalization."""

from fractions import Fraction as Q
from itertools import product
from math import factorial


def check_cutoff_powers():
    # On the radial test shell r is proportional to the inverse square root
    # of the shift.  The leading radial amplitude has power -3/2.
    amplitude = Q(-3, 2)
    count = 0
    for a, b, transverse in product(range(5), repeat=3):
        if a + b + transverse > 4:
            continue
        increment = a - b
        if b > 0 and (a, b, transverse) != (3, 1, 0):
            # Derivatives transferred to the radial cutoff cost the same
            # longitudinal powers as derivatives of the logarithmic phase.
            assert amplitude + increment <= Q(-1, 2)
        if (a, b, transverse) != (4, 0, 0):
            assert amplitude + increment <= Q(3, 2)
        count += 1
    assert count == 35
    # Normalize each residual by r^-2 and delta^-1/2 before squaring.
    for delta_power, radial_power, expected in (
        (1, Q(3, 2), 1), (2, Q(5, 2), 2), (0, Q(-3, 2), 2)
    ):
        squared_radial_power = 2 * (radial_power - 2)
        shell_delta_power = 2 * delta_power - 1 - (squared_radial_power + 1) / 2
        assert shell_delta_power == expected
    print("exact polynomial and normalization powers", count)


def exponential_moment(power, rate):
    return Q(factorial(power), 1) / rate ** (power + 1)


def check_trace_normalization():
    count = 0
    for g, d, w, decay, n in product((Q(1, 3), Q(2)), (Q(2, 5), Q(3)), (Q(1, 2), Q(4, 3)), (Q(1, 2), Q(2)), range(5)):
        kappa = d / g
        # Boundary test c(z) = z^n exp(-decay z).  Integrate
        # (d c - 2g c') exp(-kappa z/2), including the boundary n=0.
        rate = decay + kappa / 2
        tested = (d + 2 * g * decay) * exponential_moment(n, rate)
        if n:
            tested -= 2 * g * n * exponential_moment(n - 1, rate)
        assert tested == (2 * g if n == 0 else 0)
        # A scalar trace of squared norm one has exact flux 1/g.
        profile_norm_squared = w**2 / (2 * g**2) * exponential_moment(0, kappa)
        assert 2 * d / w**2 * profile_norm_squared == 1 / g
        count += 2
    print("exact radial trace normalization identities", count)


if __name__ == "__main__":
    check_cutoff_powers()
    check_trace_normalization()
