"""Replay the flat roots and the advanced memory of a smooth terminal cutoff."""

import cmath
from math import comb, cos, exp, factorial, log, pi, sin, sqrt


def bisect_monotone(increasing, target, left, right):
    for _ in range(64):
        mid = (left + right) / 2
        if increasing(mid) < target:
            left = mid
        else:
            right = mid
    return (left + right) / 2


def logarithmic_root(c):
    """Return one principal-log solution of z*exp(z)=-c."""
    if c < exp(-1):
        return bisect_monotone(lambda z: z * exp(z), -c, -1, 0)
    if c == exp(-1):
        return -1.0
    v = bisect_monotone(lambda v: log(v / sin(v)) - v * cos(v) / sin(v),
                        log(c), 0.01, pi - 0.01)
    return complex(-v * cos(v) / sin(v), v)


def cutoff_difference(s, derivative):
    """The difference of a C^5 terminal cutoff and one, with transition [0,1]."""
    if s <= 0:
        return 0.0
    if s >= 1:
        return -float(derivative == 0)
    if s > 0.5:
        reflected = cutoff_difference(1 - s, derivative)
        return -1 - reflected if derivative == 0 else (-1)**(derivative + 1) * reflected

    # Negative CDF of the beta(6,6) density.
    total = 0.0
    for j in range(6):
        power = j + 6
        coefficient = -2772 * (-1)**j * comb(5, j) / power
        for order in range(derivative):
            coefficient *= power - order
        total += coefficient * s**(power - derivative)
    return total


def simpson(function, start, finish, panels):
    step = (finish - start) / panels
    interior = sum((4 if j % 2 else 2) * function(start + step*j) for j in range(1, panels))
    return (function(start) + interior + function(finish)) * step / 3


def scaled_advanced_residual(p, zeta, k, gap, panels):
    """The advanced finite part on W² of the cutoff difference before its support.

    Distance gap is from test time to the start of the change in the cutoff.
    Divide out exp(-zeta*(L-2)) before quadrature. The contact term at the test
    time vanishes because the difference has support at a strictly positive lag.
    """
    def integrand(u):
        weighted = (cutoff_difference(u, 4)
                    - 4*zeta*cutoff_difference(u, 3)
                    + (4*zeta**2 + 2*p)*cutoff_difference(u, 2)
                    - 4*zeta*p*cutoff_difference(u, 1)
                    + p**2*cutoff_difference(u, 0))
        return -2 * cmath.exp(-zeta*u) * weighted * cos(k*(u + gap)) / (u + gap)

    # The omitted tail is exponentially damped by at least e^(-50).
    stop = 1 + 50/zeta.real
    return (simpson(integrand, 0, 1, panels)
            + simpson(integrand, 1, stop, panels))


def run(c):
    # λ=1, ν²=1/c, so z=Log(p/ν²) and p=exp(z)/c.
    root = logarithmic_root(c)
    p = cmath.exp(root) / c
    k = sqrt(abs(p)) / 4
    zeta = cmath.sqrt(p - k*k)
    assert zeta.real > 0
    for subtraction_scale in (0.8, 1.6):
        alpha = log(subtraction_scale**2 * c)
        log_flat = cmath.log((zeta**2 + k*k) / subtraction_scale**2)
        assert abs(1 + p*(alpha + log_flat)) < 2e-13
        for a_start, relative_scale in ((2.0, 1.01), (70.0, 1.001)):
            log_comoving = cmath.log(a_start**2 * p / subtraction_scale**2)
            reduced = log_comoving - 2 * log(a_start * relative_scale)
            assert abs(reduced - (log_flat - 2*log(relative_scale))) < 5e-14

    # A uniform absolute envelope for the separated advanced integral.
    derivative_bounds = [1] + [
        sum(2772 * comb(5, j) * factorial(j + 5) / factorial(j + 6 - order)
            * 0.5**(j + 6 - order) for j in range(6))
        for order in range(1, 5)
    ]
    weights = [abs(p)**2, 4 * abs(zeta*p), abs(4*zeta**2 + 2*p), 4 * abs(zeta), 1]
    bound = 2 * (sum(a*b for a, b in zip(weights, derivative_bounds))
                 + abs(p)**2 / zeta.real)
    for gap in (1, 4, 12):
        coarse = scaled_advanced_residual(p, zeta, k, gap, 1024)
        fine = scaled_advanced_residual(p, zeta, k, gap, 2048)
        assert abs(coarse - fine) < 2e-7, (c, k, gap, abs(coarse-fine))
        assert 1e-8 < abs(fine) * gap <= bound, (c, gap, fine)
    print(f"c={c:.8f}, K={k:.6f}, Re(zeta)={zeta.real:.6f}, "
          f"Im(zeta)={zeta.imag:+.6f}: symbol, scale, and cutoff checks passed")


if __name__ == "__main__":
    for counterterm_parameter in (0.1, exp(-1), 1.0):
        run(counterterm_parameter)
