"""Exact rational checks for the point-sampling bounds on exit velocity."""

from fractions import Fraction as Q
from math import factorial


def tent_mass(width, lipschitz, cap):
    rise = min(width / 2, cap / lipschitz)
    height = lipschitz * rise
    return height * (width - rise)


def check_gap_construction():
    samples = (Q(1, 20), Q(1, 10), Q(7, 10), Q(9, 10))
    endpoints = (Q(0), *samples, Q(1))
    widths = [right - left for left, right in zip(endpoints, endpoints[1:])]
    lipschitz, cap = Q(2), Q(1, 4)
    masses = [tent_mass(width, lipschitz, cap) for width in widths]
    assert masses == [Q(1, 800), Q(1, 800), Q(19, 160), Q(1, 50), Q(1, 200)]
    assert sum(masses) == Q(117, 800)
    assert sum(masses) >= len(widths) * tent_mass(Q(1, len(widths)), lipschitz, cap)
    # Trim 2ε per endpoint before smoothing with a unit-mass kernel supported in [-ε, ε].
    epsilon = Q(1, 1000)
    trimmed = [tent_mass(max(0, width - 4 * epsilon), lipschitz, cap) for width in widths]
    assert sum(trimmed) == Q(71841, 500000)
    assert sum(trimmed) > Q(1, 10)

    for nodes in (4, 8, 16, 32):
        equal_width = Q(1, nodes + 1)
        unresolved = (nodes + 1) * tent_mass(equal_width, lipschitz, cap)
        assert unresolved == lipschitz / (4 * (nodes + 1))
    print("Clipped and unclipped tent masses, support trimming, and the 1/(n+1) lower rate pass.")


def coefficient_gain(cap):
    safety = 1 - cap / 2
    return (1 + cap / 2) / safety**2


def polynomial_profile(u):
    start, end = Q(1, 4), Q(3, 4)
    if start <= u <= end:
        return (u - start)**2 * (end - u)**2
    return Q(0)


def taylor_step(curvature, step, state, degree):
    x, velocity = state
    next_x, next_velocity = state
    for power in range(1, degree + 1):
        x, velocity = step * velocity / power, step * curvature * x / power
        next_x += x
        next_velocity += velocity
    return next_x, next_velocity


def reconstructed_velocity(samples, degree):
    step = Q(1, len(samples))
    state = (Q(1), Q(0))
    for coefficient in samples:
        assert abs(coefficient) <= 1
        state = taylor_step(coefficient, step, state, degree)
    # Per-cell exponential series tail <= 2 h^(degree+1)/(degree+1)!.
    # The other factors in each product error have norm at most exp(1) < 3.
    error = 6 * len(samples) * step**(degree + 1) / factorial(degree + 1)
    return state[1], error


def check_velocity_enclosures():
    M, L = Q(1, 256), Q(1, 16)
    smoothing_radius = Q(1, 10000)
    assert smoothing_radius < Q(1, 4)
    n, degree = 32, 6
    midpoints = tuple(Q(2 * j + 1, 2 * n) for j in range(n))
    samples = tuple(polynomial_profile(u) for u in midpoints)
    assert max(samples) <= M
    assert reconstructed_velocity(tuple(Q(0) for _ in midpoints), degree)[0] == 0

    for polarity in (1, -1):
        computed, solver_error = reconstructed_velocity(
            tuple(polarity * value for value in samples), degree
        )
        total_error = solver_error + coefficient_gain(M) * (
            L / (4 * n) + L * smoothing_radius
        )
        signed_lower = polarity * computed - total_error
        signed_upper = polarity * computed + total_error
        assert Q(1, 2000) < signed_lower < signed_upper < Q(1, 600)
    print("Certified signed smooth-profile exit velocities lie between 1/2000 and 1/600 in magnitude.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_gap_construction()
    check_velocity_enclosures()
