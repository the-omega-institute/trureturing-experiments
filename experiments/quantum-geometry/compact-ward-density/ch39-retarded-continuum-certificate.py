"""Exact series enclosure of the continuum tide and its common-shift slope."""

from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, prod


DEGREE = 16
# (axial spatial derivative, transverse derivative, temporal offset, multiplier)
STRESS_TERMS = ((3, 0, 0, 1), (2, 0, 1, -3), (1, 0, 2, 3), (0, 0, 3, -1),
                (1, 2, 0, 1), (0, 2, 1, -1))


def generalized_binomial(exponent, order):
    return Q(prod(exponent - j for j in range(order)), factorial(order))


@cache
def bump_moment(power, derivative=0):
    """Integral of x**power times the indicated derivative of (1-x*x)**8."""
    if power < derivative or (power-derivative) % 2:
        return Q(0)
    reduced = power-derivative
    # Move the derivative to the monomial, then integrate by beta recurrence.
    return (Q((-1)**derivative * prod(range(reduced+1, power+1)) * 2, reduced+1)
            * prod(Q(2*j, reduced+2*j+1) for j in range(1, 9)))


def kernel_expansion(radius, delay_power, transverse_order, axial_order):
    """Polynomial terms for R*delay**k/distance and its uniform remainder."""
    k = delay_power
    s_max = Q(2, (radius-1)**2)
    expansion = tuple(((-1)**(k-j)*comb(k, j), Q(j-1, 2)) for j in range(k+1))
    assert transverse_order >= k
    axial_extent = Q(1, radius-1) if k == 0 else (radius+1)**(k-1)
    error = radius * axial_extent * s_max**(transverse_order+1)/(1-s_max) * sum(
        abs(weight*generalized_binomial(exponent, transverse_order+1))
        for weight, exponent in expansion
    )
    terms = []
    for n in range(k, transverse_order+1):
        coefficient = sum(weight*generalized_binomial(exponent, n)
                          for weight, exponent in expansion)
        power = 2*n+1-k
        scale = Q(radius, radius**power) * coefficient
        axial = tuple(Q(comb(power+i-1, i), radius**i) for i in range(axial_order+1))
        tail_ratio = Q(power+axial_order+1, radius*(axial_order+2))
        assert tail_ratio < 1
        first_omitted = Q(comb(power+axial_order, axial_order+1), radius**(axial_order+1))
        error += abs(scale) * 2**n * first_omitted/(1-tail_ratio)
        terms.append((n, scale, axial))
    return terms, error


def integrated_kernel(polynomial, axial_derivative, transverse_derivative):
    total = Q(0)
    for n, scale, axial in polynomial:
        transverse = sum(
            comb(n, j) * bump_moment(2*j, transverse_derivative) * bump_moment(2*(n-j))
            for j in range(n+1)
        )
        longitudinal = sum(coefficient*bump_moment(i, axial_derivative)
                           for i, coefficient in enumerate(axial))
        total += scale * transverse * longitudinal
    return total


def bump_polynomials():
    polynomial = [Q(0)]*(DEGREE+1)
    for i in range(9):
        polynomial[2*i] = (-1)**i * comb(8, i)
    derivatives = []
    while polynomial:
        derivatives.append(tuple(polynomial))
        polynomial = [i*c for i, c in enumerate(polynomial) if i]
    return derivatives


def evaluate(polynomial, x):
    value = Q(0)
    for coefficient in reversed(polynomial):
        value = value*x + coefficient
    return value


def main():
    radius = 40
    phases = (Q(3, 32), Q(1, 8), Q(5, 32))
    weights = (Q(1, 2), Q(-1), Q(1, 3))
    jitter = Q(1, 10**6)
    argument_bound = Q(1, 6)
    assert 0 < min(phases)-jitter-Q(1, radius-1)
    assert max(phases)+jitter < argument_bound
    expansions = [kernel_expansion(radius, k, 16, 14) for k in range(DEGREE-1)]
    derivatives = bump_polynomials()
    all_weights = sum(map(abs, weights))
    assert bump_moment(0) == Q(65536, 109395)

    # A single coefficient for each time derivative offset, integrating the spatial cancellation.
    offsets = [Q(0)]*(DEGREE-1)
    for dx, dy, dt, factor in STRESS_TERMS:
        for k in range(DEGREE-1-dt):
            offsets[dt+k] += (Q((-1)**k*factor, factorial(k))
                              * integrated_kernel(expansions[k][0], dx, dy))

    def approximate(order):
        return -sum(
            coefficient*sum(w*evaluate(derivatives[order+offset], u)
                            for w, u in zip(weights, phases))
            for offset, coefficient in enumerate(offsets) if order+offset <= DEGREE
        ) / 2

    def score_remainder(order):
        spatial = tuple(sum(map(abs, row)) for row in derivatives[:4])
        temporal = tuple(sum(abs(value)*argument_bound**i for i, value in enumerate(row))
                         for row in derivatives)
        total = Q(0)
        for dx, dy, dt, factor in STRESS_TERMS:
            total += abs(factor)*spatial[dx]*spatial[dy] * sum(
                temporal[order+dt+k]*expansions[k][1]/factorial(k)
                for k in range(DEGREE+1-order-dt)
            )
        # Volume 8, tidal factor 1/2, and the absolute weights of the three taps.
        return 4*all_weights*total

    score = approximate(2)
    score_error = score_remainder(2)
    slope = approximate(3)
    slope_error = score_remainder(3) + sum(
        abs(approximate(3+j))*jitter**j/factorial(j) for j in range(1, DEGREE-2)
    )
    print(f"nominal center {float(score):.12f}, analytic remainder {float(score_error):.4g}")
    print(f"common-shift slope center {float(slope):.12f}, uniform radius {float(slope_error):.4g}")
    assert Q("97.932333828348") < score-score_error <= score+score_error < Q("97.932333828350")
    assert Q("276.02") < slope-slope_error <= slope+slope_error < Q("276.04")
    print("certified 97.932333828348 < continuum score < 97.932333828350 at R=40")
    print("certified 276.02 < signed phase slope < 276.04 and common jitter change <= 0.00027604")


if __name__ == "__main__":
    main()
