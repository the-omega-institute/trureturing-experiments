"""Exact scalar certification for the unrestricted complex rank-five slope."""

from fractions import Fraction as Q
from json import dumps
from math import isqrt

SCALE = 10**15
c = Q(26683, 50000)
k = (1 + 5*c)/2
a = k - 1
alpha = 1 - 2*k/5
weight_d = 4*k*k/25
budget_derivative = 2*c + 8*k*k/25


def sqrt_bounds(x):
    """Return directed rational bounds for a nonnegative square root."""
    assert x >= 0
    floor = isqrt(x.numerator * SCALE**2 // x.denominator)
    low, high = Q(floor, SCALE), Q(floor + 1, SCALE)
    assert low**2 <= x < high**2
    return low, high


def budget(m):
    return Q(24, 25) + 4*c*c - 2*c*(m + Q(1, 5)) - 8*k*k*(m - 1)/25


def coefficients(slope):
    target = (slope - 5)/25
    K = budget(target)
    upper_m = target + K/budget_derivative
    q = (target - 1)/5
    w = 2*k*k/5 + Q(2, 5)*a*(2*target - a)
    v_high = (upper_m - 1)/5 + K/(10*weight_d)
    e_high = sqrt_bounds(K/w)[1]
    r_high = (e_high + sqrt_bounds(e_high**2 + 4*v_high)[1])/2
    marginal_high = sqrt_bounds(r_high**2 + K/2)[1]
    assert 0 < a < target < upper_m < Q(691, 500)

    # A1 uses the d coefficient at both audited slopes.
    A1 = c*c/(60*weight_d)
    assert Q(4, 150)*(Q(1, 5) + Q(33, 100)*marginal_high) < A1
    mixing = 1 + a/(2*target - a)
    local = tuple(
        (Q(7, 5) + 2*root*marginal_high)/210
        for root in sqrt_bounds(Q(12, 25))
    )
    A_low, A_high = (A1 + Q(4, 5)*value*mixing for value in local)

    B_low = c*sqrt_bounds(local[0])[0]
    B_high = c*sqrt_bounds(local[1])[1]
    D_sq = alpha**2 * (1 + Q(5, 3)*q)**2 / (840*(1 + Q(5, 6)*q))
    D_low, D_high = sqrt_bounds(D_sq)
    L0_sq = alpha**2*q*(1 + Q(5, 6)*q)/210

    H_low = A_low + (B_low + D_low)**2/w
    H_high = A_high + (B_high + D_high)**2/w
    return K, w, q, L0_sq, H_low, H_high, A_high, B_high, marginal_high


def verify():
    # Beta(1,4) moments through degree three and the two-node enclosure.
    moments = (Q(1), Q(1, 5), Q(1, 15), Q(1, 35))
    for i in (0, 1):
        assert moments[i + 2] - Q(4, 7)*moments[i + 1] + moments[i]/21 == 0

    def node_polynomial(z):
        return z*z - Q(4, 7)*z + Q(1, 21)

    assert node_polynomial(Q(1, 10)) > 0
    assert node_polynomial(Q(1, 5)) < 0
    assert node_polynomial(Q(19, 40)) > 0
    assert sum((p - Q(1, 5))**2 for p in (Q(19, 40), Q(9, 40), Q(1, 10),
                                         Q(1, 10), Q(1, 10))) == Q(17, 160)

    slope = Q("39.5279")
    K, w, _, L0_sq, _, H, _, _, marginal = coefficients(slope)
    surplus = L0_sq - K*H
    assert surplus > Q(22, 10**9)
    assert K < Q(134, 100000)
    assert marginal < Q(2912, 10000)
    target = (slope - 5)/25
    a_upper = a/target
    assert a_upper < Q(61, 100)
    assert a/(target + K/budget_derivative) > Q(3, 5)
    u_norm_upper = sqrt_bounds(K/Q(21, 25))[1]
    assert target/5 > u_norm_upper
    assert Q(691, 500)/5 + u_norm_upper < Q(1, 3)
    assert 4*Q(1, 3)*Q(37, 50)/(Q(1, 3)+Q(37, 50)) == Q(148, 161)

    weaker_certificate_point = Q("39.5278")
    K2, w2, q2, L2_sq, H2_low, H2, A2, B2, _ = coefficients(weaker_certificate_point)
    gap_low, gap_high = L2_sq - K2*H2, L2_sq - K2*H2_low
    assert Q(-155, 10**9) < gap_low <= gap_high < Q(-153, 10**9)

    # A feasible scalar budget split that also defeats the exact nonlinear
    # r(e) lower bound, with the upper coefficients frozen as in the proof.
    error = Q(19, 2500)
    residual = K2 - w2*error**2
    assert residual > 0
    r_upper = (sqrt_bounds(error**2 + 4*q2)[1] - error)/2
    variance_lower_upper = alpha**2*r_upper**2*(1 + Q(5, 6)*r_upper**2)/210
    scalar_upper_lower = (sqrt_bounds(A2*residual)[0] + B2*error)**2
    assert scalar_upper_lower - variance_lower_upper > Q(14, 10**8)
    decay_low = (L0_sq - L2_sq)/(slope - weaker_certificate_point) + budget_derivative*H2_low/25
    decay_high = (L0_sq - L2_sq)/(slope - weaker_certificate_point) + budget_derivative*H2/25
    assert Q(175, 100000) < decay_low <= decay_high < Q(177, 100000)

    return {
        "strict_slope_bound": slope,
        "excluded_m": target,
        "c": c,
        "budget_at_target": K,
        "variance_tangent_constant_squared": L0_sq,
        "certified_surplus_lower": Q(22, 10**9),
        "frozen_certificate_gap_at_39_5278_between": [Q(-155, 10**9), Q(-153, 10**9)],
        "exact_nonlinear_relaxation_deficit_at_39_5278_exceeds": Q(14, 10**8),
        "frozen_certificate_decay_per_slope_unit_between": [Q(175, 100000), Q(177, 100000)],
    }


if __name__ == "__main__":
    print(dumps(verify(), default=str, indent=2))
