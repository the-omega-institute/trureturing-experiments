"""Exact arithmetic for the rank-five complex affine interval and slope bound."""

from fractions import Fraction as Q
import json


def verify_slope_bound():
    gamma, eta, mu = Q(67, 125), Q(23, 40), Q(217, 250)
    theta = 1 / (5 * gamma)
    k = 1 + 2 * eta + mu
    lower, upper = Q(6909, 5000), Q(711, 500)
    sqrt6_bound = (9 * upper - 3) / 4
    assert sqrt6_bound > 0
    sqrt6_margin = sqrt6_bound**2 - 6
    assert sqrt6_margin == Q(201, 4000000) > 0
    quadratic = eta * (1 + theta**2) - k * theta
    assert quadratic == Q(-10573, 22445)

    def determinant(m):
        a, c = m + Q(1, 2), m * theta - Q(1, 2)
        return (a*a + eta) * (c*c + eta) - (a*c + k/2)**2

    endpoints = determinant(lower), determinant(upper)
    assert endpoints == (Q(716918587, 561125000000), Q(3926077, 5611250000))
    cost = Q(5, 8) + 5 * eta / 2
    budget = Q(24, 25) + 4 * gamma**2 - 2 * gamma * (9 * lower - 3) / 5
    lhs = mu * gamma * (lower - 1)
    rhs = cost * budget
    surplus = lhs - rhs
    assert surplus == Q(79579, 625000000)
    slope_of_surplus = mu * gamma + cost * 18 * gamma / 5
    assert slope_of_surplus > 0
    assert 5 + 25 * lower == Q(7909, 200)

    # Compare all physical optimizers with the lambda_max threshold.
    spectral = Q(32, 25)**2/5 + Q(37, 50)**2 + (1 + Q(32, 25) - Q(37, 50))**2/19
    assert spectral == Q(59381, 59375) > 1
    assert (Q(1, 25) + Q(2, 875)) / (25 * Q(2, 875)) == Q(37, 50)
    assert (4 * Q(32, 25) - 1)**2 < 17
    return {
        "sqrt6_square_margin": sqrt6_margin, "theta": theta, "k": k,
        "determinant_quadratic_coefficient": quadratic,
        "determinant_at_m_star": endpoints[0], "determinant_at_711_over_500": endpoints[1],
        "K_at_m_star": budget, "cost": cost, "lhs_at_m_star": lhs, "rhs_at_m_star": rhs,
        "contradiction_surplus": surplus, "surplus_derivative": slope_of_surplus,
        "spectral_test_margin": spectral - 1,
    }


if __name__ == "__main__":
    print(json.dumps(verify_slope_bound(), default=str, indent=2))
