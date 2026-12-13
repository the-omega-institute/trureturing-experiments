"""Directed rational checks for the two closed double-zero exclusions."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
import json


def check_cofactors():
    """Check the squared weights before the signed Gram contribution."""
    indices = range(5)
    pairs = tuple(combinations(indices, 2))
    weights = {entry: Counter() for entry in product(indices, repeat=2)}
    crosses = []
    for rows, cols in product(pairs, repeat=2):
        terms = []
        for r, c in product(range(2), repeat=2):
            other = rows[1-r]
            if other == cols[1-c]:
                entry = (rows[r], cols[c])
                sign = (-1)**(r+c)
                terms.append((sign, entry))
                weights[entry][other] += sign**2
        if len(terms) == 2:
            i, j = rows
            assert rows == cols and terms == [(1, (i, i)), (1, (j, j))]
            crosses.append(rows)
    assert tuple(crosses) == pairs
    for (i, j), weight in weights.items():
        assert weight == Counter(k for k in indices if k not in {i, j})
    return {"minors": len(pairs)**2, "principal_cross_terms": len(crosses)}


def root_bounds(z):
    """Enclose a positive square root with explicit rational endpoints."""
    assert z > 0
    scale = 10**10
    n = isqrt((z.numerator * scale**2) // z.denominator)
    lower, upper = F(n, scale), F(n + 1, scale)
    assert 0 < lower and lower**2 <= z < upper**2
    return lower, upper


def check_box(head_radius, tail_radius, rounded_gap):
    delta, gamma = F(1, head_radius), F(1, tail_radius)
    eta, theta = delta**2, gamma**2
    tau_min, tau_max = F(1429, 100), F(15)
    m_min = tau_min / 5
    Y = 4 * (3 - m_min)
    C_G = 5 * Y / 4
    c = m_min - 2 - 2 * theta
    floor = c - Y
    g_floor = 1 - floor
    assert 0 < 2 * eta < floor < F(1, 2) < c < 1
    # N = tau - T and p = 8 + x - N = 10 + 2x + s - tau.
    # T > 2 gives p > -5. This further gives p < 0.
    assert tau_max == 15 and 12 + 2 * theta < tau_min
    weight_error = 16 * theta + 10 * max(eta - theta, 0)

    radius = 1 + F(3, 5) * delta
    rho = radius**2 - 1
    head_factor = radius * (radius + 1 - eta) / 2
    dilation_Q = (1 + eta / rho) / head_factor
    assert 0 < rho and 0 < head_factor
    dilation_at_floor = 8 * ((g_floor + rho) * dilation_Q - g_floor)
    a = 4 * eta / (2 - eta)
    R = 2 * (delta + gamma)

    root5_lower, _ = root_bounds(F(5))
    root_floor_lower, root_floor_upper = root_bounds(floor)
    _, root_g_upper = root_bounds(g_floor)
    base = tau_min - 20 + 2 * root5_lower
    f_lower = floor * (base + 4 * root_floor_lower - floor) + F(5, 8) * Y**2
    j_upper = floor * (a * root_floor_upper + 4 * delta * root_g_upper)
    fprime_lower = base + 6 * root_floor_lower - 2 * floor - F(5, 4) * Y
    jprime_upper = F(3, 2) * a + 4 * delta * (root_g_upper - floor / (2 * root_g_upper))
    intercept = (
        f_lower - j_upper - dilation_at_floor - 10 * (3 - m_min)**2
        - weight_error - 2 * R**2
    )
    slope = fprime_lower - jprime_upper + 8 * (dilation_Q - 1)
    low_slope = slope - 4 * (rho + eta) * C_G / (F(1, 2) - eta)
    assert low_slope > 0 and slope > 0
    low_gap = intercept - (8 * gamma)**2 * C_G / (4 * low_slope)

    split_u = F(1, 2) - floor
    # The positive slope of the high-side lower bound is tested by squaring.
    high_derivative_certificate = slope**2 * split_u - 4 * R**2 * C_G
    assert high_derivative_certificate > 0
    _, high_root_upper = root_bounds(C_G * split_u)
    high_gap = (
        intercept + slope * split_u - 4 * R * high_root_upper
        - 12 * eta**2 / (rho + eta)
    )
    assert min(low_gap, high_gap) > rounded_gap > 0
    return {
        "head_width": eta,
        "tail_width": theta,
        "middle_square_floor": floor,
        "rho": rho,
        "dilation_Q": dilation_Q,
        "root5_lower": root5_lower,
        "root_floor_lower": root_floor_lower,
        "root_floor_upper": root_floor_upper,
        "root_one_minus_floor_upper": root_g_upper,
        "root_at_split_upper": high_root_upper,
        "intercept_lower": intercept,
        "slope_lower": slope,
        "low_slope_lower": low_slope,
        "low_residual_lower": low_gap,
        "high_residual_lower": high_gap,
        "high_derivative_squared_certificate": high_derivative_certificate,
        "rounded_residual_lower": rounded_gap,
    }


assert [n*(n-1) - 4*n + 6 for n in range(6)] == [6, 2, 0, 0, 2, 6]
t_mean, t_second = F(1, 5), F(1, 15)
assert 15 * (t_mean - t_second) == 2 and 15 * t_second == 1
assert 15 * F(1, 24) == F(5, 8) and 15 * F(1, 30) == F(1, 2)
uniform = check_box(63, 63, F(7, 10000))
tail_extension = check_box(128, 23, F(1, 100))
print(json.dumps({
    "uniform": uniform,
    "tail_extension": tail_extension,
    "cofactors": check_cofactors(),
}, default=str, indent=2))
