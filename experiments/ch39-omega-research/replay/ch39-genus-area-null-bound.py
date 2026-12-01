"""Replay the genus-three constants and local Ricci contractions."""

import json
from fractions import Fraction as F
from itertools import product


def ricci(diagonal, first, second):
    """Compute Ricci from coordinate derivatives of a diagonal metric."""
    axes = range(len(diagonal))

    def dg(a, i, j):
        return first[i][a] if i == j else 0

    def ddg(a, b, i, j):
        return second[i][a][b] if i == j else 0

    connection = {}
    derivatives = {}
    for i, j, k in product(axes, repeat=3):
        denominator = 2 * diagonal[i]
        entry = (dg(j, i, k) + dg(k, i, j) - dg(i, j, k)) / denominator
        connection[i, j, k] = entry
        for a in axes:
            numerator = ddg(a, j, i, k) + ddg(a, k, i, j) - ddg(a, i, j, k)
            derivatives[a, i, j, k] = (numerator - 2 * dg(a, i, i) * entry) / denominator

    return tuple(
        tuple(
            sum(derivatives[i, i, j, k] - derivatives[k, i, j, i] for i in axes)
            + sum(
                connection[i, i, m] * connection[m, j, k]
                - connection[i, j, m] * connection[m, i, k]
                for i, m in product(axes, repeat=2)
            )
            for k in axes
        )
        for j in axes
    )


def warped_half_plane(f, gradient, hessian):
    """Use (dx²+dy²)/(4y²) at (0,1), with coordinate order x,y,t,z."""
    base_gradient = (0, -F(1, 2), 0, 0)
    zero_row = (0, 0, 0, 0)
    base_hessian = (zero_row, (0, F(3, 2), 0, 0), zero_row, zero_row)
    warp_gradient = tuple(2 * f * value for value in (*gradient, 0, 0))
    warp_hessian = tuple(
        tuple(
            2 * (gradient[i] * gradient[j] + f * hessian[i][j]) if i < 2 and j < 2 else 0
            for j in range(4)
        )
        for i in range(4)
    )
    return ricci(
        (F(1, 4), F(1, 4), -f**2, f**2),
        (base_gradient, base_gradient, tuple(-x for x in warp_gradient), warp_gradient),
        (base_hessian, base_hessian, tuple(tuple(-x for x in row) for row in warp_hessian),
         warp_hessian),
    )


def contract(tensor, vector):
    return sum(vector[i] * tensor[i][j] * vector[j] for i, j in product(range(4), repeat=2))


def optical_null(f, gradient, hessian, direction):
    """Compute K_o and Hess_o(1/f) independently in an isothermal chart."""
    reciprocal = 1 / f
    reciprocal_gradient = tuple(-entry / f**2 for entry in gradient)
    reciprocal_hessian = tuple(
        tuple(
            2 * gradient[i] * gradient[j] / f**3 - hessian[i][j] / f**2
            for j in range(2)
        )
        for i in range(2)
    )
    # g_o = exp(2 sigma)(dx²+dy²), sigma = -log(2y)-log(f).
    sigma_gradient = (-gradient[0] / f, -1 - gradient[1] / f)
    sigma_laplacian = 1 - sum(hessian[i][i] for i in range(2)) / f + sum(
        entry**2 for entry in gradient
    ) / f**2
    curvature = -4 * f**2 * sigma_laplacian
    e = tuple(2 * f * component for component in direction)
    covariant_hessian = sum(
        e[i] * e[j] * (
            reciprocal_hessian[i][j]
            - reciprocal_gradient[i] * sigma_gradient[j]
            - reciprocal_gradient[j] * sigma_gradient[i]
            + (i == j) * sum(p * s for p, s in zip(reciprocal_gradient, sigma_gradient))
        )
        for i, j in product(range(2), repeat=2)
    )
    return curvature + 2 * covariant_hessian / reciprocal


def check_curvature():
    zero_hessian = ((0, 0), (0, 0))
    for f in (F(1), F(3, 2), F(7, 3)):
        tensor = warped_half_plane(f, (0, 0), zero_hessian)
        assert contract(tensor, (2, 0, 1 / f, 0)) == -4
        assert contract(tensor, (2 * f, 0, 1, 0)) == -4 * f**2
        assert contract(tensor, (0, 0, 1 / f, 1 / f)) == 0

    # A smooth bump can have this strict maximum at the chosen point.
    f = F(3, 2)
    tensor = warped_half_plane(f, (0, 0), ((-4, 0), (0, -2)))
    q_at_maximum = (0, 2, 1 / f, 0)
    k_at_maximum = (0, 2 * f, 1, 0)
    peak_q = contract(tensor, q_at_maximum)
    peak_k = contract(tensor, k_at_maximum)
    assert peak_q == -F(28, 3) and peak_q <= -4
    assert peak_k == -21 and peak_k <= -4 * f**2

    # Off the critical set, include mixed Hessian and gradient terms.
    gradient = (F(1, 3), -F(2, 5))
    hessian = ((F(7, 4), F(1, 2)), (F(1, 2), -F(3, 4)))
    tensor = warped_half_plane(f, gradient, hessian)
    directions = ((F(1), F(0)), (F(0), F(1)), (F(3, 5), F(4, 5)))
    for x, y in directions:
        base_hess_xx = hessian[0][0] - gradient[1]
        base_hess_yy = hessian[1][1] + gradient[1]
        base_hess_xy = hessian[0][1] + gradient[0]
        directional_hessian = 4 * (base_hess_xx * x**2 + 2 * base_hess_xy * x * y
                                   + base_hess_yy * y**2)
        laplacian = 4 * (base_hess_xx + base_hess_yy)
        gradient_squared = 4 * sum(value**2 for value in gradient)
        expected = -4 + (laplacian - 2 * directional_hessian) / f + gradient_squared / f**2
        assert contract(tensor, (2 * x, 2 * y, 1 / f, 0)) == expected
        optical_value = optical_null(f, gradient, hessian, (x, y))
        assert contract(tensor, (2 * f * x, 2 * f * y, 1, 0)) == optical_value
        assert optical_value == f**2 * expected
        mixed = (F(6, 5) * x, F(6, 5) * y, 1 / f, F(4, 5) / f)
        assert contract(tensor, mixed) == F(9, 25) * expected

    return {
        "maximum_jet_q": str(peak_q), "maximum_jet_k": str(peak_k),
        "optical_null_contractions_checked": len(directions),
    }


def comparison_factors(ratio):
    c1 = (ratio + 1 / ratio) / 2
    c2 = (ratio**2 + ratio**-2) / 2
    cu = max(F(1), (ratio**2 + ratio**-4) / 2)
    return 1 / (2 * c1**2), 1 / c2**2, F(1, 2), 1 / cu**2


def check_area_bounds():
    chi = 3 * 0 - 2 * (3 - 1)
    genus = 1 - chi // 2
    h_over_pi = 4 * (genus - 1)
    physical_area_over_pi = F(-2 * chi, 4)
    assert (chi, genus, h_over_pi, physical_area_over_pi) == (-4, 3, 8, 2)

    factors = comparison_factors(F(1))
    assert factors == (F(1, 2), 1, F(1, 2), 1)
    for f in (F(1), F(3, 2), F(7, 3)):
        optical_area_over_pi = physical_area_over_pi / f**2
        entropy_squared = 4 * f**2
        assert entropy_squared * optical_area_over_pi == h_over_pi
        assert tuple(h_over_pi / optical_area_over_pi * x for x in factors[:2]) == (
            2 * f**2, 4 * f**2,
        )
        assert tuple(h_over_pi / (optical_area_over_pi * f**2) * x for x in factors[2:]) == (2, 4)
        scale = F(7, 3)
        rescaled_area = physical_area_over_pi / (f / scale)**2
        assert rescaled_area == scale**2 * optical_area_over_pi
        assert h_over_pi / rescaled_area == entropy_squared / scale**2
        assert h_over_pi / (rescaled_area * (f / scale)**2) == 4

    near = comparison_factors(F(6, 5))
    wide = comparison_factors(F(2))
    assert near[1] > near[0] and near[3] == 1 and near[3] == 2 * near[2]
    assert wide[1] < wide[0] and wide[3] < wide[2]
    assert F(4, 8) == F(1, 2)  # NEC magnitude in units of c^4/(pi G ell^2).

    # Check scalar identities and signs in the two energy comparisons.
    for numerator in range(5, 16):
        ratio = F(numerator, 5)
        c1 = (ratio + 1 / ratio) / 2
        c2 = (ratio**2 + ratio**-2) / 2
        assert c2 == 2 * c1**2 - 1
        assert ratio**2 + ratio**-4 - 2 == (
            (ratio**2 - 1) * (ratio**4 - ratio**2 - 1) / ratio**4
        )
        for index in range(11):
            x = 1 + F(index, 10) * (ratio - 1)
            assert x**4 / ratio**2 + ratio**2 / x**4 <= 2 * c2
            assert x**2 + x**-4 <= max(2, ratio**2 + ratio**-4)

    comparison = {
        str(ratio): tuple(str(value) for value in comparison_factors(ratio))
        for ratio in (F(1), F(6, 5), F(2))
    }
    return {
        "genus": genus,
        "euler_characteristic": chi,
        "physical_area_over_pi": str(physical_area_over_pi),
        "minimum_entropy_squared_times_area_over_pi": h_over_pi,
        "constant_warp_observer_deficit": 4,
        "factors_t3_t2_u3_u2": comparison,
    }


if __name__ == "__main__":
    print(json.dumps({**check_curvature(), **check_area_bounds()}, sort_keys=True))
