"""Recompute the finite rational checks for the off-graph SU(5) construction."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
import json


PAIRS = tuple(combinations(range(4), 2))
BASIS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
INVERSE_METRIC = tuple(tuple(1 + int(i == j) for j in range(4)) for i in range(4))


def sign(indices):
    return (-1) ** sum(i > j for i, j in combinations(indices, 2))


def flux_certificate():
    integer_metric = tuple(tuple(5 * int(i == j) - 1 for j in range(4)) for i in range(4))
    assert all(
        sum(integer_metric[i][k] * INVERSE_METRIC[k][j] for k in range(4)) == 5 * (i == j)
        for i, j in product(range(4), repeat=2)
    )
    determinant = 0
    for column_order in permutations(range(4)):
        term = sign(column_order)
        for row, column in enumerate(column_order):
            term *= integer_metric[row][column]
        determinant += term
    assert Q(determinant, 5**4) == Q(1, 5)

    short = (1, 0, 0, 0, 0, 0)
    long = (0, 1, -1, 1, -1, 3)
    flux = (short, long, tuple(-a - b for a, b in zip(short, long)),
            short, tuple(-a for a in short))
    assert all(sum(column) == 0 for column in zip(*flux))
    energies = []
    indices = []
    for f in flux:
        energies.append(sum(
            fij * fkl * (
                INVERSE_METRIC[i][k] * INVERSE_METRIC[j][l]
                - INVERSE_METRIC[i][l] * INVERSE_METRIC[j][k]
            )
            for (i, j), fij in zip(PAIRS, f)
            for (k, l), fkl in zip(PAIRS, f)
        ))
        a, b, c, d, e, h = f
        indices.append(a*h - b*e + c*d)
    assert energies == [3, 15, 18, 3, 3]
    assert indices == [0, 0, 3, 0, 0]
    return {
        "determinant": str(Q(determinant, 5**4)),
        "line_energies": energies,
        "reference_energy": sum(energies),
        "line_indices": indices,
        "reference_index": sum(indices),
    }


def distance_to_grid(value, subdivision):
    residue = (subdivision * value) % 1
    return min(residue, 1 - residue) / subdivision


def graph_certificate():
    subdivision = 2
    rho_max = Q(1, 4096)
    # For every linear functional below, its squared dual norm is 2.
    # A point in a lifted ball of radius 4*rho has functional displacement < 8*rho.
    difference = (1, -1, 0, 0)
    for covector in (*BASIS, difference):
        dual_norm_squared = sum(
            covector[i] * INVERSE_METRIC[i][j] * covector[j]
            for i, j in product(range(4), repeat=2)
        )
        assert dual_norm_squared == 2 < 4
    # G0 has smallest eigenvalue 1/5. Every nonzero period has length
    # at least 1/sqrt(5), hence the injectivity radius is greater than 1/6.
    assert Q(1, 5) > Q(1, 9) and 4 * rho_max < Q(1, 6)
    centers = [
        (Q(1, 8), Q(3, 8), Q(1, 8) + Q(i, 64), Q(1, 8))
        for i in range(8)
    ]
    edge_lower_bounds = []
    for center in centers:
        # A coordinate edge has three constant coordinates in (1/N)Z,
        # even on a period crossing. The fifth direction keeps x0-x1 fixed.
        axis_bounds = [
            max(distance_to_grid(center[j], subdivision) for j in range(4) if j != i)
            for i in range(4)
        ]
        fifth_bound = distance_to_grid(center[0] - center[1], subdivision)
        edge_lower_bounds.append(min(*axis_bounds, fifth_bound))
    assert min(edge_lower_bounds) == Q(1, 8) > 8 * rho_max

    separations = [distance_to_grid(a[2] - b[2], 1) for a, b in combinations(centers, 2)]
    assert min(separations) == Q(1, 64) > 16 * rho_max
    return {
        "half_grid_positive_edges": 5 * subdivision**4,
        "centers": [[str(coordinate) for coordinate in center] for center in centers],
        "cutoff_radius_rho_max_for_geometry": str(rho_max),
        "edge_test_functional_gap_lower": str(min(edge_lower_bounds)),
        "center_test_functional_separation_lower": str(min(separations)),
    }


def quaternion_product(left, right):
    """Multiply signed unit quaternions encoded as ±1, ±2, ±3, ±4."""
    table = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    scalar = (-1 if left < 0 else 1) * (-1 if right < 0 else 1)
    return scalar * table[abs(left) - 1][abs(right) - 1]


def quaternion_trace(unit):
    return 2 * unit if abs(unit) == 1 else 0


def bubble_certificate():
    imaginary_units = (2, 3, 4)
    wedge_trace = sum(
        sign(order) * quaternion_trace(quaternion_product(quaternion_product(*order[:2]), order[2]))
        for order in permutations(imaginary_units)
    )
    assert wedge_trace == -12
    sphere_trace_over_pi_squared = 2 * wedge_trace
    radial_topological_factor = 2 * (Q(1, 3) - Q(1, 2))
    index_for_degree_one = -sphere_trace_over_pi_squared * radial_topological_factor / 8
    assert index_for_degree_one == -1
    assert all(quaternion_trace(quaternion_product(unit, unit)) == -2 for unit in imaginary_units)
    # Each of the six independent components has coefficient
    # 2*lambda^2/(r^2+lambda^2)^2 and a unit of negative trace square 2.
    norm_coefficient = 6 * 2**2 * 2
    density_coefficient = Q(2 * norm_coefficient, 2**2)
    assert density_coefficient == 24

    # t = r^2/lambda^2. The tail primitive is
    # 6/(1+t)^2 - 4/(1+t)^3. Verify its negative derivative
    # over the common denominator (1+t)^4, by its coefficients.
    assert (2*6 - 3*4, 2*6) == (0, density_coefficient / 2)
    integral = Q(6) - Q(4)
    assert integral == 2
    # Substituting t=1/x, x=(lambda/rho)^2, gives
    # 2*x^2*(3+x)/(1+x)^3. The tail bound subtracts the numerator
    # from 6*x^2*(1+x)^3. After factoring x^2 its coefficients are nonnegative.
    tail_gap_coefficients = [6-6, 18-2, 18, 6]
    assert all(coefficient >= 0 for coefficient in tail_gap_coefficients)
    return {
        "trace_theta_cubed_per_sphere_volume": wedge_trace,
        "degree_plus_one_index_delta": int(index_for_degree_one),
        "degree_minus_one_index_delta": int(-index_for_degree_one),
        "physical_curvature_norm_squared_radial_coefficient": norm_coefficient,
        "normalized_riemann_energy_radial_coefficient": int(density_coefficient),
        "normalized_riemann_energy_one_charge": int(integral),
        "normalized_riemann_tail_bound": "6*(lambda/rho)^4",
        "normalized_haar_energy_one_charge": "2*sqrt(5)",
        "physical_riemann_energy_one_charge": "8*pi^2",
    }


def cutoff_certificate():
    # Monomials are lambda^a * rho^b. A product adds the two exponent pairs.
    def multiply(left, right):
        return tuple(a + b for a, b in zip(left, right))

    potential, gradient, hessian = ((2, -3 - j) for j in range(3))
    curvature = [gradient, multiply(potential, potential)]
    residual = [hessian, multiply(potential, gradient), multiply(potential, curvature[1])]
    shell_energy = sorted({
        multiply(multiply(lhs, rhs), (0, 4)) for lhs in curvature for rhs in curvature
    })
    shell_residual = [multiply(term, (0, 2)) for term in residual]
    assert shell_energy == [(4, -4), (6, -6), (8, -8)]
    assert shell_residual == [(2, -3), (4, -5), (6, -7)]
    energy_orders = [2*a + b for a, b in shell_energy]
    residual_orders = [2*a + b for a, b in shell_residual]
    assert energy_orders == [4, 6, 8] and residual_orders == [1, 3, 5]
    return {
        "lambda": "rho^2",
        "normalized_background_energy_error_order": 4,
        "normalized_background_L2_residual_order": 1,
        "normalized_bubble_shell_energy_orders": energy_orders,
        "normalized_bubble_shell_L2_residual_orders": residual_orders,
    }


def multi_bubble_certificate(reference_energy, reference_index):
    lower, upper = Q(20, 9), Q(9, 4)
    assert lower**2 < 5 < upper**2
    cap = 82
    guaranteed = 8
    assert reference_energy + 2 * upper * guaranteed == 78 < cap
    assert reference_energy + 2 * lower * (guaranteed + 1) == cap
    reachable = set()
    for k in range(guaranteed + 1):
        from_exactly_k = {
            reference_index + sum(signs) for signs in product((-1, 1), repeat=k)
        }
        assert from_exactly_k == set(range(reference_index - k, reference_index + k + 1, 2))
        reachable.update(from_exactly_k)
    endpoints = [reference_index - guaranteed, reference_index + guaranteed]
    assert reachable == set(range(endpoints[0], endpoints[1] + 1))
    return {
        "sqrt5_strict_rational_bounds": [str(lower), str(upper)],
        "energy_cap": cap,
        "single_bubble_limit": f"{reference_energy}+2*sqrt(5)",
        "single_bubble_indices": [reference_index-1, reference_index+1],
        "guaranteed_bubble_count": guaranteed,
        "guaranteed_index_interval_inclusive": endpoints,
        "indices_with_exactly_eight_bubbles": sorted(from_exactly_k),
        "eight_bubble_limit_strictly_below": 78,
        "nine_bubble_limit_strictly_above": cap,
    }


def certificate():
    background = flux_certificate()
    return {
        "public_baseline": "d94ab855c99fab8971faa754b5e2d63636e21bea",
        "background": background,
        "half_grid_geometry": graph_certificate(),
        "unit_bubble": bubble_certificate(),
        "cutoff_powers": cutoff_certificate(),
        "multi_bubble": multi_bubble_certificate(
            background["reference_energy"], background["reference_index"]
        ),
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2, sort_keys=True))
