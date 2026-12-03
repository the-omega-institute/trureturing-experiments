"""Exact local checks for the eight-dimensional vortex-gravity obstruction."""

from fractions import Fraction as Q
from itertools import combinations
import json
from math import factorial, prod


def check(actual, expected):
    if actual != expected:
        raise ValueError(f"got {actual!r}, expected {expected!r}")
    return actual


def ricci_diagonal_metric(signs, gradients, hessians):
    """Ricci at the origin for g_ii = signs[i] exp(2 u_i) with u_i(0)=0."""
    axes = range(len(signs))

    def numerator(i, j, k):
        return (
            (gradients[i][j] if i == k else 0)
            + (gradients[i][k] if i == j else 0)
            - (signs[i] * signs[j] * gradients[j][i] if j == k else 0)
        )

    def derivative(a, i, j, k):
        # Differentiating g^ii is included through derivatives of u_j-u_i.
        return (
            (hessians[i].get((a, j), 0) if i == k else 0)
            + (hessians[i].get((a, k), 0) if i == j else 0)
            - (signs[i] * signs[j] * (
                hessians[j].get((a, i), 0)
                + 2 * (gradients[j][a] - gradients[i][a]) * gradients[j][i]
            ) if j == k else 0)
        )

    gamma = {(i, j, k): numerator(i, j, k) for i in axes for j in axes for k in axes}
    return [[
        sum(derivative(i, i, j, k) - derivative(k, i, j, i) for i in axes)
        + sum(
            gamma[i, i, a] * gamma[a, j, k] - gamma[i, k, a] * gamma[a, j, i]
            for i in axes for a in axes
        )
        for k in axes
    ] for j in axes]


def curvature_checks():
    basis = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    zero = (0,) * 4
    gradients = [zero, *basis, *[
        tuple(a + b for a, b in zip(basis[i], basis[j]))
        for i, j in combinations(range(4), 2)
    ]]
    hessians = [{}]
    for i in range(4):
        for j in range(i, 4):
            hessians.append({(i, j): 1, (j, i): 1})

    outer_signs = (-1, 1, 1, 1)
    inner_signs = (1,) * 4
    # Nonzero independent source curvature in each factor.
    outer_curvature = {(i, i): 2 * sign for i, sign in enumerate(outer_signs)}
    inner_curvature = {(i, i): -3 for i in range(4)}
    ric_outer = ricci_diagonal_metric(outer_signs, [zero] * 4, [outer_curvature] * 4)
    ric_inner = ricci_diagonal_metric(inner_signs, [zero] * 4, [inner_curvature] * 4)
    lambda_outer = check(ric_outer[1][1], -12)
    scalar_inner = check(sum(ric_inner[i][i] for i in range(4)), 72)
    # The formulas at a normal-coordinate point are linear in the Hessian
    # and quadratic in the gradient. Basis vectors and pair sums test all terms.
    for gradient in gradients:
        norm = sum(value**2 for value in gradient)
        for hessian in hessians:
            laplacian = sum(hessian.get((i, i), 0) for i in range(4))
            shifted = {(i + 4, j + 4): value for (i, j), value in hessian.items()}
            warp_ricci = ricci_diagonal_metric(
                outer_signs + inner_signs, [(0,) * 4 + gradient] * 4 + [(0,) * 8] * 4,
                [outer_curvature | shifted] * 4
                + [{(i + 4, j + 4): value for (i, j), value in inner_curvature.items()}] * 4,
            )
            check(sum(outer_signs[i] * warp_ricci[i][i] for i in range(4)) / Q(4),
                  lambda_outer - laplacian - 4 * norm)
            for i in range(4):
                for j in range(4):
                    check(warp_ricci[i + 4][j + 4],
                          ric_inner[i][j] - 4 * (hessian.get((i, j), 0) + gradient[i] * gradient[j]))
                    check(warp_ricci[i][j + 4], 0)
            conformal_ricci = ricci_diagonal_metric(
                inner_signs, [tuple(Q(2, 3) * a for a in gradient)] * 4,
                [{ij: inner_curvature.get(ij, 0) + Q(2, 3) * hessian.get(ij, 0)
                  for ij in inner_curvature.keys() | hessian.keys()}] * 4,
            )
            check(sum(conformal_ricci[i][i] for i in range(4)),
                  scalar_inner - 4 * laplacian - Q(8, 3) * norm)
    return len(gradients) * len(hessians)


def stress_checks():
    # Independent outer/inner Weyl weights of dV times each energy density.
    # Each weight is a directional derivative of the densitized Lagrangian.
    matter = {"rho": (4, 0), "Higgs_kinetic": (4, 2), "potential": (4, 4)}
    output = {}
    for name, (outer_weight, inner_weight) in matter.items():
        trace = -outer_weight - inner_weight
        output[name] = {
            "stress_trace": trace,
            "external_ricci_coefficient": str(-Q(outer_weight, 4) - Q(trace, 6)),
            "internal_ricci_trace_coefficient": str(-inner_weight - Q(4 * trace, 6)),
        }
    # Move the bare term to the source side, where its full trace is -8.
    external_cosmological = -1 - Q(-8, 6)
    output["bare_cosmological_constant"] = {
        "external_ricci_coefficient": str(external_cosmological),
        "internal_ricci_trace_coefficient": str(4 * external_cosmological),
    }
    return check(output, {
        "rho": {"stress_trace": -4, "external_ricci_coefficient": "-1/3",
                "internal_ricci_trace_coefficient": "8/3"},
        "Higgs_kinetic": {"stress_trace": -6, "external_ricci_coefficient": "0",
                          "internal_ricci_trace_coefficient": "2"},
        "potential": {"stress_trace": -8, "external_ricci_coefficient": "1/3",
                      "internal_ricci_trace_coefficient": "4/3"},
        "bare_cosmological_constant": {"external_ricci_coefficient": "1/3",
                                       "internal_ricci_trace_coefficient": "4/3"},
    })


def flux_and_bps_checks():
    # f1,f2 are eigenvalues of a real (1,1) two-form in a unitary frame.
    # Polarization checks all symmetric quadratic coefficients.
    for f1, f2 in ((1, 0), (0, 1), (1, 1), (2, -3)):
        e_squared = 7
        rho = Q(f1**2 + f2**2, 2 * e_squared)
        potential = Q((f1 + f2)**2, 2 * e_squared)
        density = 2 * f1 * f2
        check(potential - rho, Q(density, 2 * e_squared))

    periods = (1, 3)
    charge_three = tuple(3 * period for period in periods)
    check(2 * prod(charge_three), 54)
    for n in (1, 2, 11):
        components = [Q(period, n**2) for period in periods]
        check([component * n**2 for component in components], list(periods))
        check(prod(components) * n**4, 3)

    # h-volume 3 with areas (1,3). Set the common 2*pi factor and e^2 to one.
    eigenvalues = (Q(charge_three[0]), Q(charge_three[1], 3))
    check(eigenvalues[0], eigenvalues[1])
    energy = sum(value**2 for value in eigenvalues) / 2
    mu = -3 * energy  # Lambda_8/kappa_8 for the BPS s=0 endpoint.
    check(mu + 2 * energy + energy, 0)
    check((mu + energy - energy) / 3, -energy)

    # With each order-r row divided by c^r, the squared norm jet has
    # determinant prod(1/r!) in the (0,1,2,3) derivative orders.
    determinant = prod(Q(1, factorial(r)) for r in range(4))
    return {
        "flux_periods_B": list(periods),
        "flux_periods_L": list(charge_three),
        "c1_L_squared": 2 * prod(charge_three),
        "twisted_dirac_index": prod(periods),
        "F_wedge_F_integral_in_units_4pi_squared": 2 * prod(charge_three),
        "zero_Higgs_selfdual_rho_at_volume_3_in_units_4pi_squared_over_e_squared": str(energy),
        "jet_determinant_in_units_c_to_the_6": str(check(determinant, Q(1, 12))),
    }


if __name__ == "__main__":
    print(json.dumps({
        "normal_coordinate_jet_cases": curvature_checks(),
        "trace_reversal": stress_checks(),
        "flux_and_bps": flux_and_bps_checks(),
    }, indent=2))
