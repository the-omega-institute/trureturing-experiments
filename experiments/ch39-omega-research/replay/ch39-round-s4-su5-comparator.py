"""Exact finite checks for the round S4 SU(5) comparator."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
import json


def require(condition, claim):
    if not condition:
        raise ValueError(claim)


def squared_weights(dim):
    return sum(weight * weight for weight in range(1 - dim, dim, 2))


def classify():
    irreps = [(a, b) for a in range(1, 6) for b in range(1, 6) if a * b <= 5]
    rows = []
    for length in range(1, 6):
        for blocks in combinations_with_replacement(irreps, length):
            if sum(a * b for a, b in blocks) != 5:
                continue
            # The mixed (2,2) kernel vanishes by the parallel-section test in the note.
            positive = sum(squared_weights(a) // 2 for a, b in blocks if b == 1)
            negative = sum(squared_weights(b) // 2 for a, b in blocks if a == 1)
            plus_trace = sum(b * squared_weights(a) for a, b in blocks) // 2
            minus_trace = sum(a * squared_weights(b) for a, b in blocks) // 2
            index = plus_trace - minus_trace
            require(index == positive - negative, "Chern character versus chiral kernels")
            rows.append({
                "blocks": blocks,
                "index": index,
                "internal_kernels_complex": [positive, negative],
                "trace_multipliers": [plus_trace, minus_trace],
            })
    require(len(rows) == 17, "rank-five multiset census")
    indices = sorted({row["index"] for row in rows})
    require(indices == [-20, -10, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 10, 20],
            "possible indices")
    north = [row for row in rows if row["index"] == 3]
    south = [row for row in rows if row["index"] == -3]
    require(len(north) == len(south) == 1, "uniqueness at either orientation")
    require(north[0]["blocks"] == ((1, 2), (3, 1)), "positive index block type")
    require(north[0]["internal_kernels_complex"] == [4, 1], "positive index kernels")
    require(south[0]["internal_kernels_complex"] == [1, 4], "negative index kernels")
    return rows, indices, north[0]


def split_connection_checks():
    # Use x^(n-i)y^i in Sym^n C^2. The four terms below compute
    # 2 J_W dot J_T, since an orthonormal Spin(4) factor has sqrt(2) J.
    # The two-term vector is highest weight for n+1-2 = n-1.
    contractions = []
    for n in (2, 1):
        target = {(0, 1): Q(1), (1, 0): Q(-1)}
        image = {term: Q(0) for term in target}
        for (i, j), coefficient in target.items():
            image[i, j] += coefficient * Q((n - 2 * i) * (1 - 2 * j), 2)
            if i > 0 and j == 0:
                image[i - 1, 1] += coefficient * i
            if i < n and j == 1:
                image[i + 1, 0] += coefficient * (n - i)
        value = image[0, 1]
        require(image == {term: value * coeff for term, coeff in target.items()},
                "curvature contraction on the explicit highest-weight vector")
        contractions.append(-value)  # Convert Hermitian J to skew generators.

    spin5_spinor_casimir = 10 * Q(1, 4)
    isotropy_doublet_casimir = 6 * Q(1, 4)
    rough = spin5_spinor_casimir - isotropy_doublet_casimir
    direct = rough + 3 - 2 * sum(contractions)
    offdiag_casimir = 2 * (Q(2) + Q(3, 4))
    require(direct == spin5_spinor_casimir - offdiag_casimir == -3,
            "local Hessian versus Casimir Hessian")

    spin5_spinor_types = {(2, 1), (1, 2)}
    one_form_types = {(2, 1), (2, 3), (4, 1), (4, 3)}
    require(spin5_spinor_types & one_form_types == {(2, 1)}, "one copy in one-forms")
    require((3, 2) not in spin5_spinor_types, "no copy in gauge parameters")
    return {
        "complex_multiplicity_in_offdiag_one_forms": 4,
        "curvature_contractions_times_r_squared": [str(value) for value in contractions],
        "mass_squared_times_r_squared": str(direct),
        "real_modes_exhibited": 8,
        "rough_laplacian_times_r_squared": str(rough),
    }


def radial_checks(trace_multipliers):
    energy_coefficients = [6 * Q(1, 2) * k for k in trace_multipliers]
    require(energy_coefficients == [12, 3], "full fundamental SU(5) trace")
    # Scale by alpha = 15 kappa_8 / g_8^2. Work in units alpha = 1.
    endpoint_min, endpoint_max = Q(1, 3), Q(4, 9)
    example_x = Q(2, 5)
    rows = []
    for x in (endpoint_min, example_x, endpoint_max):
        bare = (9 * x - 2) / x**2
        curvature = (bare - 1 / x**2) / 9
        coefficients = (bare, -6 / x, 1 / x**2)
        exponents = (-4, -6, -8)
        potential, first, second = (
            sum(coefficient * exponent**order
                for coefficient, exponent in zip(coefficients, exponents))
            for order in (0, 1, 2)
        )
        require(9 / x == bare + 2 / x**2, "internal Einstein block")
        require(first == 0 and potential == 3 * curvature,
                "Einstein-frame stationarity and external Einstein block")
        radial_mass = second / 12
        require(radial_mass == 2 * (4 - 9 * x) / (3 * x**2),
                "canonically normalized radius second derivative")
        rows.append({
            "r_squared_over_alpha": str(x),
            "bare_lambda_times_alpha": str(bare),
            "external_sectional_curvature_times_alpha": str(curvature),
            "radial_mass_squared_times_alpha": str(radial_mass),
            "offdiag_mass_squared_times_alpha": str(-3 / x),
        })
    require(rows[0]["external_sectional_curvature_times_alpha"] == "0", "flat endpoint")
    require(rows[-1]["radial_mass_squared_times_alpha"] == "0", "fold endpoint")
    require(rows[1] == {
        "r_squared_over_alpha": "2/5",
        "bare_lambda_times_alpha": "10",
        "external_sectional_curvature_times_alpha": "5/12",
        "radial_mass_squared_times_alpha": "5/3",
        "offdiag_mass_squared_times_alpha": "-15/2",
    }, "interior solution")
    return {
        "density_coefficients_times_g8_squared_r_fourth": [int(v) for v in energy_coefficients],
        "positive_curvature_positive_radial_mass_open_interval_lambda_times_alpha": ["9", "81/8"],
        "sample_and_boundary_points": rows,
    }


def main():
    rows, indices, positive_three = classify()
    result = {
        "rank_five_associated_representations": rows,
        "possible_dirac_indices": indices,
        "offdiagonal_connection": split_connection_checks(),
        "round_einstein_yang_mills": radial_checks(positive_three["trace_multipliers"]),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
