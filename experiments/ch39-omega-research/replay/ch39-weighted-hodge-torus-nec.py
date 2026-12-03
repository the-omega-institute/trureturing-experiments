"""Exact coefficient, scalar-background and marked-flux checks for the torus obstruction."""

from fractions import Fraction as F
from itertools import combinations
import json


def ricci_at_jet(w, dw, ddw, k_external):
    """Contract the eight-dimensional conformal connection in product normal coordinates."""
    dimension = 8
    axis = 4
    signature = (-1, 1, 1, 1, 1, 1, 1, 1)
    da = -dw / (6 * w)
    dda = -(ddw / w - (dw / w) ** 2) / 6

    def connection(a, b, c):
        return (
            int(a == b and c == axis)
            + int(a == c and b == axis)
            - signature[b] * int(b == c and a == axis)
        )

    def component(a, b):
        linear = connection(axis, b, a) * dda
        if b == axis:
            linear -= sum(connection(c, c, a) for c in range(dimension)) * dda
        quadratic = sum(
            connection(c, c, d) * connection(d, b, a)
            - connection(c, b, d) * connection(d, c, a)
            for c in range(dimension)
            for d in range(dimension)
        ) * da**2
        product = 3 * k_external * signature[a] * int(a == b and a < axis)
        return product + linear + quadratic

    return [[component(a, b) for b in range(dimension)] for a in range(dimension)]


def scalar_and_geometric_sources():
    samples = ((1, 0), (0, 1), (-1, 0), (F(3, 5), F(4, 5)), (F(-5, 13), F(12, 13)))
    positive_k_samples = []
    for cosine, sine in samples:
        cosine, sine = F(cosine), F(sine)
        assert cosine**2 + sine**2 == 1
        w, dw, ddw = 2 + cosine, -sine, -cosine
        q = ddw / w - F(5, 6) * (dw / w)**2
        for k_external in (-1, F(1, 3)):
            ricci = ricci_at_jet(w, dw, ddw, k_external)
            assert all(ricci[i][j] == 0 for i in range(8) for j in range(8) if i != j)
            h = 3 * k_external + ddw / (6 * w) - dw**2 / (3 * w**2)
            mixed = [ricci[0][0] + ricci[i][i] for i in range(4, 8)]
            assert mixed == [q - 3 * k_external] + [-3 * k_external] * 3
            assert [ricci[i][i] for i in range(4)] == [-h, h, h, h]
            assert mixed[0] * w + F(5, 6) * dw**2 / w + 3 * k_external * w == ddw
            if k_external == -1:
                # In units kappa_8 = 1 the target metric is the mixed tensor.
                sigma_metric = [3 + q, 3, 3, 3]
                reduced_potential = 3 * h  # e^(2A) (Lambda_8 + V)
                predicted = [reduced_potential / 3 + entry for entry in sigma_metric]
                assert predicted == [ricci[i][i] for i in range(4, 8)]
                assert min(sigma_metric) >= F(7, 6)
            else:
                positive_k_samples.append(str(mixed[0]))

    # At cos x = 1, V = 11 - (55/6)*cuberoot(3). At cos x = -1, V = 5/2.
    assert F(66, 55)**3 < 3 and 11 - F(17, 2) == F(5, 2)
    # For f=log(w), the integrated correction divided by ||w dx||² is
    # (5/6)*(2-sqrt(3))/2. Polynomial division gives the mean of sin²/w.
    for cosine, _ in samples:
        assert (1 - F(cosine)**2) / (2 + cosine) == 2 - cosine - F(3, 2 + cosine)
    return {
        "positive_curvature_mixed_x_at_rational_jets_kappa_8_1": positive_k_samples,
        "normalized_hodge_defect_in_x_direction": "5*(2-sqrt(3))/12",
        "scalar_example_K": -1,
        "scalar_example_bare_Lambda_8": -11,
        "target_metric_lower_bound": "7/6",
        "potential_at_cos_x_minus_1": "5/2",
        "potential_at_cos_x_plus_1": "11-(55/6)*cuberoot(3)<0",
    }


def marked_flux():
    # Fluxes and Wilson weights from the published rank-five extension.
    u = (1, 0, 0, 0, 0, 0)
    v = (0, 1, -1, 1, -1, 3)
    w = tuple(-a - b for a, b in zip(u, v))
    fluxes = (u, v, w, u, tuple(-a for a in u))
    weights = (66, 26, 17, 66, 66)
    pairs = tuple(combinations(range(4), 2))
    g = [[F(int(i == j)) - F(1, 5) for j in range(4)] for i in range(4)]
    inverse = [[int(i == j) + 1 for j in range(4)] for i in range(4)]

    def norm_and_contraction(form):
        skew = [[0] * 4 for _ in range(4)]
        for (i, j), value in zip(pairs, form):
            skew[i][j], skew[j][i] = value, -value
        contraction = [
            [sum(skew[i][a] * inverse[a][b] * skew[j][b] for a in range(4) for b in range(4))
             for j in range(4)]
            for i in range(4)
        ]
        norm = F(sum(inverse[i][j] * contraction[i][j] for i in range(4) for j in range(4)), 2)
        return norm, contraction

    results = [norm_and_contraction(form) for form in fluxes]
    norms = [norm for norm, _ in results]
    assert norms == [3, 15, 18, 3, 3]
    energy = sum(weight * norm for weight, norm in zip(weights, norms))
    assert energy == 1290
    for i in range(4):
        for j in range(4):
            total = sum(weight * contraction[i][j] for weight, (_, contraction) in zip(weights, results))
            assert total == energy * g[i][j] / 2
    charge = sum(a * f - b * e + c * d for a, b, c, d, e, f in fluxes)
    assert charge == 3 and all(sum(form[i] for form in fluxes) == 0 for i in range(6))
    return {
        "ch2_integral": charge,
        "flux_norms_in_G0": [int(norm) for norm in norms],
        "wilson_weights": list(weights),
        "rho_coefficient_pi_squared_over_g8_squared_L_to_fourth": int(4 * energy),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    print(json.dumps({
        "trace_defect_coefficient": str(F(1, 4) - F(1, 6)),
        "warped_examples": scalar_and_geometric_sources(),
        "marked_rank_five": marked_flux(),
    }, indent=2))
