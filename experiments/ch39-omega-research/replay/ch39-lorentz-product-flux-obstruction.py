"""Replay the Lorentzian product calculation with exact Python standard-library arithmetic."""

from fractions import Fraction
from itertools import combinations, product
import json


DIM = range(4)
PAIRS = tuple(combinations(DIM, 2))
ETA = (-1, 1, 1, 1)


def two_form(components):
    form = [[0 for _ in DIM] for _ in DIM]
    for (a, b), value in zip(PAIRS, components):
        form[a][b] = value
        form[b][a] = -value
    return tuple(map(tuple, form))


def aligned_form(first, second):
    return two_form((first, 0, 0, 0, 0, second))


def stress(form, signature):
    contraction = sum(
        signature[a] * signature[b] * form[a][b] ** 2
        for a, b in product(DIM, repeat=2)
    )
    return tuple(
        tuple(
            sum(signature[c] * form[a][c] * form[b][c] for c in DIM)
            - (signature[a] * Fraction(contraction, 4) if a == b else 0)
            for b in DIM
        )
        for a in DIM
    )


def diagonal(entries):
    return tuple(tuple(entries[a] if a == b else 0 for b in DIM) for a in DIM)


def quadratic(tensor, direction):
    return sum(
        tensor[a][b] * direction[a] * direction[b]
        for a, b in product(DIM, repeat=2)
    )


def hodge(form, signature):
    # In the oriented orthonormal coframe, raise the complementary pair first.
    dual = []
    for a, b in PAIRS:
        c, d = (index for index in DIM if index not in (a, b))
        order = (a, b, c, d)
        inversions = sum(order[i] > order[j] for i, j in combinations(DIM, 2))
        dual.append((-1) ** inversions * signature[c] * signature[d] * form[c][d])
    return two_form(dual)


def verify_nec_polynomials():
    flat_time_null = (1, 0, 1, 0)
    curved_time_nulls = ((1, 1, 0, 0), (1, -1, 0, 0))
    directions = (flat_time_null, *curved_time_nulls)
    for direction in directions:
        assert quadratic(diagonal(ETA), direction) == 0

    # The six basis vectors and their fifteen pairwise sums determine every
    # coefficient of a homogeneous quadratic polynomial in the entries of F.
    supports = [(i,) for i in range(len(PAIRS))] + list(combinations(range(len(PAIRS)), 2))
    for support in supports:
        components = tuple(int(i in support) for i in range(len(PAIRS)))
        f01, f02, f03, f12, f13, f23 = components
        tensor = stress(two_form(components), ETA)
        assert quadratic(tensor, flat_time_null) == (f01 - f12) ** 2 + (f03 + f23) ** 2
        for sign, direction in zip((1, -1), curved_time_nulls):
            assert quadratic(tensor, direction) == (f02 + sign * f12) ** 2 + (f03 + sign * f13) ** 2
        assert sum(ETA[i] * tensor[i][i] for i in DIM) == 0

    return len(supports)


def curved_patch_ricci(epsilon, scale, y):
    """Compute the Ricci tensor of (scale / y**2) diag(epsilon, 1)."""
    indices = range(2)

    def conformal_numerator(a, b):
        return (epsilon, 1)[a] * scale if a == b else 0

    def metric_derivative(a, b, direction):
        return -2 * conformal_numerator(a, b) / y**3 if direction == 1 else 0

    inverse_diag = (epsilon * y**2 / scale, y**2 / scale)
    gamma = {
        (a, b, c): inverse_diag[a]
        * (metric_derivative(a, c, b) + metric_derivative(a, b, c) - metric_derivative(b, c, a)) / 2
        for a, b, c in product(indices, repeat=3)
    }

    def gamma_derivative(a, b, c, direction):
        # Each Christoffel coefficient is proportional to 1/y.
        return -gamma[a, b, c] / y if direction == 1 else 0

    return tuple(
        tuple(
            sum(gamma_derivative(a, b, d, a) - gamma_derivative(a, b, a, d) for a in indices)
            + sum(
                gamma[a, a, c] * gamma[c, b, d] - gamma[a, d, c] * gamma[c, b, a]
                for a, c in product(indices, repeat=2)
            )
            for d in indices
        )
        for b in indices
    )


def einstein_residual(ricci, signature, cosmological, coupling, tensor):
    metric = diagonal(signature)
    scalar = sum(signature[i] * ricci[i][i] for i in DIM)
    assert scalar == 4 * cosmological
    return tuple(
        tuple(ricci[a][b] + (cosmological - scalar / 2) * metric[a][b] - coupling * tensor[a][b]
              for b in DIM)
        for a in DIM
    )


def verify_examples():
    euclidean = (1, 1, 1, 1)
    zero = diagonal((0, 0, 0, 0))
    cosmological = Fraction(-2)
    curvature = 2 * cosmological
    scale = -1 / curvature
    y = Fraction(2)
    for epsilon in (1, -1):
        assert curved_patch_ricci(epsilon, scale, y) == ((-epsilon / y**2, 0), (0, -1 / y**2))

    # Use areas divided by 2*pi, keeping the quantized Euclidean periods (-3, 1).
    genus = 3
    u, v = Fraction(1), Fraction(1, 5)
    s, t = Fraction(-3), Fraction(5)
    coupling = Fraction(1, 4)
    difference = t**2 - s**2
    assert curvature * u == 2 - 2 * genus == -4
    assert (u * s, v * t, coupling * (s**2 - t**2)) == (-3, 1, curvature)
    ricci_euclidean = diagonal((curvature, curvature, 0, 0))
    ricci_flat_time = diagonal((0, 0, curvature, curvature))
    ricci_curved_time = diagonal((-curvature, curvature, 0, 0))
    source = aligned_form(s, t)
    assert hodge(source, euclidean) == aligned_form(t, s)
    assert einstein_residual(ricci_euclidean, euclidean, cosmological, coupling, stress(source, euclidean)) == zero
    cross_null = (1, 0, 1, 0)
    assert quadratic(ricci_flat_time, cross_null) == -4
    assert quadratic(ricci_curved_time, cross_null) == 4
    for sign in (1, -1):
        assert quadratic(ricci_curved_time, (1, sign, 0, 0)) == 0

    electric, magnetic = Fraction(12, 5), Fraction(16, 5)
    field = aligned_form(electric, magnetic)
    assert electric**2 + magnetic**2 == difference == 16
    assert hodge(field, ETA) == aligned_form(magnetic, -electric)
    assert hodge(hodge(field, ETA), ETA) == aligned_form(-electric, -magnetic)
    expected_stress = difference / 2
    assert stress(field, ETA) == diagonal((expected_stress, -expected_stress, expected_stress, expected_stress))
    assert einstein_residual(ricci_curved_time, ETA, cosmological, coupling, stress(field, ETA)) == zero
    pure_electric = aligned_form(Fraction(4), 0)
    assert einstein_residual(ricci_curved_time, ETA, cosmological, coupling, stress(pure_electric, ETA)) == zero
    pure_electric_periods = (v * hodge(pure_electric, ETA)[2][3], v * pure_electric[2][3])
    assert pure_electric_periods == (Fraction(-4, 5), 0)

    # The two Wick placements use the bilinear stress, with i**2 = -1.
    assert coupling * ((-t**2) + s**2) == curvature
    assert coupling * ((-s**2) + t**2) == -curvature
    assert difference - t**2 == -9   # Fixed v and magnetic period force E**2.
    assert difference - s**2 == 7    # Keeping only the signed dual period leaves B**2.
    assert Fraction(4)**2 - 2 * s**2 == -2  # A source with less transverse flux fails even that test.

    # Same signed dual period on a fixed torus in a second unit-flux source.
    v2 = Fraction(2, 11)
    t2 = Fraction(11, 2)
    coupling2 = Fraction(16, 85)
    electric2, magnetic2 = -s, Fraction(7, 2)
    field2 = aligned_form(electric2, magnetic2)
    source2 = aligned_form(s, t2)
    assert v2 * t2 == 1
    assert einstein_residual(ricci_euclidean, euclidean, cosmological, coupling2, stress(source2, euclidean)) == zero
    assert einstein_residual(ricci_curved_time, ETA, cosmological, coupling2, stress(field2, ETA)) == zero
    euclidean_periods = tuple(v2 * form[2][3] for form in (hodge(source2, euclidean), source2))
    lorentzian_periods = tuple(v2 * form[2][3] for form in (hodge(field2, ETA), field2))
    assert euclidean_periods == (Fraction(-6, 11), 1)
    assert lorentzian_periods == (Fraction(-6, 11), Fraction(7, 11))
    resized_area_ratio_squared = (s**2 + t**2) / difference
    assert resized_area_ratio_squared == Fraction(17, 8)
    assert (s**2 + t**2) / resized_area_ratio_squared == difference

    return {
        "curvatures": [str(curvature), "0"],
        "flat_time_ricci_on_cross_null": str(quadratic(ricci_flat_time, cross_null)),
        "curved_time_ricci_on_cross_null": str(quadratic(ricci_curved_time, cross_null)),
        "real_local_field": {"E": str(electric), "B": str(magnetic)},
        "quantized_pure_electric_periods_over_2pi": [str(value) for value in pure_electric_periods],
        "fixed_magnetic_period_requires_E_squared": str(difference - t**2),
        "electric_only_example_signed_dual_period_over_2pi": str(lorentzian_periods[0]),
        "electric_only_example_new_magnetic_period_over_2pi": str(lorentzian_periods[1]),
        "resized_torus_area_ratio_squared": str(resized_area_ratio_squared),
        "chi_surface": 2 - 2 * genus,
        "chi_product": (2 - 2 * genus) * 0,
    }


if __name__ == "__main__":
    probes = verify_nec_polynomials()
    print(json.dumps({"nec_coefficient_probes": probes, "examples": verify_examples()},
                     ensure_ascii=False, indent=2, sort_keys=True))
