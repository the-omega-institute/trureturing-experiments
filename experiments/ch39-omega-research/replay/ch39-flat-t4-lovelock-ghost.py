"""Exact background and linear Lovelock contractions on a Lorentzian 8-frame."""

from fractions import Fraction
from itertools import combinations, product
import json
from math import factorial


DIM = 8
AXES = range(DIM)
SIGN = (-1, 1, 1, 1, 1, 1, 1, 1)
PAIRS = tuple(combinations(AXES, 2))
EXTERNAL_PAIRS = tuple(combinations(range(4), 2))
BACKGROUND_AT_UNIT_K = tuple((pair, pair, 1) for pair in EXTERNAL_PAIRS)


def alternating_sign(indices):
    if len(set(indices)) != len(indices):
        return 0
    inversions = sum(left > right for left, right in combinations(indices, 2))
    return (-1) ** inversions


def curvature_jet(covector, polarization):
    """Return nonzero dR^(e f)_(c d) using symmetric h and ordered pairs."""
    for (c, d), (e, f) in product(PAIRS, repeat=2):
        value = Fraction(
            covector[c] * covector[f] * polarization.get((e, d), 0)
            + covector[d] * covector[e] * polarization.get((f, c), 0)
            - covector[d] * covector[f] * polarization.get((e, c), 0)
            - covector[c] * covector[e] * polarization.get((f, d), 0),
            2,
        )
        if value:
            yield (c, d), (e, f), SIGN[e] * SIGN[f] * value


def mixed_tensor(order, jet=None):
    """Contract a generalized Kronecker delta by its determinant signs."""
    background_factors = order if jet is None else order - 1
    # Four orientations per pair-of-pairs and order! slot permutations.
    prefactor = -2 ** (order - 1) * factorial(order)
    contractions = {}
    for background in combinations(BACKGROUND_AT_UNIT_K, background_factors):
        terms = (background,) if jet is None else (background + (entry,) for entry in jet)
        for factors in terms:
            lower = tuple(index for pair, _, _ in factors for index in pair)
            upper = tuple(index for _, pair, _ in factors for index in pair)
            weight = prefactor
            for _, _, value in factors:
                weight *= value
            if len(set(lower)) < 2 * order or len(set(upper)) < 2 * order:
                continue
            for a, b in product(AXES, repeat=2):
                delta_upper, delta_lower = (a,) + lower, (b,) + upper
                if set(delta_upper) != set(delta_lower):
                    continue
                key = (a, b)
                contractions[key] = (
                    contractions.get(key, 0)
                    + weight * alternating_sign(delta_upper) * alternating_sign(delta_lower)
                )
    return {key: value for key, value in contractions.items() if value}


def axis(index):
    return tuple(int(i == index) for i in AXES)


def off_diagonal(a, b):
    return {(a, b): 1, (b, a): 1}


def scaled(polarization, factor):
    return {key: value * factor for key, value in polarization.items() if value * factor}


def exact_tensors():
    orders = range(1, 4)
    background = [mixed_tensor(order) for order in orders]
    assert background[0] == {(i, i): -3 if i < 4 else -6 for i in AXES}
    assert background[1] == {(i, i): -12 for i in range(4, 8)}
    assert background[2] == {}

    diagonal_shear = {(4, 4): 1, (5, 5): -1}
    cases = (
        ("external_tensor", off_diagonal(1, 2), (1, 0, 0)),
        ("transverse_vector", off_diagonal(1, 5), (1, 4, 0)),
        ("off_diagonal_shear", off_diagonal(4, 5), (1, 12, 0)),
        ("diagonal_shear", diagonal_shear, (1, 12, 0)),
    )
    external_null = (1, 0, 0, 1, 0, 0, 0, 0)
    modes = {}
    for name, polarization, expected in cases:
        ratios = []
        for covector, einstein_sign in ((axis(0), 1), (axis(3), -1), (external_null, 0)):
            jet = tuple(curvature_jet(covector, polarization))
            contractions = [mixed_tensor(order, jet) for order in orders]
            eh = scaled(polarization, Fraction(einstein_sign, 2))
            if eh:
                key = next(iter(eh))
                ratios.append(tuple(int(tensor.get(key, 0) / eh[key]) for tensor in contractions))
            assert contractions == [scaled(eh, coefficient) for coefficient in expected]
        assert ratios[0] == ratios[1]
        modes[name] = list(ratios[0])

    gauge = {
        (a, b): axis(0)[a] * axis(5)[b] + axis(0)[b] * axis(5)[a]
        for a, b in product(AXES, repeat=2)
    }
    jet = tuple(curvature_jet(axis(0), gauge))
    assert all(mixed_tensor(order, jet) == {} for order in orders)

    # A nonzero cubic check with an internal derivative.
    shear = off_diagonal(4, 5)
    jet = tuple(curvature_jet(axis(7), shear))
    tensors = [mixed_tensor(order, jet) for order in orders]
    assert tensors == [scaled(shear, Fraction(-value, 2)) for value in (1, 24, 72)]
    ratios = [int(-2 * tensor[4, 5]) for tensor in tensors]
    return {
        "background_external_diagonal_by_order_at_K_1": [tensor.get((1, 1), 0) for tensor in background],
        "background_internal_diagonal_by_order_at_K_1": [tensor.get((4, 4), 0) for tensor in background],
        "external_symbols_relative_to_Einstein_K_1_by_order": modes,
        "internal_derivative_shear_relative_to_Einstein_K_1_by_order": ratios,
        "external_jets_checked": ["time", "transverse space", "transverse null", "pure gauge"],
    }


def branch_samples():
    # Rational on-shell samples for negative, zero and positive bare Lambda.
    samples = []
    alpha = -1
    for curvature in (Fraction(1), Fraction(1, 2), Fraction(1, 3)):
        density = -3 * curvature * (1 + 4 * alpha * curvature)
        cosmological = 3 * curvature - density
        assert density > 0 and cosmological == 6 * curvature + 12 * alpha * curvature**2
        vector = 1 + 4 * alpha * curvature
        shear = 1 + 12 * alpha * curvature
        assert vector < 0 and shear < -2
        samples.append(dict(zip(
            ("K", "alpha", "kappa8_rho", "Lambda8", "shear", "vector"),
            map(str, (curvature, alpha, density, cosmological, shear, vector)),
        )))
    return samples


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the exact replay")
    print(json.dumps({
        "lovelock_frame": exact_tensors(),
        "background_samples": branch_samples(),
    }, indent=2))
