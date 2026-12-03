"""Replay the actual-zero input and the two-slice reflection-positive law."""

from fractions import Fraction
from importlib import import_module
from itertools import product
import json
from math import factorial
from pkgutil import get_data

from flint import acb, arb, ctx


PIN = "ab5289292c169c77acd7c35600f5f4bb14ddee41"
BASE = import_module("ch39-higgs-orbit-response")
EPSILON = Fraction(1, 2)
KAPPA = Fraction(1, 4)
SIGNS = (-1, 1)
STATES = tuple(product(SIGNS, repeat=2))


def bridge(x, y, u, v):
    return 1 + KAPPA * (x * u + y * v)


def certify_probe_laws():
    assert {bridge(x, y, u, v) for x, y, u, v in product(SIGNS, repeat=4)} == {
        Fraction(1, 2), Fraction(1), Fraction(3, 2)
    }
    # Each identity involving the integrated two-slice law has degree at most
    # two in the same-slice covariance. Three exact values certify the identity.
    for covariance in (Fraction(-2, 5), Fraction(0), Fraction(2, 5)):
        weights = {
            (x, y, u, v): (1 + covariance * x * y) * (1 + covariance * u * v)
            * bridge(x, y, u, v) / 16
            for (x, y), (u, v) in product(STATES, repeat=2)
        }
        assert sum(weights.values()) == 1
        assert all(weight == weights[u, v, x, y] for (x, y, u, v), weight in weights.items())
        for x, y in STATES:
            assert sum(weights[x, y, u, v] for u, v in STATES) == (1 + covariance * x * y) / 4
        for x, u in STATES:
            pure_gauge = sum(weights[x, y, u, v] for y, v in STATES)
            assert pure_gauge == (1 + KAPPA * (1 + covariance**2) * x * u) / 4
        assert sum(weight * x for (x, y, u, v), weight in weights.items()) == 0
        assert sum(weight * v for (x, y, u, v), weight in weights.items()) == 0
        assert sum(weight * x * y for (x, y, u, v), weight in weights.items()) == covariance
        assert sum(weight * x * v for (x, y, u, v), weight in weights.items()) == 2 * KAPPA * covariance
        assert sum(weight * y * u for (x, y, u, v), weight in weights.items()) == 2 * KAPPA * covariance
        for reflected_product in (lambda x, y, u, v: x * u, lambda x, y, u, v: y * v):
            assert sum(weight * reflected_product(*state) for state, weight in weights.items()) == (
                KAPPA * (1 + covariance**2)
            )
        for x, y in STATES:
            for eta in SIGNS:
                # Check T on X+Y and X-Y with the exact one-slice weights.
                transferred = sum(
                    bridge(x, y, u, v) * (1 + covariance * u * v) * (u + eta * v) / 4
                    for u, v in STATES
                )
                assert transferred == KAPPA * (1 + eta * covariance) * (x + eta * y)
    # The three features in the link kernel give its full Gram decomposition.
    for (x, y), (u, v) in product(STATES, repeat=2):
        left = (1, Fraction(x, 2), Fraction(y, 2))
        right = (1, Fraction(u, 2), Fraction(v, 2))
        assert bridge(x, y, u, v) == sum(a * b for a, b in zip(left, right))


def certify_full_higgs_law():
    # Each identity is multi-affine in the two orbit coordinates. Checking the
    # four corners certifies the identity pointwise on the entire square.
    for s, y, v, z, w in product(SIGNS, repeat=5):
        pure_higgs = sum(
            (1 + s * EPSILON * x * y * z) * (1 + s * EPSILON * u * v * w)
            * bridge(x, y, u, v) / 4
            for x, u in STATES
        )
        assert pure_higgs == 1 + KAPPA * y * v + KAPPA * EPSILON**2 * y * v * z * w
    assert all(
        1 + s * EPSILON * x * y * z >= Fraction(1, 2)
        for s, x, y, z in product(SIGNS, repeat=4)
    )


def orbit_moments():
    # Integrals of t^n and t^n(1-2t), written as single rational terms.
    order = 16
    mass = sum(Fraction(1, (n + 1) * factorial(n)**2) for n in range(order + 1))
    first = -sum(Fraction(n, (n + 1) * (n + 2) * factorial(n)**2) for n in range(order + 1))
    tail = Fraction(1, factorial(order + 1)**2) / (1 - Fraction(1, (order + 2)**2))
    return BASE.ball(mass, tail), BASE.ball(first, tail)


def main():
    ctx.prec = 160
    certify_probe_laws()
    certify_full_higgs_law()
    prior = BASE.PRIOR
    gamma = acb.zeta_zero(prior.ZERO_INDEX).imag
    assert prior.ZERO_INDEX == 11431
    zero = prior.certify_zero()
    theta_244 = (1 - arb(244) / 1734).acos()
    p, q = (((1 - arb(d) / 1734).acos() - theta_244) * gamma for d in (724, 804))
    patch = BASE.patch((p, q))
    expected = json.loads(get_data(BASE.__name__, "ch39-higgs-orbit-response.json"))
    zero["cosine_of_common_804_clock_interval"] = BASE.interval(q.cos(), "-0.668613", "-0.668612")
    assert zero == expected["zero"]
    for key in ("gauge_action", "regge_action", "full_action_constant"):
        BASE.interval(patch[key], *expected["patch"][key])

    mass, first = orbit_moments()
    assert mass > 0 and -mass < first < 0
    assert mass.overlaps(BASE.euclidean_moment(0))
    assert first.overlaps(BASE.euclidean_moment(1))
    same_slice = first / (2 * mass)
    clocked = p.cos() * same_slice
    published = expected["one_triangle_euclidean"]
    BASE.interval(same_slice, *published["connected_response_for_s_plus"])
    BASE.interval(clocked, *published["clocked_connected_response_for_s_plus"])

    cross_slice = same_slice / 2
    diagonal = (1 + same_slice**2) / 4
    determinant = (1 - same_slice**2)**2 / 16
    spectrum = ((1 + same_slice) / 4, (1 - same_slice) / 4)
    assert diagonal > abs(cross_slice) and determinant > 0
    assert all(value > 0 for value in spectrum)
    assert (diagonal**2 - cross_slice**2).overlaps(determinant)
    # Under the artificial identification of x with the reflection of y, the
    # normalized 2x2 joint matrix has odd eigenvalue s * same_slice / 2.
    assert cross_slice < 0 < -cross_slice
    return {
        "source_commit": PIN,
        "zero": zero,
        "inheritance": {
            "cell_edges_and_faces": patch["cell_edges_and_faces"],
            "uv_weak_angle": patch["ultraviolet_weak_angle"],
            "common_action_constant_interval": expected["patch"]["full_action_constant"],
        },
        "exact_marginals": {
            "each_slice_is_published_one_triangle_law_for_its_sign": True,
            "both_two_slice_gauge_and_full_higgs_laws_equal_between_signs": True,
            "two_slice_gauge_density_relative_to_uniform": "1 + (1 + c^2) * x_plus * x_minus / 4",
            "two_slice_higgs_density_relative_to_product_baseline":
                "1 + y_plus * y_minus / 4 + y_plus * y_minus * z_plus * z_minus / 16",
        },
        "connected_response_for_s_plus": {
            "equal_time": published["connected_response_for_s_plus"],
            "equal_time_clocked": published["clocked_connected_response_for_s_plus"],
            "reflected_time": BASE.interval(cross_slice, "-0.03343628664", "-0.03343628663"),
            "reflected_time_clocked": BASE.interval(clocked / 2, "0.02211057281", "0.02211057282"),
        },
        "s_minus_reverses_mixed_responses": True,
        "reflection_form": {
            "bridge_lower_bound": "1/2",
            "full_form": "|E[f]|^2 + |E[X f]|^2/4 + |E[Y f]|^2/4",
            "centered_probe_diagonal": "(1 + c^2) / 4",
            "centered_probe_determinant": "(1 - c^2)^2 / 16",
            "transfer_rank": 3,
            "constant_transfer_eigenvalue": "1",
            "nullspace": "orthogonal complement of span(1, X, Y) in L^2(mu_s)",
            "centered_eigenvectors_in_order": ["X + Y", "X - Y"],
            "centered_transfer_eigenvalues_for_s_plus": [
                BASE.interval(spectrum[0], "0.23328185668", "0.23328185669"),
                BASE.interval(spectrum[1], "0.26671814331", "0.26671814332"),
            ],
        },
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True, allow_nan=False))
