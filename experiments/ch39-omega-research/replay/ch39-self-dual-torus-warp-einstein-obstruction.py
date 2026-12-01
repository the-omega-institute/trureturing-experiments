"""Exact replay for the four-torus Einstein–Yang–Mills obstruction."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
ALGEBRA = "ch39-three-family-cartan-native-metric-discriminant.py"
INPUTS = {
    ALGEBRA: "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-rank-five-self-dual-stable-replacement.md":
        "a9bfd154e8a5346f713762de5dcd197fe72770ec22a1259a6e29f533470679f1",
}


def check_self_dual_algebra(algebra):
    identity = algebra["IDENTITY"]
    pairs = algebra["PAIRS"]
    triples = tuple(combinations(range(4), 3))
    basis = ((1, 0, 0, 0, 0, 1), (0, 1, 0, 0, -1, 0), (0, 0, 1, 1, 0, 0))
    # Polarization on a basis checks both quadratic identities for every real form.
    pair_sums = tuple(tuple(a + b for a, b in zip(left, right))
                      for left, right in combinations(basis, 2))
    for form in basis + pair_sums:
        assert algebra["apply"](algebra["WEDGE"], form) == form
        assert all(value == 0 for row in algebra["stress"](identity, identity, form)
                   for value in row)
        coefficients = dict(zip(pairs, form))
        wedge_map = tuple(tuple(
            (int(axis == i) * coefficients[j, k]
             - int(axis == j) * coefficients[i, k]
             + int(axis == k) * coefficients[i, j])
            for axis in range(4)) for i, j, k in triples)
        squared_norm = sum(value**2 for value in form)
        gram = algebra["multiply"](algebra["transpose"](wedge_map), wedge_map)
        assert gram == tuple(tuple(Fraction(squared_norm, 2) * value for value in row)
                             for row in identity)
    print("SD polarization: internal stress is zero and wedge Gram is |f|^2 I/2.")


def einstein_blocks(external_k, internal_ricci, cosmological, source):
    """Contract the product Riemann tensor on two four-dimensional space forms."""
    signature = (-1, 1, 1, 1, 1, 1, 1, 1)
    axes = range(len(signature))

    def riemann(i, j, k, l):
        if i // 4 != j // 4:
            return 0
        sectional = external_k if i < 4 else internal_ricci / 3
        return sectional * signature[i] * signature[j] * (
            int(i == k and j == l) - int(i == l and j == k)
        )

    ricci = tuple(tuple(sum(signature[i] * riemann(i, j, i, l) for i in axes)
                        for l in axes) for j in axes)
    scalar = sum(signature[j] * ricci[j][j] for j in axes)
    assert all(ricci[j][l] == 0 for j, l in product(axes, repeat=2) if j != l)
    return tuple(
        signature[j] * ricci[j][j] - scalar / 2 + cosmological
        + (source if j < 4 else 0)
        for j in axes
    )


def check_einstein(algebra):
    # Unit vectors determine the linear residual coefficients independently of the solution.
    expected = ((-3, -6), (-2, -1), (1, 1), (1, 0))
    for inputs, (external, internal) in zip(algebra["IDENTITY"], expected):
        assert einstein_blocks(*map(Fraction, inputs)) == (external,) * 4 + (internal,) * 4
    for source in (Fraction(0), Fraction(1), Fraction(7, 3)):
        external_k = -source / 3
        cosmological = -2 * source
        assert einstein_blocks(external_k, Fraction(0), cosmological, source) == (0,) * 8
    print("Einstein residuals: external -3K-2lambda+Lambda+kappa*rho; internal -6K-lambda+Lambda.")
    print("Flat solution coefficients: K/(kappa*rho)=-1/3; Lambda/(kappa*rho)=-2.")


def check_marked_tori(algebra):
    native = tuple(tuple(value - Fraction(1, 5) for value in row)
                   for row in algebra["IDENTITY"])
    determinant = algebra["determinant"](native)
    assert determinant == Fraction(1, 5)
    assert not algebra["is_rational_square"](determinant)
    native_star = algebra["rational_star"](native)
    scaled_identity = tuple(tuple(5 * int(i == j) for j in range(6)) for i in range(6))
    assert algebra["multiply"](native_star, native_star) == scaled_identity

    comparison = ((2, 1, 0, 0), (1, 2, 0, 0), (0, 0, 2, 1), (0, 0, 1, 2))
    comparison_det = algebra["determinant"](comparison)
    volume = isqrt(comparison_det)
    assert comparison_det == 9 == volume**2
    star_numerator = algebra["rational_star"](comparison)
    inverse_metric = algebra["inverse"](comparison)
    fluxes = ((0, 1, 0, 0, -1, 0), (0, 0, 1, 1, 1, 0), (0, -1, -1, -1, 0, 0))
    assert tuple(map(sum, zip(*fluxes))) == (0,) * 6
    for form in fluxes:
        assert tuple(volume * value for value in algebra["apply"](star_numerator, form)) == form
        assert algebra["index"](form) == 1
        assert all(value == 0 for row in algebra["stress"](comparison, inverse_metric, form)
                   for value in row)
    form_metric = algebra["exterior_square"](inverse_metric)
    flux_norms = tuple(sum(a * b for a, b in zip(form, algebra["apply"](form_metric, form)))
                       for form in fluxes)
    assert flux_norms == (Fraction(2, 3),) * 3
    charge = sum(map(algebra["index"], fluxes))
    assert volume * sum(flux_norms) / 2 == charge == 3
    assert einstein_blocks(Fraction(-1, 3), Fraction(0), Fraction(-2), charge / volume) == (0,) * 8
    print("Native metric: det=1/5, rational Hodge numerator squared is 5I.")
    print("Comparison metric: volume=3 at L=1, charge=3, rho*g8^2/(8*pi^2)=1.")

    # The fixed rank-five resonance certificate uses these fluxes and Wilson weights.
    u = (1, 0, 0, 0, 0, 0)
    v = algebra["apply"](native_star, u)
    assert v == (0, 1, -1, 1, -1, 3)
    w = tuple(-a - b for a, b in zip(u, v))
    fluxes = (u, v, w, u, tuple(-a for a in u))
    weights = (66, 26, 17, 66, 66)
    native_inverse = algebra["inverse"](native)
    stresses = tuple(algebra["stress"](native, native_inverse, form) for form in fluxes)
    assert all(sum(weight * tensor[i][j] for weight, tensor in zip(weights, stresses)) == 0
               for i, j in product(range(4), repeat=2))
    assert any(sum(tensor[i][j] for tensor in stresses) != 0
               for i, j in product(range(4), repeat=2))
    print("Old split flux: Wilson-weighted local stress vanishes. Standard-trace stress does not.")


def main():
    for name, digest in INPUTS.items():
        if sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Replay source differs from recorded bytes: {name}")
    algebra = run_path(str(HERE / ALGEBRA))
    check_self_dual_algebra(algebra)
    check_einstein(algebra)
    check_marked_tori(algebra)


if __name__ == "__main__":
    main()
