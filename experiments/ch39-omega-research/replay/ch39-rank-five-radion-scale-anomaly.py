#!/usr/bin/env python3
"""Replay the local fermionic KK coefficient and conditional radion extrema."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-three-mode-conformal-anomaly.md":
        "79e8f906cb8541e004e181ad0338cf838563dff920f84a7866042663a13d56de",
    "ch39-cosmological-volume-scale.py":
        "5420ad518d5d0205335de9bc3fa62d303578ee545555d3d4d94eab5959214e9b",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md":
        "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
    "ch39-global-finite-energy-dirac-threshold-window.md":
        "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
}


def normalized_magnetic_fields():
    """Return the five pairs of (pi*k)^2 from the marked metric and fluxes."""
    indices = tuple(combinations(range(4), 2))
    inverse_metric = tuple(tuple(1 + (i == j) for j in range(4)) for i in range(4))

    def flux_invariants(flux):
        norm_square = sum(
            flux[a] * flux[b] * (
                inverse_metric[i][k] * inverse_metric[j][l]
                - inverse_metric[i][l] * inverse_metric[j][k]
            )
            for a, (i, j) in enumerate(indices)
            for b, (k, l) in enumerate(indices)
        )
        a, b, c, d, e, f = flux
        pfaffian = a*f - b*e + c*d
        # det(G0)=1/5. The product of the two squared magnetic strengths
        # is the squared Pfaffian in an orthonormal coframe.
        return norm_square, 5 * pfaffian**2

    u = (1, 0, 0, 0, 0, 0)
    v = (0, 1, -1, 1, -1, 3)
    w = tuple(-a-b for a, b in zip(u, v))
    minus_u = tuple(-a for a in u)
    strengths = ((3, 0), (15, 0), (3, 15), (3, 0), (3, 0))
    for flux, (first, second) in zip((u, v, w, u, minus_u), strengths):
        assert flux_invariants(flux) == (first + second, first * second)

    # H_ij = G0 on each of the two primitive null-plane period bases.
    for periods, squared in (
        (((0, 0, 1, 0), (0, 0, 0, 1)), 3),
        (((1, -1, 0, 0), (3, 0, 1, 1)), 15),
    ):
        p, q = periods

        def gram(left, right):
            return sum(a*b for a, b in zip(left, right)) - Fraction(sum(left)*sum(right), 5)

        determinant = gram(p, p) * gram(q, q) - gram(p, q)**2
        assert determinant == Fraction(squared, 5)
        # With C=pi*sqrt(det H) and k=sqrt(squared)/(2*pi),
        # C/k is the common leading 2*pi^2/sqrt(5).
        assert 4 * determinant / squared == Fraction(4, 5)

    assert Fraction(3, 2)**2 / Fraction(3 * 15, 16) == Fraction(4, 5)
    return tuple((Fraction(first, 4), Fraction(second, 4)) for first, second in strengths)


def heat_coefficients(fields):
    # Divide cosh(x) by sinh(x)/x in Q[x^2] through degree two.
    coth_series = []
    for degree in range(3):
        coefficient = Fraction(1, factorial(2 * degree))
        coefficient -= sum(
            coth_series[degree - j] / factorial(2*j + 1) for j in range(1, degree + 1)
        )
        coth_series.append(coefficient)
    constant, quadratic, quartic = coth_series
    assert (constant, quadratic, quartic) == (1, Fraction(1, 3), Fraction(-1, 45))

    # Each entry is a factor of 1/(sqrt(5)*pi^2) in the t^2 coefficient.
    entries = tuple(
        2 * (quartic * (first**2 + second**2) + quadratic**2 * first * second)
        for first, second in fields
    )
    assert entries == tuple(Fraction(n, 40) for n in (-1, -25, -1, -1, -1))
    # The same contraction from (7(b1*b2)^2-(b1^2+b2^2)^2)/45.
    assert entries == tuple(
        Fraction(2, 45) * (7*first*second - (first + second)**2)
        for first, second in fields
    )
    t_square = sum(entries)
    zeta = factorial(2) * t_square
    # A complex 4d Dirac mode contributes -4/(64*pi^2).
    beta = -zeta / 16
    assert (t_square, zeta, beta) == (Fraction(-29, 40), Fraction(-29, 20), Fraction(29, 320))
    return t_square, zeta, beta


def check_radius(beta, kk_low, kk_high):
    # x=ln(R), L=A+B*ln(M^2/mu^2), V=exp(-p*x)*L, dL/dx=-2B.
    # Derivatives in units of the positive prefactor and B are
    # -p*(L/B)-2 and p^2*(L/B)+4*p.
    for power, depth, curvature in ((4, Fraction(-1, 2), 8), (12, Fraction(-1, 6), 24)):
        assert -power*depth - 2 == 0
        assert power**2 * depth + 4*power == curvature > 0
        assert -power*(depth - 1) - 2 > 0 > -power*(depth + 1) - 2

    mu = arb(kk_low)
    lower = 2 * (mu / kk_high).log() - arb(1)/2
    upper = 2 * (mu / kk_low).log() - arb(1)/2
    assert arb("-2.697224578") < lower < arb("-2.697224577")
    assert upper == -arb(1)/2
    for boundary, expected_mass in ((lower, kk_high), (upper, kk_low)):
        stationary_mass = mu * (-boundary/2 - arb(1)/4).exp()
        assert stationary_mass.contains(expected_mass)
    assert arb("0.0004160") < beta < arb("0.0004161")
    assert arb("0.006240") < 15*beta < arb("0.006242")
    print("B per weight, B for 15 SM components:", beta, 15*beta)
    print("A/B band (mu_R=10^16 GeV, fixed product metric):", lower, upper)
    print("d^2V/d(log R)^2 at stationary point: 8*B/R^4 (product),"
          " 24*B*R0^8/R^12 (Einstein pullback)")


def main():
    ctx.threads, ctx.prec = 1, 192
    for name, digest in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    source = run_path(str(HERE / "ch39-three-chiral-vectorlike-resonance-extension.py"))
    source["check_flux_and_phases"]()
    assert (source["KK_LOW"], source["KK_HIGH"]) == (10**16, 3 * 10**16)
    t_square, zeta, beta = heat_coefficients(normalized_magnetic_fields())
    print("a[t^2] and zeta(-2) in units 1/(sqrt(5)*pi^2):", t_square, zeta)
    print("CW log coefficient in units 1/(sqrt(5)*pi^4):", beta)
    # Passing from a chiral block to both blocks doubles both local coefficients.
    # Using D_int^2 instead of D_int^2/(4*pi^2) multiplies them by 16*pi^4.
    assert 2*zeta == Fraction(-29, 10)
    assert 16*zeta == Fraction(-116, 5)
    pi = arb.pi()
    check_radius(
        source["arb_fraction"](beta) / (arb(5).sqrt() * pi**4),
        source["KK_LOW"], source["KK_HIGH"],
    )


if __name__ == "__main__":
    main()
