#!/usr/bin/env python3
"""Arb certificate for the fermion Casimir Hessian of the extra magnetic pair."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-source-clock-gauge-mismatch-light-mode.md":
        "fd48411db8575694a570fb729b3a492b999ee8cc05b743fbdb6fd7e6d2cd27af",
}
DIMENSIONS = {"Q": 6, "U": 3, "D": 3, "L": 2, "E": 1}
RADIUS = 256
RESONANCE_BAND = Fraction(1, 10**5)
ANGLE_RADIUS = Fraction(4, 10**5)
LIGHT_MASS_RATIO = Fraction(1, 10**5)
# Choose the Landau cutoff J on each mode so that H[k] * (J + 1) >= 64.
LANDAU_PRODUCT = 64


def check_source():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    source = run_path(str(HERE / "ch39-three-chiral-vectorlike-resonance-extension.py"))
    source["check_flux_and_phases"]()
    fields = tuple((name, charge) for name, charge, _ in source["FIELDS"]
                   if name in DIMENSIONS)
    assert fields == (("Q", 1), ("U", -4), ("D", 2), ("L", -3), ("E", 6))
    x, y = source["CENTER"]
    kx, ky = source["SHIFT"]
    assert x-y == Fraction(1, 6) and x+kx == y+ky == Fraction(1, 2)
    assert source["DX_HIGH"] - source["DX_LOW"] < RESONANCE_BAND
    assert source["SHORT_MASS_HIGH"] < LIGHT_MASS_RATIO
    assert abs(dict(fields)["L"])*RESONANCE_BAND + LIGHT_MASS_RATIO == ANGLE_RADIUS
    return fields


def coefficient(gram_numerator, pi, beta):
    """Finite approximation to the winding coefficient, with its separate tail."""
    gram = arb(gram_numerator) / 5
    poisson = pi**2 * gram
    required = 5 * LANDAU_PRODUCT
    levels = (required - 1) // gram_numerator
    assert gram_numerator * (levels+1) >= required
    magnetic = arb(0)
    for level in range(1, levels+1):
        gap = level * beta
        ratio = gap / poisson
        magnetic += ratio * ratio.sqrt() * (2 * (poisson * gap).sqrt()).bessel_k(3)
    return 1/gram**3 + 2*pi**6*magnetic


def partial_sums(fields, pi, beta):
    # Values of 2*cos(2*pi*r/6), exact for integer r.
    twice_cosine = (2, 1, -1, -2, -1, 1)
    twice_weights = tuple(sum(DIMENSIONS[name] * twice_cosine[(q*r) % 6]
                              for name, q in fields) for r in range(6))
    assert twice_weights == (30, -2, -6, -2, -6, -2)
    weights = tuple(value // 2 for value in twice_weights)

    # Group k with -k and cache coefficients by the numerator of H[k].
    coefficients = {}
    energy, along_sum, along_difference = arb(0), arb(0), arb(0)
    for k in range(RADIUS+1):
        start = 1 if k == 0 else -RADIUS
        for l in range(start, RADIUS+1):
            gram_numerator = 4*k*k - 2*k*l + 4*l*l
            if gram_numerator not in coefficients:
                coefficients[gram_numerator] = coefficient(gram_numerator, pi, beta)
            parity = 1 if (k+l) % 2 == 0 else -1
            term = coefficients[gram_numerator] * weights[(k-l) % 6] * parity
            energy += 2*term
            along_sum -= (k+l)**2 * term
            along_difference -= (k-l)**2 * term
    return energy, along_sum, along_difference


def certify(fields):
    pi = arb.pi()
    beta = arb(3).sqrt() / pi
    spectator_sum = sum(DIMENSIONS.values())
    charge_sum = sum(DIMENSIONS[name] * abs(q) for name, q in fields)
    assert (spectator_sum, charge_sum) == (15, 36)
    scale = arb(5)/3
    cubic = scale**3
    quartic = 6*scale**4/(beta*pi**2)
    landau_factor = 16*(-(2*pi**2*beta*LANDAU_PRODUCT).sqrt()).exp()

    def error(order):
        first, second = 4-order, 6-order
        winding = (cubic/(first*RADIUS**first) + quartic/(second*RADIUS**second))
        landau = landau_factor * (cubic*(1+1/arb(first)) + quartic*(1+1/arb(second)))
        return 8*spectator_sum*winding, 8*spectator_sum*landau

    energy, along_sum, along_difference = partial_sums(fields, pi, beta)
    winding0, landau0 = error(0)
    winding2, landau2 = error(2)
    energy += arb(0, (winding0+landau0).upper())
    curvature_error = arb(0, (winding2+landau2).upper())
    eigenvalues = along_sum + curvature_error, along_difference + curvature_error
    physical_scale = 2*(arb(3)/5).sqrt()/pi**5
    physical = tuple(physical_scale*value for value in eigenvalues)

    assert arb("35.3293263") < energy < arb("35.3293267")
    assert arb("-55.119") < eigenvalues[0] < arb("-55.109")
    assert arb("-4.599") < eigenvalues[1] < arb("-4.589")
    assert arb("-.27905") < physical[0] < arb("-.27898")
    assert arb("-.02329") < physical[1] < arb("-.02322")

    # Uniform bound for sum_k |k|^3 A_k, with zeta(s) <= 1 + 1/(s-1).
    third_moment = 8*(2*cubic + 4*quartic/3)
    d_radius = arb(RESONANCE_BAND.numerator)/RESONANCE_BAND.denominator
    h_radius = arb(ANGLE_RADIUS.numerator)/ANGLE_RADIUS.denominator
    change = 2*pi*arb(2).sqrt()*third_moment*(spectator_sum*h_radius+charge_sum*d_radius)
    assert change < arb("1.41")
    assert max(eigenvalues) + change < arb("-3.17")
    print("V/C, zero torus-mean convention:", energy.str(13, more=True))
    print("normalized Hessian eigenvalues, sum and difference directions:",
          *(value.str(13, more=True) for value in eigenvalues))
    print("Hessian eigenvalues / M_KK^4:", *(value.str(13, more=True) for value in physical))
    print("Hessian winding and Landau error bounds:", winding2.str(9), landau2.str(9))
    print("uniform Hessian variation bound:", change.str(9),
          "and largest normalized eigenvalue < -3.17 throughout the box")


if __name__ == "__main__":
    ctx.threads, ctx.prec = 1, 128
    certify(check_source())
