#!/usr/bin/env python3
"""Check the rational bounds for the two-mass short-line Wilson potential."""

from fractions import Fraction
from math import isqrt

# (six times hypercharge, color times weak dimension, light and heavy copies).
# Heavy copies include the nine complete periodic scalar families.
FIELDS = (
    (1, 6, 2, 10),
    (-4, 3, 1, 9),
    (2, 3, 0, 9),
    (-3, 2, 0, 15),
    (6, 1, 0, 9),
)

# Strict signed d enclosures from the published finite zero isolation.
ATTESTED_ANGLES = (
    (1665780304, "-9.33795355399e-8", "-9.33795355397e-8"),
    (2852211511, "9.34152325953e-8", "9.34152325955e-8"),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def arctan_bounds(denominator):
    terms = 12
    partial = sum(
        Fraction((-1)**k, (2*k + 1) * denominator**(2*k + 1))
        for k in range(terms)
    )
    return partial, partial + Fraction(1, (2*terms + 1) * denominator**(2*terms + 1))


def pi_bounds():
    # Machin's identity and alternating-series enclosures.
    low_5, high_5 = arctan_bounds(5)
    low_239, high_239 = arctan_bounds(239)
    return 16*low_5 - 4*high_239, 16*high_5 - 4*low_239


def log_million_upper():
    # log(10) = 2 atanh(9/11). Bound the omitted denominators by the first one.
    x = Fraction(9, 11)
    terms = 64
    partial = sum(x**(2*k + 1) / (2*k + 1) for k in range(terms))
    tail = x**(2*terms + 1) / ((2*terms + 1) * (1 - x*x))
    return 12 * (partial + tail)


def zeta_three_upper():
    terms = 128
    partial = sum(Fraction(1, k**3) for k in range(1, terms + 1))
    return partial + Fraction(1, 2*terms**2)


def main():
    # One Dirac determinant contributes twice a complex scalar in magnitude.
    # The negative-chirality heat trace has covering rank four.
    w2, w4 = (
        sum((8 + light + heavy) * dimension * charge**power
            for charge, dimension, light, heavy in FIELDS)
        for power in (2, 4)
    )
    require((w2, w4) == (2214, 40518), "weighted charge moments")

    pi_low, pi_high = pi_bounds()
    sqrt_scale = 10**20
    sqrt_five_low = Fraction(isqrt(5*sqrt_scale**2), sqrt_scale)
    outer = Fraction("93.49e-9")
    inner = Fraction("93.34e-9")
    cutoff = 10**6

    # Simplify C*(2*pi)^4 and C*(2*pi)^2 before enclosing them.
    near = (
        6 * outer**2 * w4 * 8
        * (20*(1 + log_million_upper()) + 10*zeta_three_upper())
        / (sqrt_five_low * pi_low**4)
    )
    tail = (
        3 * w2 * 32 * (Fraction(10, cutoff**2) + Fraction(5, 2*cutoff**4))
        / (2 * sqrt_five_low * pi_low**6)
    )
    require(near < Fraction("2.406313e-8"), "near-shell Hessian change")
    require(tail < Fraction("4.94351e-10"), "tail-shell Hessian change")

    zero_curvature = 2 * Fraction("0.0081858")
    curvature = Fraction("0.0163715754425")
    force = Fraction("1.52812e-9")
    fourier = Fraction("0.00041469685")
    require(zero_curvature - near - tail > curvature > Fraction("0.0163715754"),
            "uniform short-line curvature")
    require(curvature * inner > force, "restoring slope on both closed bands")
    require(curvature > (2*pi_high)**2 * fourier, "Fourier compensation threshold")

    print(f"charge moments W2={w2}, W4={w4}, diameter cutoff J={cutoff}")
    print("Hessian change: near < 2.406313e-8, tail < 4.94351e-10")
    print("F''(0) >= 0.0163716")
    print("F''(d) > 0.0163715754425 for |d| <= 93.49e-9 turns")
    print("sign(d)*F'(d) > 0.0163715754425*|d| for 0 < |d| <= 93.49e-9")
    print("sign(d)*F'(d) > 1.52812e-9 for 93.34e-9 <= |d| <= 93.49e-9")
    for ordinal, left, right in ATTESTED_ANGLES:
        lo, hi = Fraction(left), Fraction(right)
        require(inner < lo < hi < outer or -outer < lo < hi < -inner,
                f"signed band membership at ordinal {ordinal}")
        print(f"ordinal {ordinal}: d in ({left}, {right}) turns")
    print("nonzero stationarity for F+W requires sum(n^2*|a_n|) > 0.00041469685")


if __name__ == "__main__":
    main()
