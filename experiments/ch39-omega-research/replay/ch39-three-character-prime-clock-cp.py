#!/usr/bin/env python3
"""Replay the two-projector identities and the same-zero CKM certificate."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx
from sympy import I, Matrix, cancel, eye, symbols, zeros


ORDINAL = 8533062591
PHASE_SOURCE = "ch39-two-clocks-prime-phases.py"
PHASE_SHA256 = "b9dc323da87b5e42e637e058197c735c73375d09d027bfd5f2a638010a5380ab"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def exact_identities():
    a, b, z, t = symbols("a b z t", nonzero=True)
    matrix = Matrix(3, 3, lambda j, k: (a + b * z**(j - k)) / 3)
    light = Matrix([1 / z, -1 - 1 / z, 1])
    require((matrix * light).applyfunc(cancel) == zeros(3, 1), "exact light eigenvector")
    overlap2 = (1 + z + 1 / z)**2 / 9
    characteristic = t * (t**2 - (a + b) * t + a * b * (1 - overlap2))
    require(cancel((t * eye(3) - matrix).det() - characteristic) == 0,
            "exact characteristic polynomial")
    closed_product = matrix[0, 1] * matrix[1, 2] * matrix[2, 0]
    sine = (z - 1 / z) / (2 * I)
    sine_double = (z**2 - 1 / z**2) / (2 * I)
    imaginary = (closed_product - closed_product.subs(z, 1 / z)) / (2 * I)
    require(cancel(imaginary - a * b * (a - b) * (sine_double - 2 * sine) / 27) == 0,
            "exact signed cyclic product")


def same_zero():
    source = Path(__file__).with_name(PHASE_SOURCE)
    require(sha256(source.read_bytes()).hexdigest() == PHASE_SHA256,
            "published prime-phase source digest")
    phase = run_path(str(source))
    outer, inner = (phase["load_source"](*entry) for entry in phase["SOURCES"])
    witness, = (row for row in inner["WITNESSES"] if row[2] == ORDINAL)
    _, log_scale, _, lift, numerators, bounds, spread_cap = witness
    endpoints = tuple(arb(v) / inner["DYADIC_DENOMINATOR"] for v in numerators)
    hardy_sign = outer["hardy_sign"]
    lo, hi = endpoints
    sign = hardy_sign(lo)
    for _ in range(24):
        mid = (lo + hi) / 2
        if hardy_sign(mid) == sign:
            lo = mid
        else:
            hi = mid
    height = phase["zero_height"](ORDINAL, endpoints, (lo, hi), hardy_sign)
    theta244, theta724, theta804 = ((1 - arb(s) / 1734).acos() for s in (244, 724, 804))
    period = 2 * arb.pi()
    first_clock = (theta724 - theta244) * height / period
    first_lift = first_clock.floor().unique_fmpz()
    require(first_lift is not None, "unique first-clock lift")
    u = first_clock - first_lift
    d = lift + (theta724 - theta804) * height / period
    require(arb(bounds[0]) < d < arb(bounds[1]), "published signed gauge angle")
    require(all(abs(u - wall) > arb("0.005") for wall in (0, arb(1) / 2, 1)),
            "strict first-clock stability")
    require(d > arb("6.790273e-9"), "the witness lies above the 29/21 narrower angle box")
    print(f"cited fixed-flow inputs: t={log_scale}, full-top spread <{spread_cap}")
    return height, u, d


def phase_and_flavor(height, d):
    phase2, phase3 = (acb(0, height * arb(p).log()).exp() for p in (2, 3))
    z = acb(0, height * (arb(2) / 3).log()).exp()
    require((z - phase2 * phase3.conjugate()).contains(0), "relative phase convention")
    factor = 1 - acb(0, 2 * arb.pi() * d).exp()
    optimum = -factor.conjugate() / abs(factor)
    error2, error3 = (abs((clock * optimum.conjugate()).arg()) for clock in (phase2, phase3))
    relative_error = abs(z.arg())

    a, b = arb(2), arb(1)
    c, s = z.real, z.imag
    gap = ((a - b)**2 + 4 * a * b * ((1 + 2 * c) / 3)**2).sqrt()
    low, high = (a + b - gap) / 2, (a + b + gap) / 2
    require(0 < low < high, "nondegenerate positive shifted eigenvalues")
    matrix = acb_mat([[(a + b * z**(j - k)) / 3 for k in range(3)] for j in range(3)])
    product = matrix[0, 1] * matrix[1, 2] * matrix[2, 0]
    expected_imaginary = a * b * (a - b) * (2 * s * c - 2 * s) / 27
    require(product.imag.overlaps(expected_imaginary), "direct complex cyclic product")
    j_abs = abs(a - b) * abs(s) / (6 * (2 + c) * gap)
    require(j_abs.overlaps(abs(product.imag) / (low * high * gap)) and j_abs > 0,
            "positive J and direct spectral quotient")

    identity = acb_mat([[int(j == k) for k in range(3)] for j in range(3)])
    projector = (matrix - low * identity) * (matrix - high * identity) / (low * high)
    endpoint = 1 / (4 + 2 * c).sqrt()
    middle = abs(1 + z) * endpoint
    for row, modulus in enumerate((endpoint, middle, endpoint)):
        require(projector[row, row].imag.contains(0)
                and projector[row, row].real.overlaps(modulus**2),
                "light projector and direct kernel moduli")
    return (
        ("Re(z)", c, "0.19823917", "0.19823918"),
        ("Im(z)", s, "-0.98015368", "-0.98015367"),
        ("|J|", j_abs, "0.04494806", "0.04494807"),
        ("|V_1d|=|V_3d|", endpoint, "0.47692219", "0.47692220"),
        ("|V_2d|", middle, "0.73830240", "0.73830242"),
        ("relative arc error (rad)", relative_error, "1.37123521", "1.37123522"),
        ("p=2 absolute error (rad)", error2, "1.30762725", "1.30762727"),
        ("p=3 absolute error (rad)", error3, "2.67886246", "2.67886248"),
    )


def ckm_reference():
    # 1 TeV Table 2 marginal inputs in arXiv:2510.01312v2, treated as a box.
    angle12 = arb("0.22704", "0.00082")
    angle23 = arb("0.04275", "0.00042")
    angle13 = arb("0.00377", "0.00008")
    phase = arb("1.139", "0.023")
    s12, c12 = angle12.sin_cos()
    s23, c23 = angle23.sin_cos()
    s13, c13 = angle13.sin_cos()
    e = acb(0, phase).exp()
    d_column = (c12 * c13, abs(s12 * c23 + c12 * s23 * s13 * e),
                abs(s12 * s23 - c12 * c23 * s13 * e))
    bounds = (("0.974", "0.975"), ("0.224", "0.227"), ("0.008", "0.010"))
    for value, (lower, upper) in zip(d_column, bounds, strict=True):
        require(arb(lower) < value < arb(upper), "strict reference d-column enclosure")
    separation = min(Fraction(left[0]) - Fraction(right[1])
                     for left, right in zip(bounds, bounds[1:]))
    require(separation / 2 == Fraction("0.107"),
            "minimum separation of sourced enclosure intervals")
    return bounds


def main():
    ctx.prec, ctx.threads = 192, 1
    exact_identities()
    height, u, d = same_zero()
    for label, value in (("gamma", height), ("u", u), ("d (turns)", d)):
        print(f"{label} = {value.str(25)}")
    for label, value, lower, upper in phase_and_flavor(height, d):
        require(arb(lower) < value < arb(upper), f"strict enclosure for {label}")
        print(f"{label} in ({lower}, {upper})")
    print(f"reference d-column enclosures (ud, cd, td) = {ckm_reference()}")
    print("minimum L-infinity error > 0.107 for all row permutations")


if __name__ == "__main__":
    main()
