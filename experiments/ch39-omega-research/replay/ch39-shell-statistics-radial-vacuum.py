#!/usr/bin/env python3
"""Replay the Einstein-frame obstruction for the original six Wilson candidates."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-periodic-scalars-all-angle-radial.py":
        "737d578ce0ba42bc04afb1a3f16765125751da43a0d2d7e82752a9de4eaa2917",
    "ch39-three-scale-reflected-zero-pairs.py":
        "9b2a8ed01d3855e841b8c79a0f9aa55bb5cef98a2ab6a3b333d6f5dc39171473",
    "ch39-two-fixed-mass-actual-zeros.py":
        "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
}
INNER_LIMIT = "6.90e-9"
OUTER_LIMITS = ("93.34e-9", "93.49e-9")
SCALAR_LIMIT = "93.5e-9"
CURVATURE = ("4.2566196", "33.888472")


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def load_source(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"pinned source: {name}")
    return run_path(str(path))


def ball(rational):
    return arb(rational.numerator) / rational.denominator


def shifted_coefficients(power, argument_weight):
    """Coefficients of f, x*f' and x^2*f'' in P(M^power*f(x))/M^power."""
    low, high = power - 4, power - 12
    return low * high, argument_weight * (low + high + argument_weight), argument_weight**2


def main():
    ctx.prec, ctx.threads = 192, 1
    radial, pairs, outer = (load_source(name) for name in SOURCES)
    pi = arb.pi()
    root_five = arb(5).sqrt()
    mass_kk = outer["KK"]
    fields = outer["FIELDS"]
    beta = Fraction(fields[0][-1], mass_kk)
    mass_sq = ball(beta**2)
    require(mass_kk == 2 * 10**16 and beta == Fraction("5e-8"), "reference scales")

    # R^4, R^0 and R^-4 in Jordan frame, with the same R^-8 Weyl factor.
    local_powers = tuple(8 - jordan for jordan in (4, 0, -4))
    require(local_powers == (4, 8, 12), "local Einstein powers")
    require(tuple(shifted_coefficients(p, 0)[0] for p in local_powers) == (0, -16, 0),
            "eliminate the two endpoint powers")
    require(shifted_coefficients(12, -2) == (0, -12, 4), "massive winding kernel")
    require(shifted_coefficients(12 - 2, 1) == (-12, 5, 1), "thermal kernel")
    require(Fraction(mass_kk**12, mass_kk**8) == 16 * 10**64, "Einstein potential units")

    diameter = radial["DIAMETER"]
    shells, points = radial["winding_shells"]()
    require(diameter == 12 and points == 122460, "oriented diameter-12 representatives")
    shell_sum = Fraction(0)
    for length, counts in shells.items():
        count = sum(counts.values())
        require(10 * sum(harmonic**2 * n for harmonic, n in counts.items()) == length * count,
                f"coordinate-pair symmetry at 5*q_*={length}")
        shell_sum += Fraction(125 * count, length**3)
    q_max = Fraction(max(shells), 5)
    require(q_max == Fraction("172.8"), "largest q_* in the diameter cut")
    require(Fraction("43.31648126") < shell_sum < Fraction("43.31648128"), "exact shell sum")
    tail = Fraction(80, diameter**2) + Fraction(20, diameter**4)

    massive = sum(weak * color * copies for _, weak, color, copies, mass in fields if mass)
    charges = max(abs(q) for q, _, _, _, _ in fields)
    require(massive == 153 and {mass for *_, mass in fields} == {0, 10**9} and charges == 6,
            "positive-mass complex components and largest charge")
    cosine_floor = 1 - (2 * pi * charges * diameter * arb(SCALAR_LIMIT))**2 / 2
    kernel_floor = 1 - mass_sq * pi**2 * ball(q_max) / 2
    require(cosine_floor > 0 and kernel_floor > 0, "positive near-shell factors")
    scalar_floor = (12 * massive * mass_sq / (8 * root_five * pi**6)
                    * (ball(shell_sum) * cosine_floor * kernel_floor - ball(tail)))
    require(scalar_floor > arb("1.14123e-14"), "strict scalar radial lower bound")

    # Independently compose the pinned heat-kernel bounds with the oriented shell sum.
    fermion = {p: 8 * sum(weak * color * q**p for q, weak, color, _, _ in fields[:5])
               for p in (2, 4)}
    light = sum(weak * color * copies * q**2 for q, weak, color, copies, mass in fields if not mass)
    heavy = sum(weak * color * copies * q**2 for q, weak, color, copies, mass in fields if mass)
    w2 = fermion[2] + light + heavy
    w4 = fermion[4] + sum(weak * color * copies * q**4 for q, weak, color, copies, _ in fields)
    require((fermion[2], light, heavy, w2, w4) == (960, 60, 1194, 2214, 40518), "charge moments")
    # The 4D Gaussian and Poisson prefactors multiply to 1/(16*sqrt(5)).
    normalization = 1 / (16 * root_five)
    k = normalization * 6 * (2 * pi)**2 / pi**8
    finite_moment = ball(shell_sum / 2)
    full_moment = ball((shell_sum + tail) / 2)
    atten = 1 - mass_sq * pi**2 * ball(q_max) / 3
    zero_curve = k * ((light + heavy * atten) * finite_moment - fermion[2] * full_moment)
    cutoff = 10**6
    zeta_three_upper = sum(Fraction(1, j**3) for j in range(1, 129)) + Fraction(1, 2 * 128**2)
    outer_lo, outer_hi = map(arb, OUTER_LIMITS)
    near = (48 * w4 * outer_hi**2 * (20 * (1 + arb(cutoff).log()) + 10 * ball(zeta_three_upper))
            / (root_five * pi**4))
    far = k * w2 * ball(Fraction(320, cutoff**2) + Fraction(80, cutoff**4))
    curve_lo, curve_hi = map(arb, CURVATURE)
    require(zero_curve - near - far > curve_lo and k * w2 * full_moment < curve_hi,
            "fixed-connection curvature bounds")

    max_angle = arb(INNER_LIMIT)
    tangent = (pi * max_angle).tan()
    phase_correction = 14 * ball(beta) * (pi * max_angle).sin() * tangent
    thermal_cap = 7 * curve_hi * max_angle * tangent / pi
    require(phase_correction < arb("3.29e-22"), "fixed-phase correction")
    margin = arb("1.14123e-14") - thermal_cap - phase_correction
    require(margin > arb("1.18e-16") and margin * mass_kk**4 > arb("1.888e49"),
            "joint radial margin, including fixed phase, in both units")
    outer_margin = curve_lo * outer_lo - 2 * pi * ball(beta)
    require(outer_margin > arb("8.31e-8"), "outer angular margin for every positive temperature")
    require(0 < arb("6.817e-9") < arb("6.833e-9") < max_angle < outer_lo < outer_hi < arb(SCALAR_LIMIT),
            "full-top middle crossing box and scalar domain")

    print(f"Diameter {diameter}: {points} representatives, sum q_*^-3 = {ball(shell_sum).str(18)}")
    print(f"B lower estimate: {scalar_floor.str(18)} from {massive} massive complex components")
    print(f"Inner thermal cap: {thermal_cap.str(18)}, fixed-phase correction: {phase_correction.str(18)}")
    print(f"Inner strict radial margin > 1.18e-16 (1.888e49 GeV^4); outer force > 8.31e-8", flush=True)

    for branch, _, n, k_lift, endpoints, bounds, _ in pairs["WITNESSES"]:
        angle = pairs["isolate_angle"](outer, n, k_lift, endpoints, bounds)
        require(0 < abs(angle) < max_angle, f"{branch} angle of ordinal {n}")
    for n, angle in outer["angles"]():
        require(outer_lo < abs(angle) < outer_hi, f"outer angle of ordinal {n}")
    print("All six angular certificates replayed. The joint exclusion holds at the reference M.")


if __name__ == "__main__":
    main()
