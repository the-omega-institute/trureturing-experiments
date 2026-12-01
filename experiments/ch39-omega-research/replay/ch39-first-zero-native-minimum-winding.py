#!/usr/bin/env python3
"""Certify the first two winding costs for the native, same-flat routing."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import floor, prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpz_mat


HERE = Path(__file__).resolve().parent
EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension"
SOURCE_HASHES = {
    EXTENSION + ".md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    EXTENSION + ".py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-first-zero-winding-holdout-design.md":
        "4e9123eb78e92c6357fb1cca9ec3090521b3e665b1a01dda09deaa119cc4b564",
    "ch39-first-zero-winding-holdout-score.md":
        "4748d11674bd01f3ed02daf31761eb534bdc3ba7b9848a09f8d1838bd90f3909",
    "ch39-first-zero-winding-holdout-score.py":
        "409d8a607ecdddb1030d5b3874b404fe82d61d3b96230fd58e5e32e999bb22a7",
    "ch39-first-zero-traceless-flat-completion.md":
        "69c66f58977e32d7cdc712e69a2845e4c184653935613eb9d1d5fd84d0b4c302",
    "ch39-global-finite-energy-dirac-threshold-window.md":
        "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
}

MU0 = 1000
KK_MIN, KK_MAX = 10**16, 3 * 10**16
GAP = Fraction(3, 100)
OUTER = tuple(map(Fraction, ("2.49648e-13", "7.48945e-13")))
PROPER_INNER = tuple(map(Fraction, ("2.49649e-13", "7.48944e-13")))
BOTH_INNER = tuple(map(Fraction, ("3.33173e-13", "7.48944e-13")))
RESIDUAL_CAP = Fraction("7.5e-13")
FIELDS = ((1, 1), (-4, -1), (2, -1), (-3, 1), (6, -1))  # (6Y, flavor sign)

# Encapsulated from the local minimum-resonance-winding arithmetic certificate.
DYADIC_BITS = 192
DYADIC_FLOORS = (
    5819393227391831216458556860007800896569578676974108058895,
    6605604786719268526394023241856065801779993068466799463116,
)
Q = 2**168
S = 2**106
REDUCTION = (
    (349243, 481695, 830681),
    (-207273, 1690163, 1586456),
    (-2192857, -246590, -2292455),
)
REJECTED = (349243, 481695, 830681)
FIRST = (905759, -726773, 74906)
SECOND = (698486, 963390, 1661362)


def ball(value):
    rational = Fraction(value)
    return arb(rational.numerator) / rational.denominator


def interval_ball(bounds):
    lower, upper = map(ball, bounds)
    return lower.union(upper)


def centered(angle):
    integer = (angle + ball("1/2")).floor().unique_fmpz()
    assert integer is not None, angle
    residual = angle - int(integer)
    assert abs(residual) < ball("1/2")
    return residual


def first_zero_phases():
    zero = acb.zeta_zero(1)
    gamma = zero.imag
    counts = tuple(arb(height).zeta_nzeros().unique_fmpz() for height in (14, 15))
    assert counts == (0, 1) and 14 < gamma < 15 and zero.real == ball("1/2")
    angles = [(1 - ball(Fraction(chord, 1734))).acos() for chord in (244, 724, 804)]
    phases = tuple(gamma * (angle - angles[0]) / (2 * arb.pi()) for angle in angles[1:])
    denominator = 2**DYADIC_BITS
    dyadics = tuple((Fraction(n, denominator), Fraction(n + 1, denominator)) for n in DYADIC_FLOORS)
    for phase, (lower, upper) in zip(phases, dyadics):
        assert ball(lower) < phase < ball(upper)
    print("zeta counts N(14), N(15):", counts, "gamma_1:", gamma.str(32))
    print("phase intervals [n,n+1]/2^192, n:", DYADIC_FLOORS)
    return phases, dyadics


def native_spectral_gaps(phases):
    x, y = phases
    delta = x - y
    gap = ball(GAP)
    for charge, flavor_sign in FIELDS:
        p = centered(flavor_sign * x + charge * delta)
        r = centered(flavor_sign * y - charge * delta)
        assert p**2 + r**2 > gap  # G_u dominates the identity.
    p, r = centered(x), centered(y + ball("1/2"))
    assert 2 * (p - r / 2)**2 + r**2 / 6 > gap
    assert Fraction(1, 32) > GAP  # Noncentral v momenta, using G_v >= I/8.
    assert Fraction(1, 4) > GAP  # Noncentral momenta of each added u line.

    # The difference of the two added-line phases modulo Z is independent of eta.
    coefficients = tuple(3 * eps + q for q, eps in FIELDS)
    assert coefficients == (4, -7, -1, 0, 3)
    q_gap = centered(2 * coefficients[0] * delta)**2 / 2
    assert q_gap > ball("2e-6")
    assert KK_MIN * q_gap.sqrt() > arb("1.4e13")
    for coefficient in (-7, -1, 3):
        assert centered(2 * coefficient * delta)**2 / 2 > gap
    q_component = abs(centered(coefficients[0] * delta)) - ball("1/8")
    assert q_component > 0 and q_component**2 > gap
    assert 2 * Fraction(1, 8)**2 > GAP  # All L when |eta| >= 1/8.
    print("native delta, uniform Q squared gap:", delta.str(20), q_gap.str(20))


def check_heat_bounds(pi):
    beta = arb(3).sqrt() / pi
    assert beta > ball("1/2")
    coth = (3 * beta / 2).coth()
    rho = (-pi**2 / 4).exp()
    small_time = 12 * pi * ball("3/5").sqrt() * coth / 3 * (8 * rho) / (1 - rho**3)**2
    large_time = 6 * coth * (1 + 2 * arb(-3).exp() / (1 - arb(-9).exp()))**2
    assert 3 * pi**2 / 4 > 6
    assert small_time < arb("9.74") and large_time < arb("10.69") < 11

    assert (1 + (32 * pi).sqrt())**2 < 144
    assert 1 + 2 / (ball("1/2").exp() - 1) < 5
    assert 12 / (1 - ball("-1/2").exp())**2 < 80
    assert 4 * 144 * 5 + 80 < 3000
    print("uniform F' heat bounds at A <= 3 and A >= 3:",
          small_time.str(14), large_time.str(14))


def heavy_bounds(pi, a_min):
    """Bound each inverse coupling and each of its t, log(KK) derivatives."""
    gap = ball(GAP)
    derivative = 2 * 3000 / (3 * pi) * (-gap * (a_min - 1)).exp()
    return derivative / (gap * a_min), derivative


def physical_bands(phases, exposure):
    pi = arb.pi()
    b23 = Fraction(23, 6)
    j_projection = (b23, Fraction(-111, 10), Fraction(109, 15))
    traces = tuple(tuple(map(Fraction, row)) for row in (
        ("1/10", "3/2", 1), ("4/5", 0, "1/2"), ("1/5", 0, "1/2"),
        ("3/10", "1/2", 0), ("3/5", 0, 0),
    ))
    j_weights = tuple(sum(p * v for p, v in zip(j_projection, row)) for row in traces)
    f_weights = tuple(row[1] - row[2] + Fraction(5, 44) * j
                      for row, j in zip(traces, j_weights))
    assert tuple(map(sum, zip(*traces))) == (2, 2, 2)
    assert j_weights == (-9, Fraction(67, 10), Fraction(22, 5),
                         Fraction(-22, 5), Fraction(23, 10))
    assert f_weights == (Fraction(-23, 44), Fraction(23, 88), 0, 0, Fraction(23, 88))
    j_norm = ball(sum(map(abs, j_projection)))
    f_norm = 2 + ball("5/44") * j_norm

    base = tuple(4 * pi * ball(1 / Fraction(g)**2) for g in ("0.467453", "0.63811", "1.0583"))
    j0 = sum(ball(p) * a for p, a in zip(j_projection, base))
    light_j = 44 / (15 * pi)
    w_star = -j0 / light_j
    t_star = (2 * pi * (base[1] - base[2]) - 2 * w_star / 3) / ball(b23)
    slope = ball(b23) / (2 * pi)
    mu_star = MU0 * t_star.exp()
    sharp_mass = mu_star * (-w_star / 2).exp()
    mass_coefficient = ball("10/3").sqrt()

    native_spectral_gaps(phases)
    check_heat_bounds(pi)

    # Coarse global upper endpoint. Only the two added Q ground modes
    # may raise F without the heavy bound. The L modes cancel in F.
    upper_time = t_star + 2
    assert (KK_MIN / (MU0 * upper_time.exp()))**2 > 700
    coarse_heavy, _ = heavy_bounds(pi, 700)
    q_exposure = exposure(arb("1.4e13"), upper_time, True)
    q_f = 2 * ball(-f_weights[0]) * 2 / (3 * pi) * q_exposure
    q_j = 2 * ball(-j_weights[0]) * 2 / (3 * pi) * q_exposure
    assert t_star > 0 and -2 * slope < arb("-1.2")
    assert q_f < arb("0.85") and q_j < 13 and coarse_heavy < arb("2.37e-8")
    assert -2 * slope + q_f + f_norm * coarse_heavy < 0
    assert j0 + q_j + j_norm * coarse_heavy < 0  # |eta| >= 1/8.
    print("coarse endpoint: F baseline, maximum two-Q F and J, per-coupling tail:",
          *[v.str(14) for v in (-2 * slope, q_f, q_j, coarse_heavy)])

    # Near eta=0 the Q gap is restored, so only the two L ground modes remain.
    time_pad = ball("0.01")
    assert (KK_MIN / (MU0 * (t_star + time_pad).exp()))**2 > 39000
    heavy, derivative = heavy_bounds(pi, 39000)
    j_error, f_error = j_norm * heavy, f_norm * heavy
    time_error = arb("1e-490")
    assert heavy < arb("1e-500")
    assert f_error / slope < time_error < time_pad
    assert t_star - time_pad > 0
    cutoff_mass = KK_MIN * mass_coefficient * ball("8e-13")
    cutoff_j = j0 + 2 * light_j * exposure(cutoff_mass, t_star + time_pad, True) + j_error
    assert cutoff_j < arb("-0.10")
    # Optional positive-spectrum convention at eta=0 and its massless continuation.
    assert j0 + j_error < 0
    assert j0 + 2 * light_j * (t_star - time_error) - j_error > 0

    proper = tuple(map(Fraction, ("13673.79466389255526535858200250",
                                  "13673.79466389255526535858200252")))
    proper_lo, proper_hi = map(ball, proper)
    assert j0 + 2 * light_j * exposure(proper_lo, t_star - time_error, True) - j_error > 0
    assert j0 + 2 * light_j * exposure(proper_hi, t_star + time_error, True) + j_error < 0
    assert ball(OUTER[0]) < proper_lo / (mass_coefficient * KK_MAX)
    assert proper_hi / (mass_coefficient * KK_MIN) < ball(OUTER[1])
    assert ball(PROPER_INNER[0]) * mass_coefficient * KK_MAX > proper_hi
    assert ball(PROPER_INNER[1]) * mass_coefficient * KK_MIN < proper_lo
    assert ball(BOTH_INNER[0]) * mass_coefficient * KK_MAX > sharp_mass
    assert ball(BOTH_INNER[1]) * mass_coefficient * KK_MIN < sharp_mass
    assert OUTER[0] < PROPER_INNER[0] < BOTH_INNER[0] < BOTH_INNER[1] == PROPER_INNER[1] < OUTER[1]
    assert OUTER[1] < RESIDUAL_CAP < Fraction("8e-13")
    assert MU0 < sharp_mass < mu_star < KK_MIN * ball(GAP).sqrt()
    assert arb("4.9e13") < MU0 * (t_star - time_error).exp()
    assert MU0 * (t_star + time_error).exp() < arb("5.1e13")

    # On the outer band, F=0 defines t(log KK). Along this curve the
    # light J slope in log KK is strictly negative, even after both tail derivatives.
    assert 4000 < KK_MIN * mass_coefficient * ball(OUTER[0])
    assert KK_MAX * mass_coefficient * ball(OUTER[1]) < 42000
    f_derivative = f_norm * derivative
    assert slope > f_derivative
    root_derivative = f_derivative / (slope - f_derivative)
    assert (-(arb(42000) / (MU0 * (t_star - time_error).exp()))**2).exp() > ball("99/100")
    assert arb(-16).exp() < ball("1/100")
    j_curve_derivative = 2 * light_j * (root_derivative - ball("98/100"))
    j_curve_derivative += j_norm * derivative * (1 + root_derivative)
    assert j_curve_derivative < -1

    common = base[2] + 7 * t_star / (2 * pi)
    common_error = heavy + 7 * time_error / (2 * pi)
    assert arb("38.66617") < common - common_error
    assert common + common_error < arb("38.66619")
    print("mu* (GeV), W*, A*:", *(v.str(25) for v in (mu_star, w_star, common)))
    print("near per-coupling tail, cutoff upper J, upper dJ/dlog(KK) on F=0:",
          heavy.str(14), cutoff_j.str(14), j_curve_derivative.str(14))
    print("sharp and proper masses (GeV):", sharp_mass.str(30), interval_ball(proper).str(30))
    print("outer, proper inner, both inner:", OUTER, PROPER_INNER, BOTH_INNER)
    return mass_coefficient, sharp_mass, interval_ball(proper)


def residual(triple, dyadics):
    a, b, k = triple
    endpoints = [sorted((coefficient * lo, coefficient * hi))
                 for coefficient, (lo, hi) in zip((a, b), dyadics)]
    lower, upper = (sum(side) - k for side in zip(*endpoints))
    assert max(abs(lower), abs(upper)) < Fraction(1, 2)
    minimum = Fraction(0) if lower <= 0 <= upper else min(abs(lower), abs(upper))
    return minimum, max(abs(lower), abs(upper))


def enumerate_triples(winding, eta_max, dyadics):
    """Enumerate the rounded enclosing box using its unimodular reduced basis."""
    rounded = []
    for lo, hi in dyadics:
        nearest = floor(Q * lo + Fraction(1, 2))
        assert nearest == floor(Q * hi + Fraction(1, 2))
        rounded.append(nearest)
    qx, qy = rounded
    lattice = fmpz_mat(((S, 0, qx), (0, S, qy), (0, 0, -Q)))
    transform = fmpz_mat(REDUCTION)
    assert transform.det() == 1
    inverse = (transform * lattice).inv()
    box = S * winding, S * winding, Q * eta_max + winding
    limits = tuple(floor(sum(abs(Fraction(str(inverse[i, j]))) * box[i] for i in range(3)))
                   for j in range(3))
    assert limits == (3, 1, 0)

    candidates = []
    for coefficients in product(*(range(-bound, bound + 1) for bound in limits)):
        a, b, k = (sum(coefficients[i] * REDUCTION[i][j] for i in range(3)) for j in range(3))
        if (a, b) > (0, 0) and max(abs(a), abs(b)) <= winding and abs(a*qx + b*qy - k*Q) <= box[2]:
            candidates.append((a, b, k))
    candidates.sort(key=lambda triple: max(map(abs, triple[:2])))
    print("winding cap, rounded phases:", winding, rounded)
    print("coefficient limits, vectors tested:", limits, prod(2 * bound + 1 for bound in limits))
    print("integer box candidates:", candidates)
    return tuple(candidates)


def main():
    ctx.prec, ctx.threads = 256, 1
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    exposure = run_path(str(HERE / (EXTENSION + ".py")))["exposure"]
    phases, dyadics = first_zero_phases()
    mass_coefficient, sharp_mass, proper_mass = physical_bands(phases, exposure)
    assert enumerate_triples(905759, RESIDUAL_CAP, dyadics) == (REJECTED, FIRST)
    assert enumerate_triples(963390, RESIDUAL_CAP, dyadics) == (REJECTED, FIRST, SECOND)
    rejected = residual(REJECTED, dyadics)
    assert OUTER[0] - rejected[1] > Fraction("5.32e-14")
    print("rejected eta:", interval_ball(rejected).str(23))
    for triple, margin in ((FIRST, Fraction("1.83e-13")), (SECOND, Fraction("5.96e-14"))):
        eta = residual(triple, dyadics)
        assert min(eta[0] - BOTH_INNER[0], BOTH_INNER[1] - eta[1]) > margin
        dimensionless = mass_coefficient * interval_ball(eta)
        scales = sharp_mass / dimensionless, proper_mass / dimensionless
        assert all(KK_MIN < scale < KK_MAX for scale in scales)
        print("mark:", triple, "eta:", interval_ball(eta).str(23),
              "sharp/proper KK (GeV):", *(scale.str(23) for scale in scales))
    print("minimum and runner-up, modulo simultaneous sign: 905759, 963390")


if __name__ == "__main__":
    main()
