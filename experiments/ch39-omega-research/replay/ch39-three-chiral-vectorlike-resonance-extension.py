#!/usr/bin/env python3
"""Interval replay for two resonant Dirac lepton doublets on the native torus."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-global-finite-energy-dirac-threshold-window.md":
        "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
    "ch39-source-clock-gauge-mismatch-light-mode.md":
        "fd48411db8575694a570fb729b3a492b999ee8cc05b743fbdb6fd7e6d2cd27af",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md":
        "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
    "ch39-native-plaquette-finite-wilson-flavor-kinetic.md":
        "4b36faf1819f3062e8b7aeafd340b926ab29ef10ebe75c08a9661181cc36de03",
}
F = Fraction
MU0 = 1000
KK_LOW, KK_HIGH = 10**16, 3 * 10**16
SHORT_MASS_LOW, SHORT_MASS_HIGH = F(9, 10**13), F(92, 10**14)
CENTER = (F(1, 3), F(1, 6))
SHIFT = (F(1, 6), F(1, 3))
DX_LOW, DX_HIGH = F(499, 10**15), F(501, 10**15)
# Label, 6Y and choice of fundamental (+) or dual (-). Each doublet has two weights.
FIELDS = (("Q", 1, 1), ("U", -4, -1), ("D", 2, -1),
          ("L", -3, 1), ("E", 6, -1), ("N", 0, -1))


def arb_fraction(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def phase(z, line, shift, charge, flavor_sign):
    x, y = z
    shift_x, shift_y = shift
    return (line * flavor_sign * (x + shift_x) + charge * (x - y),
            line * flavor_sign * (y + shift_y) - charge * (x - y))


def resonance_table(z, lines):
    return tuple(
        (name, tuple(line for line, shift in lines
                     if all(angle % 1 == 0 for angle in phase(z, line, shift, charge, sign))))
        for name, charge, sign in FIELDS
    )


def check_flux_and_phases():
    no_shift = (0, 0)
    lines = ((1, no_shift), (1, SHIFT), (-1, SHIFT))
    assert 6 * SHIFT[0] == 1 and 6 * SHIFT[1] == 2
    assert resonance_table(CENTER, lines) == (
        ("Q", ()), ("U", ()), ("D", ()), ("L", (1, -1)), ("E", ()), ("N", ())
    )
    assert resonance_table((F(1, 5), -F(1, 5)), ((1, no_shift), (-1, no_shift))) == (
        ("Q", ()), ("U", ()), ("D", (-1,)), ("L", (1,)), ("E", ()), ("N", ())
    )
    # B_2 = P B_{-3}, P swaps the two components and preserves the short Gram.
    for z in ((1, 0), (0, 1)):
        assert phase(z, -1, no_shift, 2, -1) == phase(z, 1, no_shift, -3, 1)[::-1]
    zero = (0, 0)
    for line, shift in lines:
        for name, q, eps in FIELDS:
            at_center = phase(CENTER, line, shift, q, eps)
            reduced = tuple(a % 1 for a in at_center)
            derivatives = (line * eps, line * eps + 2*q)
            assert derivatives[0] in (-1, 1) and derivatives[1] % 2 == 1
            if reduced == zero:
                assert name == "L" and abs(derivatives[1]) == (5 if line == 1 else 7)
                assert all(abs(k) <= 1 for k in at_center)
            else:
                distance = max(min(a, 1-a) for a in reduced)
                assert distance >= F(1, 6)
                assert distance - (1+2*abs(q)) * DX_HIGH > F(1, 10)

    lower_square = F(5, 6) * (2 * DX_LOW)**2
    upper_square = F(5, 6) * (2 * DX_HIGH)**2 + F(49, 2) * (DX_HIGH - DX_LOW)**2
    assert SHORT_MASS_LOW**2 < lower_square <= upper_square < SHORT_MASS_HIGH**2
    assert (1 - 7 * DX_HIGH)**2 > F(1, 100)  # the next momentum of a light field
    assert F(1, 3) - DX_HIGH > F(1, 4)  # both long-line coordinates
    long_period_gram = ((2, 3), (3, 6))
    long_gram_trace = long_period_gram[0][0] + long_period_gram[1][1]
    assert F(2, long_gram_trace) * F(1, 4)**2 > F(1, 100)

    # Wedge and plaquette arithmetic in order 12,13,14,23,24,34.
    u = (1, 0, 0, 0, 0, 0)
    v = (0, 1, -1, 1, -1, 3)
    w = tuple(-a-b for a, b in zip(u, v))
    fluxes = (u, v, w, u, tuple(-a for a in u))
    assert tuple(map(sum, zip(*fluxes))) == (0,) * 6
    assert tuple(f[0]*f[5]-f[1]*f[4]+f[2]*f[3] for f in fluxes) == (0, 0, 3, 0, 0)
    for flux, expected in zip(fluxes, (7, 3, 0, 7, 7)):
        a, b, c, d, e, f = flux
        faces = (*flux, -a-b-c, a-d-e, b+d-f, c+e+f)
        assert max(map(abs, faces)) < 169 and faces.count(0) == expected
    assert 3 * (17+7**2) - 5 * (17+3**2) - 4 * 17 == 0


def exposure(mass, log_scale, proper_time):
    scale = MU0 * log_scale.exp()
    if proper_time:
        return (((mass / scale)**2).expint(1) - ((mass / MU0)**2).expint(1))/2
    # Every endpoint here is strictly above its test mass.
    assert scale > mass >= MU0
    return (scale / mass).log()


def between(value, lo, hi):
    assert arb(lo) < value < arb(hi), (value, lo, hi)


def main():
    ctx.threads, ctx.prec = 1, 192
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    original = run_path(str(HERE / "ch39-global-finite-energy-dirac-threshold-window.py"))
    required_j, _, _ = original["check_spectrum_and_boundary"]()
    check_flux_and_phases()

    pi = arb.pi()
    ai = tuple(4*pi / arb_fraction(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    b23 = arb_fraction(F(23, 6))
    j_per_exposure = 44/(15*pi)
    required_w = required_j / j_per_exposure
    t_star = (2*pi*(ai[1]-ai[2]) - 2*required_w/3) / b23
    mu_star = MU0 * t_star.exp()
    a_star = ai[2] + 7*t_star/(2*pi)
    between(required_w, "43.46311401", "43.46311402")
    between(t_star, "24.63564604", "24.63564605")
    between(mu_star, "5.00178e13", "5.00179e13")
    between(a_star, "38.66617", "38.66619")
    sharp_mass = mu_star * (-required_w/2).exp()
    between(sharp_mass, "18248.61", "18248.62")
    assert t_star < required_w < 2*t_star
    maximum_proper = exposure(arb(MU0), t_star, True)
    assert maximum_proper < required_w < 2*maximum_proper
    proper_low, proper_high = arb(13673), arb(13675)
    assert 2*exposure(proper_low, t_star, True) > required_w
    assert 2*exposure(proper_high, t_star, True) < required_w

    # Uniform trace and full-integral bound on the physical rectangle.
    t_lo, t_hi = t_star - arb("0.01"), t_star + arb("0.01")
    assert (arb(KK_LOW) / (MU0*t_hi.exp()))**2 > 10**4
    assert 1+(32*pi).sqrt() < 12
    assert arb(3).sqrt()/pi > arb("0.5")
    assert 1+2/(arb("0.5").exp()-1) < 5
    assert 12/(1-arb("-0.5").exp())**2 < 80 and 4*144*5 + 80 < 3000
    heavy = 2 * 30/(3*pi) * arb("-99.99").exp()
    assert heavy < arb("1e-40")
    j_error = arb_fraction(F(111, 5)) * heavy
    f_error = 2*heavy + arb_fraction(F(5, 44))*j_error
    assert f_error < b23*arb("0.01")/(2*pi)
    root_t_error = 2*pi*f_error/b23
    assert root_t_error < arb("1e-40")
    assert 1e3 < KK_LOW*SHORT_MASS_LOW < KK_HIGH*SHORT_MASS_HIGH < 3e4
    between(ai[2]+7*t_lo/(2*pi)-heavy, "38.65", "38.68")
    between(ai[2]+7*t_hi/(2*pi)+heavy, "38.65", "38.68")

    cases = (
        ("sharp", False, "1.26", "-0.71", "18248.61", "18248.62", "17850", "18660"),
        ("proper-time", True, "0.72", "-1.25", "13673", "13675", "13370", "13980"),
    )
    for name, proper_time, low_face, high_face, eq_lo, eq_hi, mass_lo, mass_hi in cases:
        low_kk_j = (2*j_per_exposure*exposure(arb_fraction(KK_LOW*SHORT_MASS_HIGH),
                                             t_lo, proper_time) - required_j)
        high_kk_j = (2*j_per_exposure*exposure(arb_fraction(KK_HIGH*SHORT_MASS_LOW),
                                              t_hi, proper_time) - required_j)
        assert low_kk_j - j_error > arb(low_face)
        assert high_kk_j + j_error < arb(high_face)

        # At a crossing the equivalent equal mass lies between the two light masses.
        assert 2*exposure(arb(eq_lo), t_star-root_t_error, proper_time) > (
            required_w + j_error/j_per_exposure
        )
        assert 2*exposure(arb(eq_hi), t_star+root_t_error, proper_time) < (
            required_w - j_error/j_per_exposure
        )
        mass_ratio = arb_fraction(SHORT_MASS_HIGH/SHORT_MASS_LOW)
        assert arb(mass_lo) < arb(eq_lo)/mass_ratio and arb(eq_hi)*mass_ratio < arb(mass_hi)
        print(name, "J lower and upper bounds on KK faces:",
              str(low_kk_j-j_error), str(high_kk_j+j_error))
        print(name, "individual crossing masses (GeV):", (mass_lo, mass_hi))

    print("central required exposure, crossing energy, inverse coupling:",
          str(required_w), str(mu_star), str(a_star))
    print("equal masses (GeV): sharp", str(sharp_mass), "proper-time (13673, 13675)")
    print("phase box area:", str((DX_HIGH-DX_LOW)**2),
          "heavy per-coupling bound:", str(heavy))


if __name__ == "__main__":
    main()
