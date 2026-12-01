#!/usr/bin/env python3
"""Certify the fixed-scale crossing arcs and their actual-zero density bounds."""

from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension"
BOUNDARY = "ch39-global-finite-energy-dirac-threshold-window"
ZERO_DENSITY = "ch39-actual-zero-native-gauge-threshold-resonance-density"
SOURCES = {
    EXTENSION + ".md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    EXTENSION + ".py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    BOUNDARY + ".md": "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
    BOUNDARY + ".py": "23bbb9bdc22623f13fa1294c5fbbb7e5c264b9588818d83220ee864b13443ff5",
    ZERO_DENSITY + ".md": "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    "ch39-six-magnetic-box-frequency.md":
        "de3cc5336eaeef2f8443e80aef6c3f33a46272d40d319ece6e26c9782579cf84",
}

MU0 = 1000
KK = 2 * 10**16
PHASE_UNIT = Fraction(1, 10**12)
MASS_UNIT = int(KK * PHASE_UNIT)
V_MAX = Fraction(1, 50)
SLABS = 64
B12, B23 = Fraction(109, 15), Fraction(23, 6)
J_TO_GAP = Fraction(5, 44)
HEAVY_GAP = Fraction(1, 100)
KINETIC_FACTORS = (5, 7)
PRECISION_LIMIT = Fraction(1, 1000)


def rat(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def interval(lo, hi):
    return rat(lo).union(rat(hi))


def check_sources_and_spectra():
    for name, expected in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    extension = run_path(str(HERE / (EXTENSION + ".py")))
    extension["check_flux_and_phases"]()
    boundary = run_path(str(HERE / (BOUNDARY + ".py")))
    required_j, _, _ = boundary["check_spectrum_and_boundary"]()
    ctx.prec, ctx.threads = 256, 1

    # Both rectangles satisfy |delta_x|, |delta_y| < 10^-12.
    assert (Fraction("1.05") + V_MAX) / 2 < 1
    phase = extension["phase"]
    center, shift = extension["CENTER"], extension["SHIFT"]
    short_gram_max = Fraction(5, 3)
    for line, flat_shift in ((1, (0, 0)), (1, shift), (-1, shift)):
        for name, charge, sign in extension["FIELDS"]:
            angles = tuple(a % 1 for a in phase(center, line, flat_shift, charge, sign))
            norm = 1 + 2 * abs(charge)
            displacement = norm * PHASE_UNIT
            if angles == (0, 0):
                assert name == "L" and flat_shift == shift
                k = 5 if line == 1 else 7
                assert abs(line * sign + 2 * charge) == k
                center_angle = phase(center, line, flat_shift, charge, sign)
                # Three sample directions determine the complete homogeneous quadratic form.
                for u, v in ((1, 0), (0, 1), (1, 1)):
                    point = (center[0] + PHASE_UNIT*(u+v)/2,
                             center[1] + PHASE_UNIT*(u-v)/2)
                    lifted = phase(point, line, flat_shift, charge, sign)
                    a, b = ((value-origin)/PHASE_UNIT
                            for value, origin in zip(lifted, center_angle, strict=True))
                    assert (4*a*a + 2*a*b + 4*b*b)/3 == light_square(Fraction(u), Fraction(v), k)
                assert 1 - displacement > Fraction(1, 10)
            else:
                distance = max(min(a, 1-a) for a in angles)
                assert distance - displacement > Fraction(1, 10)
            # 2||d a / d(u or v)||_G < sqrt(heavy gap).
            assert 4 * short_gram_max * 2 * displacement**2 < HEAVY_GAP

    # H_v eigenvalues are bounded using trace 8 and determinant 3.
    assert 2 * 6 - 3**2 == 3
    assert Fraction(1, 3) - PHASE_UNIT > Fraction(1, 4)
    assert Fraction(1, 8) * 2 * Fraction(1, 4)**2 > HEAVY_GAP
    assert 4 * Fraction(8, 3) * 2 * PHASE_UNIT**2 < HEAVY_GAP
    for k in KINETIC_FACTORS:
        least = light_square(Fraction("0.70"), Fraction(0), k)
        greatest = light_square(Fraction("1.05"), V_MAX, k)
        assert 10000**2 < MASS_UNIT**2 * least <= MASS_UNIT**2 * greatest < 20000**2

    # Exact elimination coefficients and remaining pairwise differences.
    assert B23 * Fraction(-4, 15) - B12 * Fraction(2, 3) == -Fraction(88, 15)
    d12 = (1 - B12 * J_TO_GAP) / B23
    assert d12 == Fraction(1, 22) and d12 - J_TO_GAP == -Fraction(3, 44)
    assert max(d12, J_TO_GAP, abs(d12 - J_TO_GAP)) == J_TO_GAP
    return required_j


def check_heavy_bounds(t_star, pi):
    largest_mu = MU0 * (t_star + rat("0.01")).exp()
    a_min = 10**5
    assert largest_mu < KK / 10  # Exact decoupling in the sharp prescription.
    assert (arb(KK) / largest_mu)**2 > a_min and a_min > 2
    assert 1 + (32*pi).sqrt() < 12  # Every rank-two lattice trace.
    assert arb(3).sqrt() / pi > rat("0.5")
    assert 1 + 2 / ((arb(1)/2).exp()-1) < 5
    assert 12 / (1-(-arb(1)/2).exp())**2 < 80
    trace_at_one = 3000
    assert 4 * 144 * 5 + 80 < trace_at_one
    # Each factor τλ e^(-τλ/2) is at most 2/e < 1.
    gap = rat(HEAVY_GAP)
    exposure_tail = (-gap * (a_min - 1)).exp() / (a_min * gap)
    time_tail = 2 * (-gap * (a_min - 1)).exp()
    phase_tail = (-(gap / 2) * (a_min - 2)).exp() / (a_min * gap / 2)
    h = rat("1e-210")
    for tail in (exposure_tail, time_tail, phase_tail):
        assert 2 * trace_at_one * tail / (3*pi) < h
    slope = rat(B23) / (2*pi)
    j_error = rat(B12 + B23) * 2 * h
    f_error = 2*h + rat(J_TO_GAP)*j_error
    assert f_error < slope * rat("0.01")
    assert f_error < slope / 10 and 10*f_error/(9*slope) < 10*h
    assert 10*h < rat("1e-50")
    assert 2 * 44 / (15*pi) < 2  # |J_t| from both light modes.
    assert rat(J_TO_GAP) * (j_error + 2*10*h) < rat("1e-200")
    assert rat(J_TO_GAP) * (j_error + (2+j_error)*10*h) < rat("1e-200")


def light_square(u, v, k):
    return 5*(u*u)/6 + k*k*(v*v)/2


def check_arc(name, proper_time, u_min, u_max, t_star, w_star, pi):
    u_min, u_max = Fraction(u_min), Fraction(u_max)
    e = rat("1e-200") if proper_time else arb(0)
    t_enclosure = t_star + interval("-1e-50", "1e-50") if proper_time else t_star
    scale = MU0 * t_star.exp()
    prefactor = 1 / (3*pi)  # (5/44)(44/15π)

    def residual(u, v):
        mass_squared = [MASS_UNIT**2 * light_square(rat(u), rat(v), k)
                        for k in KINETIC_FACTORS]
        if proper_time:
            weights = [((mass/scale**2).expint(1) - (mass/MU0**2).expint(1)) / 2
                       for mass in mass_squared]
        else:
            weights = [(scale**2/mass).log() / 2 for mass in mass_squared]
        return prefactor * (sum(weights) - w_star)

    def slope(u, v):
        scale_squared = (MU0 * t_enclosure.exp())**2
        downward = []
        for k in KINETIC_FACTORS:
            square = light_square(u, v, k)
            factor = arb(1)
            if proper_time:
                mass_squared = MASS_UNIT**2 * square
                factor = (-(mass_squared / scale_squared)).exp() - (-(mass_squared / MU0**2)).exp()
            downward.append(factor * 5*u/(6*square))
        return prefactor * sum(downward) + e * interval(-1, 1)

    # At fixed t_* the light exposures decrease with u and |v|.
    low_face, high_face = residual(u_min, V_MAX)-e, residual(u_max, 0)+e
    assert low_face > rat(PRECISION_LIMIT) and high_face < -rat(PRECISION_LIMIT)
    entire_slope = slope(interval(u_min, u_max), interval(-V_MAX, V_MAX))
    assert rat("0.1") < entire_slope < rat("0.4"), (name, entire_slope)

    def root_bracket(v):
        lo, hi = u_min, u_max
        for _ in range(44):
            middle = (lo + hi) / 2
            value = residual(middle, v)
            # Require strict separation from the omitted full-spectrum residual.
            assert abs(value) > e, (name, middle, v, value)
            if value > e:
                lo = middle
            else:
                hi = middle
        return lo, hi

    step = V_MAX / SLABS
    knots = [root_bracket(i*step) for i in range(SLABS+1)]
    coarea = arb(0)
    for i in range(SLABS):
        # Both signs of v use the same enclosure. The heavy term need not be even.
        u = interval(knots[i+1][0], knots[i][1])
        derivative = slope(u, interval(i*step, (i+1)*step))
        assert derivative > 0
        coarea += 2 * rat(step) / derivative
    coarea *= rat(PHASE_UNIT**2)
    bound = PHASE_UNIT**2 * 2*V_MAX / Fraction("0.4")
    assert bound == Fraction("1e-25")

    if proper_time:
        margin = PRECISION_LIMIT / 4
        center_lo, center_hi = knots[0]
        assert u_min + margin < center_lo <= center_hi < u_max - margin
        assert margin < V_MAX
        light_v_bound = sum(Fraction(k*k, 2) * V_MAX for k in KINETIC_FACTORS)
        light_v_bound /= Fraction(5, 6) * u_min**2
        assert prefactor * rat(light_v_bound) + e < 1  # |R_v| on the reduced surface.
        assert rat(B12 + B23) / (2*pi) + 2/(3*pi) + e < 3  # |D_ij,t|.
        assert 1 + 3*rat("1e-209") < 2
        assert PHASE_UNIT**2 / 8 == Fraction("1.25e-25")
    print(name, "u at v=0:", interval(*knots[0]).str(10),
          "full-strip downward slope:", entire_slope.str(5))
    print(name, "normalized face margins:", low_face.str(10), high_face.str(10))
    print(name, "coarea coefficient times 10^25:", (10**25 * coarea).str(12))
    return coarea


def check_early_height_exclusion():
    numerators = (745, 505, 465)
    radicands = tuple(867**2-a*a for a in numerators)
    for i, (a, radicand) in enumerate(zip(numerators, radicands, strict=True)):
        assert 2*a % 867 != 0 and isqrt(radicand)**2 != radicand
        assert all(isqrt(radicand*b)**2 != radicand*b for b in radicands[:i])
    first, second, third = [(rat(Fraction(a, 867))).acos() for a in numerators]
    frequency = (second-first) / (2*arb.pi())
    alpha = (third-first) / (second-first)
    assert 0 < frequency < rat(Fraction(1, 15)) and rat(1) < alpha < rat("1.136")
    a, q = 345730428137, 304580939515
    assert (2*a-q) % 6 == 3 and abs(alpha-rat(Fraction(a, q))) < rat("1.6e-24")
    height_limit = 10**13
    numerator_bound = Fraction(2, 5)*height_limit + 6*PHASE_UNIT
    phase_error = 3*rat(PHASE_UNIT) * ((alpha-1)*rat("1.05") + (1+alpha)*rat(V_MAX))
    assert phase_error + rat(numerator_bound)*rat("1.6e-24") < rat(Fraction(3, q))
    print("phase exclusion for both rectangles through height", height_limit)


def main():
    if not __debug__:
        raise RuntimeError("run the certificate with assertions enabled")
    ctx.prec, ctx.threads = 256, 1
    required_j = check_sources_and_spectra()
    pi = arb.pi()
    g2, g3 = rat("0.63811"), rat("1.0583")
    d23 = 4*pi*(1/g2**2 - 1/g3**2)
    w_star = required_j / (44/(15*pi))
    t_star = (2*pi*d23 - 2*w_star/3) / rat(B23)
    assert rat("24.63564604") < t_star < rat("24.63564605")
    assert rat("43.46311401") < w_star < rat("43.46311402")
    a_star = 4*pi/g3**2 + 7*t_star/(2*pi)
    assert rat("38.65") < a_star - rat("1e-50") < a_star + rat("1e-50") < rat("38.68")
    check_heavy_bounds(t_star, pi)
    sharp = 10**25 * check_arc("sharp", False, "0.95", "1.05", t_star, w_star, pi)
    proper = 10**25 * check_arc("proper-time", True, "0.70", "0.80", t_star, w_star, pi)
    assert rat("1.886") < sharp < rat("1.888")
    assert rat("1.414") < proper < rat("1.416")
    check_early_height_exclusion()
    print("density > 1e-25 * epsilon for 0 < epsilon <= 1e-3")
    print("proper-time fixed-energy lower density >= 1.25e-25 * epsilon^2 on the same range")


if __name__ == "__main__":
    main()
