"""Replay the short-line curvature inputs and statistical phase bounds."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

MASS_KK = 2 * 10**16
MASS_HEAVY = 10**9
WIDE_RADIUS = "4e-5"
INNER_RADIUS = "93.49e-9"
BAND_LOW, BAND_HIGH = "9.27e-9", "73.82e-9"
WIDE_CURVATURE = "4.2522"
CURVATURE_LOW, CURVATURE_HIGH = "4.2566196", "33.888472"
HAAR_COLD, HAAR_HOT = "6e-20", "1.17e-14"
GRID_COLD, GRID_HOT = "5e-27", "2.33e-14"
K_MIN, K_MAX = 10**6, 10**12
RADIAL = "ch39-periodic-scalars-all-angle-radial.py"
RADIAL_SHA256 = "737d578ce0ba42bc04afb1a3f16765125751da43a0d2d7e82752a9de4eaa2917"
# Charge, color times weak dimension, massless and massive scalar counts.
FIELDS = ((1, 6, 2, 10), (-4, 3, 1, 9), (2, 3, 0, 9), (-3, 2, 0, 15), (6, 1, 0, 9))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    return arb(value.numerator) / value.denominator


def curvature_bounds(pi, beta):
    source = Path(__file__).with_name(RADIAL)
    require(sha256(source.read_bytes()).hexdigest() == RADIAL_SHA256, "radial source identity")
    radial = run_path(str(source))
    shells, points = radial["winding_shells"]()
    diameter = radial["DIAMETER"]
    require(diameter == 12 and points == 122460 and len(shells) == 215, "complete diameter box")

    moment = Fraction()
    mass_sum = arb(0)
    for length, counts in sorted(shells.items()):
        count = sum(counts.values())
        require(10 * sum(k**2 * n for k, n in counts.items()) == length * count,
                "permutation moment in each shell")
        q_star = Fraction(length, 5)
        moment += Fraction(count, 2) / q_star**3
        q = ball(q_star)
        mass_sum += count / (q**2 * q.sqrt())
    require(Fraction("21.65824063") < moment < Fraction("21.65824064"), "finite winding moment")
    tail = Fraction(40, diameter**2) + Fraction(10, diameter**4)
    mass_sum += 4 * arb(2).sqrt() * ball(Fraction(20, diameter) + Fraction(10, 3 * diameter**3))
    require(mass_sum < 302, "whole-circle mass-correction sum")

    family = sum(dim * q**2 for q, dim, _, _ in FIELDS)
    light = sum(dim * n0 * q**2 for q, dim, n0, _ in FIELDS)
    heavy = sum(dim * n1 * q**2 for q, dim, _, n1 in FIELDS)
    fermion = 8 * family
    w2 = light + heavy + fermion
    w4 = sum(dim * (8 + n0 + n1) * q**4 for q, dim, n0, n1 in FIELDS)
    require((light, heavy, fermion, w2, w4) == (60, 1194, 960, 2214, 40518), "charge moments")

    root_five = arb(5).sqrt()
    k = 3 / (2 * root_five * pi**6)
    mass_loss = beta**2 * pi**2 * ball(Fraction(max(shells), 5)) / 3
    zero_lower = k * ((light + heavy * (1 - mass_loss)) * ball(moment)
                      - fermion * ball(moment + tail))
    max_curvature = k * w2 * ball(moment + tail)
    cutoff = 10**6
    far_drift = 2 * k * w2 * ball(Fraction(40, cutoff**2) + Fraction(10, cutoff**4))
    # Sum up to 128 and add the integral tail for zeta(3).
    zeta3 = sum(Fraction(1, j**3) for j in range(1, 129)) + Fraction(1, 2 * 128**2)
    drift_per_d_squared = 48 * w4 * (20 * (1 + arb(cutoff).log()) + 10 * ball(zeta3))
    drift_per_d_squared /= root_five * pi**4
    wide_lower = zero_lower - drift_per_d_squared * arb(WIDE_RADIUS)**2 - far_drift
    inner_lower = zero_lower - drift_per_d_squared * arb(INNER_RADIUS)**2 - far_drift
    require(wide_lower > arb(WIDE_CURVATURE) and inner_lower > arb(CURVATURE_LOW)
            and max_curvature < arb(CURVATURE_HIGH), "uniform curvature bounds")

    leading = 36 / (root_five * pi**8 * (arb(4) / 5)**4)
    loss = 9 * family * 75 * beta * mass_sum / (64 * root_five * pi**4 * pi.sqrt())
    require(2 * (leading - loss) > arb("0.0081858"), "whole-circle quadratic bound")
    print(f"curvature: wide > {WIDE_CURVATURE}, inner > {CURVATURE_LOW}, absolute < {CURVATURE_HIGH}")


def haar_error(pi, strength, tau):
    return tau * (1 + pi.log() + (1 + 2 * strength / tau).log() / 2)


def statistical_bounds(pi, strength):
    force = 2 * pi * strength
    a, b = arb(BAND_LOW), arb(BAND_HIGH)
    r0, r = arb(INNER_RADIUS), arb(WIDE_RADIUS)
    wide, lower, upper = arb(WIDE_CURVATURE), arb(CURVATURE_LOW), arb(CURVATURE_HIGH)
    require(0 < a < b < r0 < r < arb(1) / 2, "ordered angles")
    require(arb("0.0081858") * r > force, "positive exterior for every phase model")

    tau_low, tau_high = (Fraction(10**p, MASS_KK)**4 for p in (13, 15))
    require((tau_low, tau_high) == (Fraction("6.25e-14"), Fraction("6.25e-6")),
            "fourth-power gauge-window endpoints")
    require(pi**2 * strength**2 / ball(tau_low) < arb("0.4"), "Haar entropy on gauge window")
    require(pi**2 * strength**2 / arb(HAAR_HOT) < wide / 2, "Haar high-tau minimum")
    require(2 * pi**2 * strength**2 / arb(GRID_HOT) < wide / 2, "finite grid high-tau minimum")

    d0_low = force * (pi * r0).cos() / upper
    d0_high = force / lower
    require(d0_low > arb("9.27038e-9") and d0_high < arb("73.805e-9"), "zero-tau angle bounds")
    amp_a = 2 * strength * (pi * a).sin()
    slope_a = force * (pi * a).cos()
    tau_cap = amp_a * (slope_a / (upper * a) - 1) / 2
    require(tau_cap > arb(HAAR_COLD), "negative Haar slope through the low-angle boundary")
    require(lower * b > force and wide * r0 > force, "positive Haar slope past the high-angle boundary")

    tau_beta = strength**4
    require(tau_beta < arb(GRID_COLD) < arb(HAAR_COLD), "low prescribed scale")
    error = haar_error(pi, strength, tau_beta)
    width = (2 * error / wide).sqrt()
    require(width < arb("9.03e-15"), "strict beta^4 displacement")
    require(d0_low - width > a and d0_high + width < b, "strict beta^4 containment")

    # The maximum entropy and angular sampling errors need not occur at the same K.
    sampling = force * d0_high * pi**2 / (2 * K_MIN**2)
    grid_error = sampling + arb(GRID_COLD) * arb(K_MAX).log()
    trial = force / upper
    trial_cap = upper * trial**2 / 2 - 2 * strength * (pi * trial).sin()
    require(0 < trial < r0 and trial_cap < arb("-1.45e-15"), "negative common zero-tau trial")
    require(grid_error < wide * (d0_low - a)**2 / 2
            and grid_error < wide * (b - d0_high)**2 / 2
            and trial_cap + grid_error < 0, "finite grid cold localisation")

    low_energy = -force**2 / (2 * lower)
    high_energy = trial_cap + haar_error(pi, strength, arb(HAAR_COLD))
    require(arb("-1.16e-14") < low_energy and high_energy < arb("-1.45e-15"),
            "Haar cold minimum energy enclosure")

    print(f"Haar: 0 < tau <= {HAAR_COLD} implies {BAND_LOW} < |d| < {BAND_HIGH}")
    print(f"Haar: tau >= {HAAR_HOT} implies unique d = 0")
    print(f"beta^4 displacement < 9.03e-15 turns; bound {width.str(8)}")
    print(f"finite grids: {K_MIN} <= K <= {K_MAX}, 0 < tau <= {GRID_COLD}, same strict angle band")
    print(f"finite grids: all K >= 3, tau >= {GRID_HOT}, unique d = 0")
    for name, value, lo, hi in (
        ("Haar cold cap", HAAR_COLD, "3.13016e11", "3.13018e11"),
        ("Haar hot floor", HAAR_HOT, "6.57773e12", "6.57774e12"),
    ):
        energy_scale = MASS_KK * arb(value).sqrt().sqrt()
        require(arb(lo) < energy_scale < arb(hi), f"{name} scale enclosure")
        print(f"{name} in M*tau^(1/4), GeV: {energy_scale.str(10)}")


def main():
    ctx.prec, ctx.threads = 192, 1
    beta = ball(Fraction(MASS_HEAVY, MASS_KK))
    pi = arb.pi()
    curvature_bounds(pi, beta)
    statistical_bounds(pi, beta)


if __name__ == "__main__":
    main()
