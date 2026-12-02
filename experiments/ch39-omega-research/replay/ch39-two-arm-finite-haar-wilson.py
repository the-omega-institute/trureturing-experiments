#!/usr/bin/env python3
"""Certify the finite Haar phase integral at six numbered zeta-zero angles."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
ARMS = ("ch39-native-clock-interference-stationarity.py",
        "bd5c4ac6d27869ad1fec45a76bceebbdc4a57990596fa81e2cd0fa5c0894d1af")
CURVATURE = ("ch39-two-fixed-mass-cross-background-angle-cost.py",
             "d7fc8ca7d4a6c8dfd6f9ca82c3c524832945ad916a36bebc36e8eccebb9fc8ed")
TAU_CAP = "1.16e-14"
ANGLE_FLOOR = "2.21e-9"

# Outward bounds for the required ratio, inverse ratio, effective energy
# scale (in units of 10^-15), and normalized angular curvature.
INNER = {
    11261467729: ((".029953", ".238468"), (".0599329", ".4911744"),
                  ("1.413970", "11.588062"), (".00381", "1.946")),
    17407131733: ((".030101", ".239648"), (".0602298", ".4937550"),
                  ("1.413542", "11.588016"), (".00385", "1.966")),
    8533062591: ((".092308", ".734904"), (".1854095", "2.2504680"),
                 (".951053", "11.543719"), (".03632", "20.049")),
    9246927185: ((".092339", ".735152"), (".1854726", "2.2523298"),
                 (".950587", "11.543687"), (".03634", "20.064")),
}
OUTER = {
    1665780304: (("1.26522", "10.07289"), "8.332e-8"),
    2852211511: (("1.26570", "10.07674"), "8.347e-8"),
}


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def load_source(name, digest):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"source digest: {name}")
    return run_path(str(path))


def variation(radius, pi, w2, w4, sinc=False):
    """Bound the shell sum of F''(t)-F''(0), or F''(t)-F'(t)/t."""
    cutoff = arb(10**6)
    # |cos y - sin(y)/y| <= y^2/3 follows by integrating cos(uy)-cos(y).
    near_factor = arb(2)/3 if sinc else arb(1)
    near = (near_factor * 48 * radius**2 * w4
            * (20 * (1 + cutoff.log()) + 10 * arb(3).zeta())
            / (arb(5).sqrt() * pi**4))
    far = (48 * w2 / (arb(5).sqrt() * pi**6)
           * (10 / cutoff**2 + arb(5) / (2 * cutoff**4)))
    return near + far


def ratio(s):
    return s.bessel_i(1) / s.bessel_i(0)


def bessel_difference(s):
    # R' = 1 - R/s - R^2. The proof establishes D=R-sR' increasing.
    r = ratio(s)
    return 2*r - s*(1-r*r)


def check_global_region(lower, pi, coupling, small, w2, w4):
    """Check constants for the proof of a unique globally minimizing |d|."""
    force = 2*pi*coupling
    radius = arb("4e-5")
    require(lower - variation(radius, pi, w2, w4) > 4,
            "outer part of the short-line restoring interval")
    require(lower * small > force, "positive derivative at the small-radius endpoint")
    require(arb("0.0081858") * radius > force, "positive energy on the distant arc")

    deviation = variation(small, pi, w2, w4, sinc=True)
    require(deviation < arb("1.66e-8"), "absolute shell error for the angular curvature")
    origin_deviation = variation(small, pi, w2, w4)
    require(origin_deviation < arb("2.46e-8"), "absolute shell error from zero-angle curvature")
    # For t >= t_0/2 the tuned argument a(t)/tau exceeds this fixed bound.
    s_floor = arb(".029")
    require(2*coupling*(pi*arb(ANGLE_FLOOR)/2).sin()/arb(TAU_CAP) > s_floor,
            "Bessel argument floor on the comparison interval")
    difference = bessel_difference(s_floor)
    rate = force*(pi*small).cos()/small*difference
    slope_rate = arb("1e-5")
    require(difference > 0 and rate - deviation > slope_rate,
            "positive logarithmic derivative of the normalized total slope")
    require(arb(2).log() > arb(1)/2 and slope_rate/2 > 2*origin_deviation,
            "sign of the normalized slope from zero to half the stationary angle")
    return deviation


def certify_inner(n, t, low, high, pi, coupling, deviation):
    ratio_box, inverse, tau_box, curvature_box = INNER[n]
    a = 2*coupling*(pi*t).sin()
    b = 2*pi*coupling*(pi*t).cos()
    r_low, r_high = low*t/b, high*t/b
    sl, su = map(arb, inverse)
    require(0 < arb(ratio_box[0]) < r_low < r_high < arb(ratio_box[1]) < 1,
            f"{n}: ratio is strictly between zero and one")
    require(ratio(sl) < r_low and r_high < ratio(su),
            f"{n}: strict inverse Bessel bracket")
    tl, tu = (arb(value) / 10**15 for value in tau_box)
    require(0 < tl < a/su and a/sl < tu < arb(TAU_CAP), f"{n}: strict tau enclosure")
    require(t > arb(ANGLE_FLOOR), f"{n}: angle floor for global comparison")

    # At stationarity H'' = F'' - F'/t + (b/t)*(D+(1-b*t/a)*s*R') + pi^2*a*R.
    # Use 0 <= 1-x*cot(x) <= x^2 and 0 < s*R' < R < 1.
    x = pi*t
    geometric_upper = b/t*x**2 + pi**2*a
    dl, du = bessel_difference(sl), bessel_difference(su)
    require(dl > 0, f"{n}: positive Bessel difference at the lower endpoint")
    hl = b/t*dl - deviation
    hu = b/t*du + deviation + geometric_upper
    require(0 < arb(curvature_box[0]) < hl and hu < arb(curvature_box[1]),
            f"{n}: strict curvature enclosure")
    print(f"{n}: R in {ratio_box}, s in {inverse}, 1e15*tau in {tau_box}, "
          f"H'' in {curvature_box}")


def certify_outer(n, t, low, high, pi, coupling):
    ratio_box, force_floor = OUTER[n]
    b = 2*pi*coupling*(pi*t).cos()
    r_low, r_high = low*t/b, high*t/b
    require(1 < arb(ratio_box[0]) < r_low < r_high < arb(ratio_box[1]),
            f"{n}: required ratio exceeds one")
    require(low*t - b > arb(force_floor), f"{n}: outward slope for every positive tau")
    print(f"{n}: required R in {ratio_box}, H'(t) > {force_floor} for all tau > 0")


def main():
    ctx.prec, ctx.threads = 192, 1
    arms = load_source(*ARMS)
    curvature = load_source(*CURVATURE)
    curvature["main"]()
    prime = load_source(arms["PRIME_REPLAY"], arms["PRIME_REPLAY_DIGEST"])
    pi = arb.pi()
    coupling = arb(5)/10**8
    small = arb(arms["RADIUS"])
    low, high = arb(arms["LOWER"]), arb(arms["UPPER"])
    w2, w4 = 2214, 40518
    deviation = check_global_region(low, pi, coupling, small, w2, w4)
    theta244, theta724, theta804 = ((1-arb(k)/1734).acos() for k in (244, 724, 804))
    first = (theta724-theta244)/(2*pi)
    difference = (theta804-theta724)/(2*pi)
    covered = set()
    for branch, n, _, _, _, d in arms["clock_inputs"](prime, first, difference):
        require(n not in covered, f"duplicate ordinal {n}")
        covered.add(n)
        if branch == "outer":
            certify_outer(n, abs(d), low, high, pi, coupling)
        else:
            certify_inner(n, abs(d), low, high, pi, coupling, deviation)
    require(covered == INNER.keys() | OUTER.keys(), "all six ordinals covered")
    print("Unique global minimum in |d| for each calibrated tau, at fixed A.")


if __name__ == "__main__":
    main()
