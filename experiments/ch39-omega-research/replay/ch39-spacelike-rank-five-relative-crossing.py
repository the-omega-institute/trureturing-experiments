#!/usr/bin/env python3
"""Replay the rank-five spacelike crossing with rational and Arb bounds."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
RANK_FIVE = "ch39-three-chiral-vectorlike-resonance-extension"
SPACELIKE = "ch39-spacelike-vacuum-polarization-dirac-thresholds"
SOURCE_HASHES = {
    RANK_FIVE + ".md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    RANK_FIVE + ".py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    SPACELIKE + ".md": "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    SPACELIKE + ".py": "37052827c995e39cb74ace1f28997a5a438d8c4a6449135fbda95734dea028da",
    "ch39-two-actual-native-dirac-determinant-thresholds.md":
        "31279a47ac2eb0bc22839e2074cd83d1394f6094bd82f2909450080e7dc40a2c",
}
Q0 = 1000
KK_LOW, KK_HIGH = 84 * 10**14, 90 * 10**14
T = (
    (F(1, 10), F(3, 2), F(1)),
    (F(4, 5), F(0), F(1, 2)),
    (F(1, 5), F(0), F(1, 2)),
    (F(3, 10), F(1, 2), F(0)),
    (F(3, 5), F(0), F(0)),
)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def verify_sources(sources):
    for name, digest in sources.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name


def short_gap(rank):
    """Bound the entire lattice in the translated box, omitting two named modes."""
    p, shift, high = (rank[key] for key in ("CENTER", "SHIFT", "DX_HIGH"))
    phase = rank["phase"]
    fields = (*rank["FIELDS"], ("off", 0, 1))
    lines = ((1, (0, 0)), (1, shift), (-1, shift))
    omitted = 0
    for line, twist in lines:
        for name, q, sign in fields:
            center = tuple((z + F(1, 2)) % 1 - F(1, 2)
                           for z in phase(p, line, twist, q, sign))
            light = name == "L" and twist == shift
            assert (center == (0, 0)) == light
            omitted += light
            local = []
            for n, m in product((-1, 0, 1), repeat=2):
                if light and (n, m) == (0, 0):
                    continue
                x, y = n + center[0], m + center[1]
                local.append(F(4, 3)*(x*x + y*y) + F(2, 3)*x*y)
            # Outside this square, the norm at the center is at least 3/2.
            assert min(local) >= F(1, 18)
            assert F(3, 2)**2 > F(1, 18)
            # G <= (5/3) I gives a G-norm displacement < 2 times the coordinate bound.
            assert 2 * (1 + 2*abs(q)) * high < F(1, 100)
    assert omitted == 2
    assert (ball(F(1, 18)).sqrt() - ball(F(1, 100)))**2 > ball(F(1, 20))
    # H_v has determinant 3 and trace 8. Both shifted coordinates stay away from integers.
    assert 2*6 - 3**2 == 3 and 2+6 == 8
    assert min(min(a % 1, (-a) % 1) for a in (p[0], p[1]+F(1, 2))) - high > F(1, 4)
    area = (rank["DX_HIGH"] - rank["DX_LOW"])**2
    assert area == F(4, 10**30)
    return area


def poisson_integral(area, min_p, step):
    """Bound the integral over (0,1] of the nonzero-frequency magnetic trace."""
    decay = (-min_p).exp()
    return 8*area*(1 + 2/step)*decay / (min_p*(1-decay)**2)


def large_time_integral(gram_floor, gap, step):
    """Integrate the Gaussian and magnetic envelopes over [1,infinity)."""
    def exp_tail(rate):
        return (-rate).exp() / rate

    c = gram_floor
    amplitude = (1 + (-3*c/4).exp() + (-2*c).exp()/(1-(-4*c).exp())
                 + (-15*c/4).exp()/(1-(-5*c).exp()))
    ground = exp_tail(gap) + 2*amplitude*exp_tail(c/4) + amplitude**2*exp_tail(c/2)
    excited = (exp_tail(step) + 2*amplitude*exp_tail(step+c/4)
               + amplitude**2*exp_tail(step+c/2))
    return ground + 2*excited/(1-(-step).exp())


def heat_bounds(pi):
    h, hv = arb(3).sqrt()/pi, arb(15).sqrt()/pi
    cu, cv = pi*ball(F(3, 5)).sqrt(), pi*arb(3).sqrt()
    small_u = poisson_integral(cu, ball(F(3, 5))*pi**2, h)
    large_u = large_time_integral(arb(1), ball(F(1, 20)), h)
    # A positive residual spectrum on each side, so a maximum suffices for tau >= 1.
    short_pair = 2*small_u + 1 + large_u
    assert short_pair < arb("51.280")

    # Absolute common reference, with the common leading Weyl term removed at tau <= 1.
    small_v = poisson_integral(cv, ball(F(3, 8))*pi**2, hv)
    large_v = large_time_integral(ball(F(1, 8)), ball(F(1, 64)), hv)
    a, b = h/2, hv/2
    small_w = ball(F(3, 2)) * (1 + b/(3*a) + a/(3*b) + a*b/9)
    large_w = 3*((-h).exp()/h + (-hv).exp()/hv) / ((1-(-h).exp())*(1-(-hv).exp()))
    absolute_sum = (3*(small_u + cu*h/6 + large_u)
                    + small_v + cv*hv/6 + large_v + small_w + large_w)
    assert absolute_sum < arb("992.570")
    return short_pair, absolute_sum


def exposure_interval(mass, energy):
    """Contain the full spacelike S_m(Q) by Taylor inequalities at both ends."""
    s = (arb(Q0)/mass)**2
    leading = 2*(energy/mass).log() - ball(F(5, 3))
    lower = leading - s/5
    upper = lower + ball(F(3, 140))*s**2 + 6*(mass/energy)**2
    return lower, upper


def main():
    if not __debug__:
        raise RuntimeError("run without -O")
    ctx.threads, ctx.prec = 1, 192
    verify_sources(SOURCE_HASHES)
    rank = run_path(str(HERE / (RANK_FIVE + ".py")))
    spacelike = run_path(str(HERE / (SPACELIKE + ".py")))
    verify_sources(rank["SOURCE_HASHES"])
    verify_sources(spacelike["SOURCES"])
    rank["check_flux_and_phases"]()
    area = short_gap(rank)
    required_j, _, _, j_weights, _ = spacelike["spectrum_and_boundary"]()

    pi = arb.pi()
    low_mass = ball(rank["SHORT_MASS_LOW"])
    high_mass = ball(rank["SHORT_MASS_HIGH"])
    assert Q0 < KK_LOW*low_mass
    assert KK_LOW / ball(100).sqrt() > arb("8e14")  # all other charged layers
    sm = tuple(F(v) for v in ("41/10", "-19/6", "-7"))
    b23 = ball(sm[1]-sm[2])
    initial = tuple(4*pi/ball(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    f_weights = tuple(d + F(5, 44)*j for d, j in zip((0, 1, -1), j_weights))
    assert tuple(map(sum, zip(*T))) == (2, 2, 2)
    assert sum(f_weights) == dot(f_weights, T[3]) == 0
    assert dot(f_weights, sm) == sm[1]-sm[2]
    j_per_s = -ball(dot(j_weights, T[3]))/(3*pi)
    assert dot(j_weights, T[3]) == -F(22, 5)
    t_star = 2*pi*dot(tuple(map(ball, f_weights)), initial)/b23
    half_width = ball(F(1, 100))
    q_lo, q_hi = (Q0*(t_star+d).exp() for d in (-half_width, half_width))

    relative, absolute = heat_bounds(pi)
    delta_max = (q_hi/KK_LOW)**2
    pair_error = relative*delta_max/5
    j_norm = sum(abs(dot(j_weights, row)) for row in T)
    f_norm = sum(abs(dot(f_weights, row)) for row in T)
    assert j_norm == F(134, 5) and f_norm == F(23, 22)
    j_error = ball(j_norm)*pair_error/pi  # three short lines
    f_error = ball(f_norm)*pair_error/pi
    color_error = 2*pair_error/pi
    assert j_error < arb("0.003165") and f_error < arb("0.000124")
    assert color_error < arb("0.000237")

    f_margin = b23*half_width/(2*pi) - f_error
    j_low_s, _ = exposure_interval(KK_LOW*high_mass, q_lo)
    _, j_high_s = exposure_interval(KK_HIGH*low_mass, q_hi)
    j_low = -required_j + 2*j_per_s*j_low_s - j_error
    j_high = -required_j + 2*j_per_s*j_high_s + j_error
    assert f_margin > arb("0.0058")
    assert j_low > arb("0.022") and j_high < arb("-0.019"), (j_low, j_high)

    # Monotonicity in each light mass extends the old-face exclusion across the old box.
    assert KK_HIGH < rank["KK_LOW"] < rank["KK_HIGH"]
    _, old_s = exposure_interval(rank["KK_LOW"]*low_mass, q_hi)
    old_j = -required_j + 2*j_per_s*old_s + j_error
    assert old_j < arb("-0.21")

    dt = 2*pi*f_error/b23
    assert dt < arb("0.000203")
    q_root_lo, q_root_hi = (Q0*(t_star+d).exp() for d in (-dt, dt))
    assert arb("5.0007e13") < q_root_lo < q_root_hi < arb("5.0029e13")
    eq_lo, eq_hi = arb(7900), arb(7940)
    eq_low_s, _ = exposure_interval(eq_lo, q_root_lo)
    _, eq_high_s = exposure_interval(eq_hi, q_root_hi)
    assert 2*j_per_s*eq_low_s > required_j + j_error
    assert 2*j_per_s*eq_high_s < required_j - j_error
    mass_ratio = high_mass/low_mass
    assert 7720 < eq_lo/mass_ratio and eq_hi*mass_ratio < 8120

    # The UV normalization fixes the two shared local coefficients at M_KK.
    leading_heat = 10*pi**2/arb(5).sqrt()
    # E[u^3] <= 1/64. The Taylor remainder divided by tau^3 is <= delta*q^4/128.
    ref_error = 2/(3*pi)*(absolute*delta_max/5 + leading_heat*delta_max**3/128)
    assert ref_error < arb("0.001524"), ref_error
    finite_a = initial[2] + 7*t_star/(2*pi)
    finite_error = 7*dt/(2*pi) + color_error + ref_error
    a_lo, a_hi = finite_a - finite_error, finite_a + finite_error
    assert arb("38.664") < a_lo and a_hi < arb("38.669")
    delta_root_lo = (q_root_lo**2-Q0**2)/KK_HIGH**2
    delta_root_hi = (q_root_hi**2-Q0**2)/KK_LOW**2
    critical_lo, critical_hi = -a_hi/delta_root_lo, -a_lo/delta_root_hi
    assert arb("-1.26e6") < critical_lo < critical_hi < arb("-1.08e6")

    print("phase Haar density (counting actual zeta ordinates with multiplicity):", area)
    print("integrated short-pair envelope and common-reference envelope:", relative, absolute)
    print("errors |J|, |F|, |color|, |finite common reference|:",
          j_error, f_error, color_error, ref_error)
    print("J lower on low M and upper on high M, |F| face margin:", j_low, j_high, f_margin)
    print("J upper on the original rectangle:", old_j)
    print("root bounds Q (GeV), common M_KK (GeV), individual light masses (GeV):",
          (q_root_lo, q_root_hi), (KK_LOW, KK_HIGH), (7720, 8120))
    print("zero-local-coefficient inverse coupling bounds:", a_lo, a_hi)
    print("critical normalized local coefficient bounds:", critical_lo, critical_hi)


if __name__ == "__main__":
    main()
