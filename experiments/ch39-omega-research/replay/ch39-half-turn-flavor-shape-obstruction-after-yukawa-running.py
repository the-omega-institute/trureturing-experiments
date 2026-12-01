#!/usr/bin/env python3
"""Exact rational barriers and Arb checks for the light-SM shape obstruction."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
HALF_TURN = "ch39-half-turn-gauge-crossing-real-flavor-yukawas"
RANK_FIVE = "ch39-rank-five-top-yukawa-threshold-obstruction"
CROSSING = "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test"
SOURCES = {
    HALF_TURN + ".md": "91dd5800882b3e95fbfd1a24a12b8757d87b7215e4519c410b097476a4d93ca4",
    HALF_TURN + ".py": "ce2c4a2dde5633f3724d234f74a432c1da561576abff4b1f9fe3f7759eb745d1",
    RANK_FIVE + ".md": "17873093ad9c00194bb3c91c3fb9db49da10721bd966e741b46100456f0716e9",
    RANK_FIVE + ".py": "cf9ba382c7d48dd1640fa34dddec7454c7014bb8704a8d2e46cece20fcc5b1da",
    CROSSING + ".md": "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    CROSSING + ".py": "57206dc38c2cb87320a221101c19550680a1054c374e827ef1b48709434d4957",
    "ch39-light-yukawa-magnetic-targets.md": "bdcd239b501e9e60a5f0cfe37bd7ab53b71a9b5bfe25b6f834a7ecb0e3028e50",
    "ch39-published-gauge-inputs.py": "12ec53b336776dc3eb6e0a6c2b86d2003f6ac0fb6bab23ddb1e7278a4226a353",
}

# Antusch, Hinze and Saad, arXiv:2510.01312v2, Table 2, at 1 TeV.
# Order: u,c,t,d,s,b,e,mu,tau. The box is a Cartesian cover of marginals.
Y_CENTER = tuple(map(F, (".00000615", ".00311", ".8616",
                         ".0000135", ".000268", ".01401",
                         ".0000028227", ".00059465", ".010101")))
Y_WIDTH = tuple(map(F, (".00000014", ".00005", ".0043",
                        ".0000002", ".000003", ".00009",
                        ".0000000006", ".00000013", ".000002")))
G_CENTER = tuple(map(F, (".467453", ".63811", "1.0583")))
G_WIDTH = tuple(map(F, (".000027", ".00003", ".0030")))
B_SM = (F(41, 10), F(-19, 6), F(-7))
TRACE_WEIGHTS = (3, 3, 3, 3, 3, 3, 1, 1, 1)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def enclose(label, value, lower, upper):
    assert ball(lower) < value < ball(upper), (label, value, lower, upper)
    print(f"{label} in ({lower}, {upper})")


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def gauge_floor(time, pi):
    """Componentwise lower bound for 0 <= ell <= time."""
    g_lower = tuple(c - w for c, w in zip(G_CENTER, G_WIDTH, strict=True))
    # g_1 grows in the light baseline, g_2 and g_3 decrease.
    inverse = tuple(1 / ball(g)**2 - ball(b) * t / (8 * pi**2)
                    for g, b, t in zip(g_lower, B_SM, (0, time, time), strict=True))
    assert all(a > 0 for a in inverse)
    return tuple(1 / a for a in inverse)


def main():
    ctx.prec = 192
    ctx.threads = 1
    pi = arb.pi()
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    print("Eight fixed source SHA-256 digests verified.")

    # Reuse the original finite shape check and its third-generation conventions.
    run_path(str(HERE / (HALF_TURN + ".py")))["check_shape_distance"]()
    source = run_path(str(HERE / (RANK_FIVE + ".py")))
    gauge_coeff = source["YUKAWA_GAUGE"]
    assert gauge_coeff == ((F(17, 20), F(9, 4), F(8)),
                           (F(1, 4), F(9, 4), F(8)),
                           (F(9, 4), F(9, 4), F(0)))

    low = tuple(c - w for c, w in zip(Y_CENTER, Y_WIDTH, strict=True))
    high = tuple(c + w for c, w in zip(Y_CENTER, Y_WIDTH, strict=True))
    for i in (0, 3, 6):
        assert 0 < low[i] <= high[i] < low[i+1] <= high[i+1] < low[i+2]
    assert tuple((low[i], high[i]) for i in (2, 5, 8)) == source["YUKAWA_BOX"]
    r_low = low[7] / high[8] / (high[1] / low[2])
    log_r_low = ball(r_low).log()
    k = 3 / (32 * pi**2)
    assert r_low > F("15.9647")
    enclose("log R(0) lower endpoint", log_r_low, "2.7703825", "2.7703826")

    # Fixed central root from the half-turn gauge projection, source section 4.
    # The comparison below also covers the full gauge marginal box.
    a = tuple(4 * pi / ball(g)**2 for g in G_CENTER)
    d12, d23 = a[0] - a[1], a[1] - a[2]
    b12, b23 = B_SM[0] - B_SM[1], B_SM[1] - B_SM[2]
    w = -2 * pi * (ball(b23) * d12 - ball(b12) * d23) / ball(F(268, 15))
    ell = (2 * pi * d23 - ball(F(4, 3)) * w) / ball(b23)
    enclose("root mu [GeV]", 1000 * ell.exp(), "669943233730000", "669943233750000")
    enclose("root ell", ell, "27.23045", "27.23046")
    assert ell < ball("27.231") < 28

    integral_needed = log_r_low / k
    enclose("necessary integral lower endpoint", integral_needed, "291.65", "291.66")
    assert integral_needed / ell > ball("10.71")
    print("Necessary mean y_b^2+y_tau^2 > 10.71 at the fixed root.")

    # Bootstrap barriers for squares. The top has a separate bound, with every
    # other singular value bounded above by twice its input upper endpoint.
    x_top_first, x_top_last = F(3, 4), F(3, 5)
    light_squares = tuple((2 * y)**2 for i, y in enumerate(high) if i != 2)
    light_trace = sum(TRACE_WEIGHTS[i] * (2 * y)**2
                      for i, y in enumerate(high) if i != 2)
    assert high[2]**2 < x_top_first
    assert light_trace < F(".003")
    print(f"Light trace at the bootstrap faces = {light_trace} < .003.")

    # The least inverse U(1) light-baseline coupling on the full input box
    # is at the upper g_1 endpoint and ell=28.
    assert 1 / ball(G_CENTER[0] + G_WIDTH[0])**2 - ball(B_SM[0])*28/(8*pi**2) > 0
    damping_early = tuple(dot(map(ball, row), gauge_floor(10, pi)) for row in gauge_coeff)
    damping_all = tuple(dot(map(ball, row), gauge_floor(28, pi)) for row in gauge_coeff)
    assert damping_early[0] > ball("5.45")
    assert damping_all[0] > ball("3.17")
    assert damping_all[1] > ball("3.04")
    assert damping_all[2] > ball("1.12")
    print("Verified damping: G_t > 5.45 on [0,10]; G_t,G_b,G_e > 3.17,3.04,1.12 on [0,28].")

    # Quark cross terms are nonpositive for the individual growth estimates.
    # Ignore ALL gauge damping for the eight light-face inequalities.
    max_light_growth = 3*x_top_first + light_trace + F(3, 2)*max(light_squares)
    assert max_light_growth < F("2.255")
    assert (ball(max_light_growth) * 28 / (16*pi**2)).exp() < 2
    early_top_growth = F(9, 2)*x_top_first + light_trace - F("5.45")
    late_top_growth = F(9, 2)*x_top_last + light_trace - F("3.17")
    assert early_top_growth < 0 and late_top_growth < 0
    top_at_ten = ball(x_top_first) * (10*ball(early_top_growth)/(8*pi**2)).exp()
    enclose("top square upper bound at ell=10", top_at_ten, ".5768", ".5770")
    assert top_at_ten < ball(".58") < ball(x_top_last)
    print("First-exit barriers close: x_t < .75, then x_t < .60 after ell=10; every light y < 2*y_upper.")

    # Improve the b and tau bounds on the whole certified tube.
    b_growth = 3*x_top_first + light_trace + F(3, 2)*(2*high[5])**2 - F("3.04")
    tau_growth = 3*x_top_first + light_trace + F(3, 2)*(2*high[8])**2 - F("1.12")
    assert b_growth < 0 and tau_growth > 0
    tau_max = ball(high[8]) * (28*ball(tau_growth)/(16*pi**2)).exp()
    enclose("tau upper bound over [0,28]", tau_max, ".01235", ".01236")
    assert tau_max < ball(".0125")
    print("Certified y_b <= .01410 and y_tau < .0125 over the whole flow.")

    # Actual root lies below 27.231; all displayed bounds follow from this
    # rational outer time and the barriers, independent of the CKM trajectory.
    end = F("27.231")
    i_b = end * high[5]**2
    i_tau = end * F(".0125")**2
    i_total = i_b + i_tau
    assert i_total < F(".009669")
    print(f"Integral upper bound = {i_total}; < .009669.")
    assert k * ball(i_b) < ball(".000052")
    assert 2*k * ball(i_b) < ball(".000104")
    assert k * ball(i_total) < ball(".000092")
    print("Direct cross-sector CKM log contribution absolute value < .000052; range width < .000104.")
    log_shape_floor = log_r_low - k * ball(i_total)
    assert log_shape_floor > ball("2.77029")
    assert log_shape_floor.exp() > ball("15.9632")
    assert log_shape_floor/2 > ball("1.385145")
    assert (log_shape_floor/2).exp() > ball("3.995")
    print("At the root: log R > 2.77029, R > 15.9632.")
    print("An endpoint matching into equal shapes requires |delta_e-delta_u| > 2.77029.")
    print("At least one of |delta_e|,|delta_u| > 1.385145 (factor > 3.995).")
    print("Half-turn light-SM Yukawa-running shape obstruction certified.")


if __name__ == "__main__":
    main()
